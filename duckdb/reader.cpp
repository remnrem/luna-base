//    --------------------------------------------------------------------
//
//    This file is part of Luna.
//
//    LUNA is free software: you can redistribute it and/or modify
//    it under the terms of the GNU General Public License as published by
//    the Free Software Foundation, either version 3 of the License, or
//    (at your option) any later version.
//
//    Luna is distributed in the hope that it will be useful,
//    but WITHOUT ANY WARRANTY; without even the implied warranty of
//    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//    GNU General Public License for more details.
//
//    You should have received a copy of the GNU General Public License
//    along with Luna. If not, see <http://www.gnu.org/licenses/>.
//
//    Please see LICENSE.txt for more details.
//
//    --------------------------------------------------------------------

#include <iostream>
#include <iomanip>
#include <vector>
#include <string>
#include <map>
#include <set>
#include <sstream>
#include <cstring>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <filesystem>
#include <chrono>
#include <functional>
#include <charconv>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <deque>
#include <string_view>
#include <streambuf>
#include <exception>
#include <random>
#include <cstdio>
#ifdef WINDOWS
#include <io.h>
#include <fcntl.h>
#else
#include <unistd.h>
#endif

// Independent DuckDB port of utils/reader2.cpp.
#include "reader_source.h"
#include "malloc_arena.h"
#include "parquet.h"
#include "catalog.h"
#include "connection.h"
#include "format.h"
#include "schema.h"
#include "reader_db.h"
#include "real_text.h"

#include "defs/defs.h"
#include "helper/helper.h"
#include "db/db.h"
#include "utils/behead.h"

// #include "defs/defs.h"
// #include "helper/helper.h"
// #include "db/db.h"

extern writer_t writer;
extern globals global;

struct options_t {
  bool print_empty_rows; // -e
  double prec; // -p
  std::string prepend; // -a
  bool full;   // -f
  bool show_progress; // -
  bool cmd_hash;
  bool compressed = false; // -z
  bool behead = false; // --behead
  std::string dump_directory; // -t
  bool mean = false;
  bool median = false;
  bool sd = false;
  bool range = false;
  bool tabulate = false;
  bool tabulate_all = false;
  bool metrics_rows = false;
  bool metrics_layout_set = false;
  int threads = 0;   // --threads N (0: all cores)

  char strata_delim;
  char faclvl_delim;

  options_t()
    :
    print_empty_rows( false ) ,
    prec(3) ,
    prepend( "" ),
    full( true ) ,
    cmd_hash( false ) ,
    strata_delim( '.' ) ,
    faclvl_delim( '_' )
  { }
};

options_t options;

// Data output is independent of diagnostics, which always stay on stderr.
std::ostream * data_output = &std::cout;
std::ostream & output() { return *data_output; }

// Both readers write TSV, including batches from the direct DuckDB path.
// Convert complete lines as they arrive and keep only the header and current row.
class behead_streambuf : public std::streambuf
{
public:
  explicit behead_streambuf( std::ostream & out ) : out( out ) {}

  void finish()
  {
    if ( ! pending.empty() )
      {
        formatter.line( pending, out, std::cerr );
        pending.clear();
      }
  }

protected:
  std::streamsize xsputn( const char * data, std::streamsize size ) override
  {
    std::string_view text( data, size );
    while ( ! text.empty() )
      {
        const auto newline = text.find( '\n' );
        if ( newline == std::string_view::npos )
          {
            pending.append( text );
            break;
          }
        const auto line = text.substr( 0, newline );
        if ( pending.empty() )
          formatter.line( line, out, std::cerr );
        else
          {
            pending.append( line );
            formatter.line( pending, out, std::cerr );
            pending.clear();
          }
        text.remove_prefix( newline + 1 );
      }
    return out ? size : 0;
  }

  int_type overflow( int_type ch ) override
  {
    if ( traits_type::eq_int_type( ch, traits_type::eof() ) )
      return traits_type::not_eof( ch );
    const char c = traits_type::to_char_type( ch );
    return xsputn( &c, 1 ) == 1 ? ch : traits_type::eof();
  }

  int sync() override { return out.flush() ? 0 : -1; }

private:
  std::ostream & out;
  luna_reader::behead_formatter formatter;
  std::string pending;
};

struct output_file_t
{
  std::ofstream plain;
  gzofstream gzip;
  bool is_gzip = false;
  std::string label = "stdout";

  void open( const std::string & filename, bool compressed )
  {
    label = filename.empty() ? "stdout" : filename;
    is_gzip = compressed;
    if ( compressed )
      {
        if ( filename.empty() )
          {
#ifdef WINDOWS
            const int fd = _dup( _fileno(stdout) );
            if ( fd >= 0 ) _setmode( fd, _O_BINARY );
#else
            const int fd = dup( fileno(stdout) );
#endif
            if ( fd < 0 ) Helper::halt( "could not duplicate stdout for gzip output" );
            gzip.attach( fd, std::ios::out | std::ios::binary );
          }
        else
          gzip.open( filename, std::ios::out | std::ios::binary );
        if ( ! gzip ) Helper::halt( "could not open gzip output: " + label );
        data_output = &gzip;
      }
    else if ( ! filename.empty() )
      {
        plain.open( filename, std::ios::out | std::ios::binary );
        if ( ! plain ) Helper::halt( "could not open output: " + label );
        data_output = &plain;
      }
    else
      data_output = &std::cout;
  }

  void finish()
  {
    output().flush();
    const bool failed = ! output();
    data_output = &std::cout;
    if ( is_gzip )
      {
        gzip.close(); // Finalize the gzip trailer, including for empty output.
        if ( failed || ! gzip ) Helper::halt( "error writing gzip output: " + label );
      }
    else if ( plain.is_open() )
      {
        plain.close();
        if ( failed || ! plain ) Helper::halt( "error writing output: " + label );
      }
    else if ( failed )
      Helper::halt( "error writing stdout" );
  }
};


//
// Functions and structs
//

void extract();
int fast_plan( const std::string & dump_command = "", const std::set<std::string> * dump_factors = nullptr );
bool fast_emit();
void fast_reset();
bool fast_planned();
void display();
void display_aggregate();
void summary();
void pre_summary();
bool get_matching_strata( bool show_table = true );

struct request_t;

bool req_epoch, req_interval, req_timepoints;
bool rvar_timepoint, cvar_timepoint;

bool baseline_request = false;
std::string current_database;
std::unique_ptr<luna_reader::source_t> source;
// Declared factor kinds across all inputs (for typed Parquet row factors).
std::map<std::string,std::set<char>> factor_kinds;
luna_duck::parquet_table parquet;
void open_reader_database( const std::string & );
void close_reader_database();
void dump_all( const std::string &, const std::set<std::string> &, bool );
bool dump_include_root = false;

std::vector<std::string> databases;

std::set<request_t> rvars ;
std::set<request_t> cvars ;
std::set<std::string> vars; // literal stored variable names; -s selects a command
std::set<std::string> cfacs, rfacs;

std::set<int> cmds_id;
std::set<int> vars_id;
std::set<int> inds_id;

// populated for each dataset
std::set<int> match_strata_ids;

bool run_summary;
bool requested_variables = false;

bool aggregate_requested()
{
  return options.mean || options.median || options.sd || options.range || options.tabulate;
}

struct request_t
{
  request_t( const std::string & r )
  {
    // split on first '/' only
    std::vector<std::string> tok = Helper::parse( r , "/" );
    if ( tok.size() == 1 ) { fac = r; return; }
    // merge back, e.g. ANNOT/apnea/obstructive,apnea/central
    if ( tok.size() > 2 )
      {
	for (int i=2;i<tok.size();i++)
	  tok[1] += "/" + tok[i];
      }
    std::vector<std::string> tok2 = Helper::parse( tok[1] , "," );
    fac = tok[0];
    for (int i=0;i<tok2.size();i++) levels.insert(tok2[i]);
  }
  // a factor -> 0 or more levels
  std::string fac;
  std::set<std::string> levels;
  bool is_level_specific() const { return levels.size(); }
  bool includes( const std::string & l ) const { return levels.find( l) != levels.end(); }

  bool operator< ( const request_t & rhs ) const
  {
    if ( fac < rhs.fac ) return true;
    if ( fac > rhs.fac ) return false;
    if ( levels.size() < rhs.levels.size() ) return true;
    if ( levels.size() > rhs.levels.size() ) return false;

    std::set<std::string>::const_iterator ii = levels.begin();
    std::set<std::string>::const_iterator jj = rhs.levels.begin();
    while ( ii != levels.end() )
      {
	if ( *ii < *jj ) return true;
	if ( *jj < *ii ) return false;
	++ii; ++jj;
      }
    return false;
  }

};





int main(int argc , char ** argv ) try
{

  // keep glibc malloc arenas within a ulimit -v cap (see malloc_arena.h)
  luna_limit_malloc_arenas();

  // Output uses C++ streams exclusively.
  std::ios::sync_with_stdio(false);
  std::cin.tie(nullptr);

  // Unwind errors before closing DuckDB; exit() would defer global connection
  // destruction until after DuckDB's own shutdown machinery may be gone.
  globals::bail_on_fail = true;
  // turn off logging
  global.api();
  globals::bail_function = [](const std::string &msg) {
    throw std::runtime_error(msg);
  };

  // 'destrat -v' alone (or --version) reports which reader this is; with a
  // database argument, -v still selects variables.
  if ( ( argc == 2 && strcmp( argv[1] , "-v" ) == 0 ) ||
       ( argc >= 2 && strcmp( argv[1] , "--version" ) == 0 ) )
    {
      global.init_defs();  // sets the version strings
      global.api();        // ...and keep logging off
      std::cout << "destrat (DuckDB-enabled): reads DuckDB (-d) and SQLite (-o) result databases\n"
                << "luna-base " << Helper::trim( globals::version ) << " (" << globals::date << ")"
                << ", DuckDB " << duckdb_library_version() << "\n";
      return 0;
    }

  // Developer option (used by duckdb/test_parity.py): run one SQL query against
  // a DuckDB result database, opened read-only, and print the rows as a JSON
  // array of objects. This uses the DuckDB engine linked into destrat, so tests
  // need no separate DuckDB library or Python package.
  if ( argc >= 2 && strcmp( argv[1] , "--sql" ) == 0 )
    {
      if ( argc != 4 )
        Helper::halt( "usage: destrat --sql \"SELECT ...\" file.duckdb" );
      if ( luna_duck::detect_format( argv[3] ) != luna_duck::file_format::duckdb )
        Helper::halt( std::string( "--sql needs a DuckDB result database (luna -d): " ) + argv[3] );
      luna_duck::connection db;
      db.open( argv[3] , true );
      luna_duck::result rows;
      db.query( "SELECT CAST(to_json(q) AS VARCHAR) FROM (" + std::string( argv[2] ) + ") AS q" , rows );
      const idx_t n = duckdb_row_count( &rows.data );
      std::cout << "[";
      for ( idx_t i = 0; i < n; ++i )
        {
          char * row = duckdb_value_varchar( &rows.data , 0 , i );
          std::cout << ( i ? "," : "" ) << ( row ? row : "null" );
          duckdb_free( row );
        }
      std::cout << "]\n";
      return 0;
    }


  if ( argc < 2 )
    Helper::halt( "usage: destrat file.db [more.db ...] [-s CMD] [-r FAC ...] [-c FAC ...] [-v VAR ...] [-i ID ...] [--mean|--median|--sd|--range|--tabulate] [--metrics-cols|--metrics-rows] [-e] [-z] [--behead | -t DIRECTORY | --parquet FILE] [--threads N]\n       destrat -v | --version\n       destrat --sql \"SELECT ...\" file.duckdb   (developer: read-only query, JSON rows)" );

  //
  // Get command line options
  //

  char mode = 'D';

  run_summary = false; // dump by default, unless '-x'


  std::string cmd_spec = "."; // which luna command, if taking output from -r/-c , i.e. we need a -s too ('statement')

  bool any_opt = false; // either -x, -d or -r/-c : otherwise do summary

  std::set<std::string> args_rvar, args_cvar, args_ind, args_var;
  std::set<std::string> warned_ambiguous_specs;

  // A slash introduces a level-qualified factor request, whose suffix is
  // already comma-delimited (e.g. STG/N2,N3).  Consequently, only expand a
  // comma-separated command-line list when the token has no slash; otherwise
  // preserving it as one request avoids changing that established syntax.
  const auto option_list = []( const std::string & arg )
    {
      if ( arg.find( '/' ) != std::string::npos )
        return std::vector<std::string>{ arg };
      return Helper::parse( arg , "," );
    };

  for (int i=1;i<argc;i++)
    {

      if (std::string(argv[i]) == "--parquet") {
        if (++i >= argc || !*argv[i] || argv[i][0] == '-' || !parquet.path.empty())
          Helper::halt("specify --parquet FILE once");
        parquet.path = argv[i];
        any_opt = true;
        continue;
      }
      if (std::string(argv[i]) == "--threads") {
        int n = 0;
        if (++i >= argc || !Helper::str2int(argv[i], &n) || n < 1)
          Helper::halt("expecting a number of threads (1 or more) after --threads");
        options.threads = n;
        continue;
      }
      if      ( strcmp( argv[i] , "--mean" ) == 0 ) { options.mean = true; any_opt = true; mode = '0'; }
      else if ( strcmp( argv[i] , "--median" ) == 0 ) { options.median = true; any_opt = true; mode = '0'; }
      else if ( strcmp( argv[i] , "--sd" ) == 0 ) { options.sd = true; any_opt = true; mode = '0'; }
      else if ( strcmp( argv[i] , "--range" ) == 0 ) { options.range = true; any_opt = true; mode = '0'; }
      else if ( strcmp( argv[i] , "--tabulate" ) == 0 ) { options.tabulate = true; any_opt = true; mode = '0'; }
      else if ( strcmp( argv[i] , "--tabulate-all" ) == 0 ) { options.tabulate_all = true; any_opt = true; mode = '0'; }
      else if ( strcmp( argv[i] , "--metrics-rows" ) == 0 )
        {
          if ( options.metrics_layout_set && ! options.metrics_rows )
            Helper::halt( "cannot combine --metrics-cols and --metrics-rows" );
          options.metrics_rows = true;
          options.metrics_layout_set = true;
          mode = '0';
        }
      else if ( strcmp( argv[i] , "--metrics-cols" ) == 0 )
        {
          if ( options.metrics_layout_set && options.metrics_rows )
            Helper::halt( "cannot combine --metrics-cols and --metrics-rows" );
          options.metrics_rows = false;
          options.metrics_layout_set = true;
          mode = '0';
        }
      else if ( strcmp( argv[i] , "-x" ) == 0 ) { run_summary = true; any_opt = true; mode = '0'; }

      else if ( strcmp( argv[i] , "-e" ) == 0 ) { options.print_empty_rows = true; mode = '0'; }
      else if ( strcmp( argv[i] , "-z" ) == 0 ) options.compressed = true;
      else if ( strcmp( argv[i] , "--behead" ) == 0 ) options.behead = true;
      else if ( strcmp( argv[i] , "-t" ) == 0 )
        {
          if ( i + 1 >= argc || argv[i+1][0] == '\0' || argv[i+1][0] == '-' )
            Helper::halt( "expecting an output directory after -t" );
          if ( ! options.dump_directory.empty() ) Helper::halt( "specify -t only once" );
          options.dump_directory = argv[++i];
          any_opt = true;
          mode = 'D';
        }

      else if ( strcmp( argv[i] , "-f" ) == 0 ) mode = 'D'; // database
      else if ( strcmp( argv[i] , "-a" ) == 0 ) mode = 'A'; // add prepend
      else if ( strcmp( argv[i] , "-s" ) == 0 ) { any_opt = true; mode = 'S'; } // luna statement
      else if ( strcmp( argv[i] , "-r" ) == 0 ) { any_opt = true; mode = 'R'; } // row-stratifier
      else if ( strcmp( argv[i] , "-c" ) == 0 ) { any_opt = true; mode = 'C'; } // col-stratifier

      else if ( strcmp( argv[i] , "-v" ) == 0 ) mode = 'V'; // variable name
      else if ( strcmp( argv[i] , "-i" ) == 0 ) mode = 'I'; // individual name
      else if ( strcmp( argv[i] , "-p" ) == 0 ) mode = 'P'; // set precision
      else if ( strncmp( argv[i] , "-p" , 2 ) == 0 )
        {
          int p = 2;
          if ( ! Helper::str2int( argv[i] + 2 , &p ) ) Helper::halt( std::string( "expecting an integer after -p for precision, but found: " ) + argv[i] );
          options.prec = p;
          options.full = false;
          mode = 'P';
        }

      else // assume a variable name
	{

	  // check it is not a command, e.g. [STATS] or #STATS
	  std::string s = argv[i] ;

	  if ( s[0] == '[' && s[ s.size()-1 ] == ']' )
	    {
	      if ( cmd_spec != "." ) Helper::halt( "cannot specify more than one [command] or -s command (already have " + cmd_spec + ", found " + s + ")" );

	      std::string cmd_factor = "_" + s.substr(1,s.size()-2);

	      if ( args_rvar.find( cmd_factor ) != args_rvar.end() )
		Helper::halt( "cannot have factor as both row and col stratifier " + std::string( cmd_factor ) );
	      args_rvar.insert( cmd_factor );
	      cmd_spec = cmd_factor;

	      any_opt = true;

	      mode = '0';

	    }

	  // used +STATS instead of [STATS]
	  if ( s[0] == '+' )
	    {


	      if ( cmd_spec != "." ) Helper::halt( "cannot specify more than one +command or [command] (already have " + cmd_spec + ", found " + s + ")" );

	      options.cmd_hash = true;

	      std::string cmd_factor = "_" + s.substr(1,s.size()-1); // ignore lead #

	      if ( args_rvar.find( cmd_factor ) != args_rvar.end() )
		Helper::halt( "cannot have factor as both row and col stratifier " + std::string( cmd_factor ) );
	      args_rvar.insert( cmd_factor );
	      cmd_spec = cmd_factor;

	      any_opt = true;

	      mode = '0';

	    }

	  if ( mode == 'A' )
	    {
	      options.prepend = argv[i];
	    }

	  if ( mode == 'D' )
	    {
	      databases.push_back( argv[i] );
	    }

	  else if ( mode == 'R' )
	    {
	      for ( const auto & item : option_list( argv[i] ) )
	        {
	          if ( args_cvar.find( item ) != args_cvar.end() )
	            Helper::halt( "cannot have factor as both row and col stratifier " + item );
	          args_rvar.insert( item );
	        }
	    }

	  else if ( mode == 'C' )
	    {
	      for ( const auto & item : option_list( argv[i] ) )
	        {
	          if ( args_rvar.find( item ) != args_rvar.end() )
	            Helper::halt( "cannot have factor as both row and col stratifier " + item );
	          args_cvar.insert( item );
	        }
	    }

	  else if ( mode == 'S' )
	    {
	      if ( cmd_spec != "." ) Helper::halt( "cannot specify more than one [command] or -s command (already have " + cmd_spec + ", found " + std::string( argv[i] ) + ")" );

	      // preprend w/ underscore to indicate this 'factor' is
	      // in fact a command string
	      std::string cmd_factor = "_" + std::string(argv[i]);

	      if ( args_rvar.find( cmd_factor ) != args_rvar.end() )
		Helper::halt( "cannot have factor as both row and col stratifier " + std::string( cmd_factor ) );
	      args_rvar.insert( cmd_factor );
	      cmd_spec = cmd_factor;

	    }

	  else if ( mode == 'V' )
	    {
	      for ( const auto & item : option_list( argv[i] ) ) vars.insert( item );
	      requested_variables = true;
	    }

	  else if ( mode == 'I' )
	    {
	      args_ind.insert( argv[i] );
	    }

	  else if ( mode == 'P' )
	    {
	      int p = 2;
	      if ( ! Helper::str2int( argv[i] , &p ) ) Helper::halt( std::string( "expecting an integer after -p for precision, but found: " ) + argv[i] );
	      options.prec = p;
	      options.full = false;
	    }
	}
    }


  //
  // No options is same as '-x'
  //

  if ( ! any_opt )
    {
      run_summary = true;
      mode = '0';
    }

  //
  // Check that DB were connected
  //

  if ( databases.size() == 0 )
    Helper::halt( "no output databases specified (usage: destrat file.db ...)" );

  if ( options.behead && ( run_summary || ! options.dump_directory.empty() || ! parquet.path.empty() ) )
    Helper::halt( "--behead requires a table selection and cannot be combined with -x, -t or --parquet" );

  if ( options.tabulate && ( options.mean || options.median || options.sd || options.range ) )
    Helper::halt( "--tabulate cannot be combined with numeric summary options" );
  if ( options.tabulate_all && ! options.tabulate )
    Helper::halt( "--tabulate-all requires --tabulate" );
  if ( options.metrics_layout_set && ! ( options.mean || options.median || options.sd || options.range ) )
    Helper::halt( "--metrics-cols/--metrics-rows require a numeric summary option" );
  if ( aggregate_requested() && ( run_summary
                                  || ! options.dump_directory.empty() || options.print_empty_rows ) )
    Helper::halt( "summary options cannot be combined with -x, -t or -e" );

  if ( ! options.dump_directory.empty() )
    {
      bool row_selection = false;
      for ( const auto & factor : args_rvar )
        if ( factor.empty() || factor[0] != '_' ) row_selection = true;
      if ( run_summary || row_selection || ! args_cvar.empty() )
        Helper::halt( "-t writes all factor sets as rows; it cannot be combined with -r, -c or -x" );
    }

  //
  // Multiple input files may have different individuals, variables and levels.
  //

  // Column identities are merged by factor names and levels across files.

  if (!parquet.path.empty()) {
    if (run_summary || aggregate_requested() || options.compressed || !options.dump_directory.empty())
      Helper::halt("--parquet supports wide extraction only");
    for (const auto &path : databases)
      if (std::filesystem::exists(parquet.path) && std::filesystem::equivalent(path,parquet.path))
        Helper::halt("Parquet output must differ from input");
  }


  //
  // Check variables
  //


  std::set<std::string> all_vars;
  const bool have_variable_filter = requested_variables;

  bool verbose = databases.size() > 1;

  if ( verbose )
    std::cerr << "attaching databases";

  for (int d=0;d<databases.size();d++)
    {

      if ( verbose )
	std::cerr << ".";

      if ( ! Helper::fileExists( databases[d] ) )
	Helper::halt( "could not find stout file " + databases[d] );

      // Discovery needs only names, not the writer's full metadata caches.
      const auto discovery = luna_reader::open_source( databases[d] );
      for ( const auto & name : discovery->variable_names() )
        all_vars.insert( name );
    }

  // if no variables explicitly, specified, then just add all
  if ( vars.size() == 0 )
    vars = all_vars;
  else
    {
      // otherwise, if some variables specified, each one has to exist in at least 1 DB
      std::set<std::string>::const_iterator vv = vars.begin();
      while ( vv != vars.end() )
	{
	  if ( all_vars.find( *vv ) == all_vars.end() )
	    Helper::halt("could not find variable " + *vv + " in any databases; -v takes literal names, use -s CMD to select a command" );
	  ++vv;
	}
    }

  if ( verbose )
    std::cerr << "\n";

  if ( ! options.dump_directory.empty() )
    {
      dump_all( cmd_spec, args_ind, have_variable_filter );
      return 0;
    }

  output_file_t stdout_output;
  stdout_output.open( "", options.compressed );
  behead_streambuf behead_buffer( output() );
  std::ostream behead_output( &behead_buffer );
  if ( options.behead ) data_output = &behead_output;

  //
  // Map of strata-labels to row/col specifics: cfacs and rfacs
  //

  std::set<std::string>::const_iterator cc = args_cvar.begin();
  while ( cc != args_cvar.end() )
    {
      std::vector<std::string> tok = Helper::parse( *cc , "/" );
      cfacs.insert( tok[0] );
      ++cc;
    }

  std::set<std::string>::const_iterator rr = args_rvar.begin();
  while ( rr != args_rvar.end() )
    {
      std::vector<std::string> tok = Helper::parse( *rr , "/" );
      rfacs.insert( tok[0] );
      ++rr;
    }

  //
  // Iterate over each database
  //

  // Each input is scanned once. Wide extraction first tries the direct read
  // of typed DuckDB tables (fast_plan for each input, then fast_emit); if any
  // input cannot be read directly, or an individual appears in several
  // inputs, nothing has been written and the inputs are scanned again by the
  // general path.
  bool announced = false;
  auto scan = [&]( const bool fast ) -> bool {
  for (int d = 0 ; d < databases.size(); d++ )
    {

      if ( databases.size() > 1 && ! announced )
	std::cerr << "scanning " << d+1 << " of " << databases.size() << ": " << databases[d] << "\n";

      //
      // ensure all tracking variables here are cleared
      //

      match_strata_ids.clear();
      rvars.clear();
      cvars.clear();


      //
      // Attach and read all information except value-store
      //

      current_database = databases[d];
      open_reader_database( databases[d] );

      // A factor/level request can legally have slash-containing levels (for
      // example, ANNOT/apnea/obstructive,apnea/central).  Warn only when a
      // comma-delimited component also begins with a factor that exists in
      // this database: that is the common accidental form
      // STG/N2,N3,CH/Cz,Fz, which is otherwise interpreted as STG levels.
      const auto warn_ambiguous_comma_list = [&]( const std::string & spec , const char option )
	{
	  const size_t slash = spec.find( '/' );
	  if ( slash == std::string::npos ) return;
	  const std::vector<std::string> levels = Helper::parse( spec.substr( slash + 1 ) , "," );
	  for ( const auto & level : levels )
	    {
	      const size_t nested_slash = level.find( '/' );
	      if ( nested_slash == std::string::npos ) continue;
	      const std::string possible_factor = level.substr( 0 , nested_slash );
	      if ( writer.factors_idmap.find( possible_factor ) == writer.factors_idmap.end() ) continue;
	      const std::string warning_key = std::string( 1 , option ) + ":" + spec;
	      if ( warned_ambiguous_specs.insert( warning_key ).second )
		std::cerr << "warning : " << option << " " << spec
			  << " is interpreted as levels of " << spec.substr( 0 , slash )
			  << "; separate factor requests with spaces (e.g. -" << option
			  << " STG/N2,N3 CH/Cz,Fz)\n";
	      return;
	    }
	};

      bool unavailable_factors = false;

      //
      // Check that factors are present
      //

      std::set<std::string>::const_iterator rr = args_rvar.begin();
      while ( rr != args_rvar.end() )
	{
	  warn_ambiguous_comma_list( *rr , 'r' );
	  std::vector<std::string> tok = Helper::parse( *rr , "/" );
	  std::string s = tok[0];
	  if ( writer.factors_idmap.find( s ) == writer.factors_idmap.end() && s != "E" && s != "T" )
	    {
	      if ( s[0] == '_' ) s = "[" + s.substr(1) + "] (command)";
	      if ( databases.size() == 1 ) Helper::halt( "could not find factor " + s );
              unavailable_factors = true;
	    }
	  rvars.insert( request_t( *rr  ) );
	  ++rr;
	}

      std::set<std::string>::const_iterator cc = args_cvar.begin();
      while ( cc != args_cvar.end() )
	{
	  warn_ambiguous_comma_list( *cc , 'c' );
	  std::vector<std::string> tok = Helper::parse( *cc , "/" );
	  std::string s = tok[0];
	  if ( writer.factors_idmap.find( s ) == writer.factors_idmap.end() && s != "E" && s != "T" )
	    {
	      if ( s[0] == '_' ) s = "[" + s.substr(1) + "] (command)";
	      if ( databases.size() == 1 ) Helper::halt( "could not find factor " + s );
              unavailable_factors = true;
	    }
	  cvars.insert( request_t( *cc ) );
	  ++cc;
	}


      if ( unavailable_factors )
        {
          std::cerr << "skipping " << current_database << ": requested factors not present\n";
          close_reader_database();
          continue;
        }

      //
      // Requested individuals
      //

      inds_id.clear();

      std::set<std::string>::const_iterator ii = args_ind.begin();
      while ( ii != args_ind.end() )
	{
	  if ( writer.individuals_idmap.find( *ii ) != writer.individuals_idmap.end() )
	    inds_id.insert( writer.individuals_idmap[ *ii ] );
	  ++ii;
	}


      //
      // Perform actions
      //

      //
      // Summary mode?
      //

      if ( run_summary )
	{
	  // only show the main table if we have
	  // not specified *any* arguments,
	  if ( ! any_opt )
	    pre_summary();
	}

      //
      // Check a command has been specified, if one is needed
      //

      if ( (!run_summary) && cmd_spec == "." )
	std::cerr << "*** did you forget to type the [COMMAND]?\n"
		  << "\n"
		  << "*** if not, this may be an old-format DB\n"
		  << "*** it should still be processed correctly\n"
		  << "*** but please update Luna and destrat\n";

      //
      // identify which rows we are interested in;  this function also will
      // print the general table, but only if not any other options have
      // been given
      //

      if ( ! get_matching_strata( !any_opt ) )
        {
          close_reader_database();
          continue;
        }


      //
      // Literal variable selection; -s has already selected the command strata.
      //

      vars_id.clear();
      cmds_id.clear();
      for ( const auto & v : writer.variables )
        if ( vars.count( v.second.var_name ) ) vars_id.insert( v.first );

      // An explicit filter with no local matches must not select everything.
      if ( ( ! args_ind.empty() && inds_id.empty() )
           || ( ! vars.empty() && vars_id.empty() ) )
        {
          close_reader_database();
          continue;
        }


      //
      // generate output
      //

      if ( run_summary )
	summary();
      else if ( fast )
        {
          if ( fast_plan() < 0 ) { close_reader_database(); return false; }
        }
      else
	extract(); // merge cells for wide output

      //
      // Done, move to the next DB
      //

      // close DB connection and wipe all caches

      close_reader_database();

    }
  return true;
  };

  bool fast_done = false;
  if ( ! run_summary && ! std::getenv( "DESTRAT_NO_FAST" ) )
    {
      if ( scan( true ) ) fast_done = fast_emit();
      announced = databases.size() > 1;
      fast_reset();
    }
  if ( ! fast_done ) scan( false );

  // all done?

  if ( run_summary )
    {
      if (!parquet.path.empty()) parquet.finish();
      stdout_output.finish();
      return 0;
    }

  //
  // Display all
  //

  display();
  if (!parquet.path.empty()) parquet.finish();

  //
  // All done
  //

  if ( options.behead ) behead_buffer.finish();
  stdout_output.finish();
  return 0;

} catch (const std::exception &e) {
  source.reset();
  parquet.close();
  std::cerr << "destrat: " << e.what() << "\n";
  return 1;
}


struct fstrata_t
{

  // second value denotes whether this factor is a
  // timepoint

  std::set<factor_t> factors;

  fstrata_t() { }

  std::string print() const
  {
    std::stringstream ss;
    std::set<factor_t>::const_iterator ff = factors.begin();
    while ( ff != factors.end() )
      {
	if ( ff != factors.begin() ) ss << "x";
	ss << ff->factor_name;
	++ff;
      }
    return ss.str();
  }

  bool operator<( const fstrata_t & rhs ) const
  {
    // time-stratified strata go last
    //    if ( epoch && ! rhs.epoch ) return false;
    //    if ( (!epoch) && rhs.epoch ) return true;

    //    if ( interval && ! rhs.interval ) return false;
    //    if ( (!interval) && rhs.interval ) return true;

    // find commands first
    std::string lcmd = "", rcmd = "";

    std::set<factor_t>::const_iterator ff = factors.begin();
    while ( ff != factors.end() )
      {
	if ( ff->factor_name.substr(0,1) == "_" )
	  {
	    lcmd = ff->factor_name.substr(1);
	    break;
	  }
	++ff;
      }

    std::set<factor_t>::const_iterator gg = rhs.factors.begin();
    while ( gg != rhs.factors.end() )
      {
	if ( gg->factor_name.substr(0,1) == "_" )
	  {
	    rcmd = gg->factor_name.substr(1);
	    break;
	  }
	++gg;
      }

    if ( lcmd < rcmd ) return true;
    if ( rcmd < lcmd ) return false;

    if ( factors.size() == rhs.factors.size() )
      {
	std::set<factor_t>::const_iterator ff = factors.begin();
	std::set<factor_t>::const_iterator gg = rhs.factors.begin();
	while ( ff != factors.end() )
	  {
	    if ( ff->factor_id < gg->factor_id ) return true;
	    if ( gg->factor_id < ff->factor_id ) return false;
	    ++ff; ++gg;
	  }
	return false;
      }
    return factors.size() < rhs.factors.size();
  }


  int matches( const std::set<factor_t> & fac , bool req_epoch , bool req_interval ) const
  {
    // +1 exact match
    //  0 does not contain all 'fac'
    // -1 contains additional factors beyond 'fac'

    // if ( req_epoch && ! epoch ) return 0;
    // if ( epoch && ! req_epoch ) return -1;

    // if ( req_interval && ! interval ) return 0;
    // if ( interval && ! req_interval ) return -1;

    bool additional = false;
    int match = 0 ;
    std::set<factor_t>::const_iterator ff = factors.begin();
    while ( ff != factors.end() )
      {
	if ( fac.find( *ff ) == fac.end() ) additional = true;
	else ++match;
	++ff;
      }
    if ( match < fac.size() ) return 0;
    return additional ? -1 : +1 ;
  }

};

fstrata_t fmatch;


int64_t count_values() { return source->count_values(); }
packets_t enumerate_stratum(int sid) { return source->enumerate_stratum(sid); }
std::map<int,std::set<int>> vars_by_stratum() { return source->vars_by_stratum(); }

void pre_summary()
{

  std::cerr << "--------------------------------------------------------------------------------\n";
  std::cerr << current_database << ": ";
  std::cerr << writer.num_commands() << " command(s), ";
  std::cerr << writer.num_individuals() << " individual(s), ";
  std::cerr << writer.num_variables() << " variable(s), ";
  std::cerr << count_values() << " values\n";
  for ( const auto & line : source->provenance() ) std::cerr << "  " << line << "\n";
  std::cerr << "--------------------------------------------------------------------------------\n";

  //
  // Commands
  //

  std::map<int,command_t>::const_iterator cc = writer.commands.begin();
  while ( cc != writer.commands.end() )
    {
      std::cerr << "  command #" << cc->first << ":\t"
		<< "c" << cc->second.cmd_number << "\t"
		<< cc->second.timestamp << "\t"
		<< cc->second.cmd_name << "\t"
		<< cc->second.cmd_parameters << "\n";
      ++cc;
    }

  std::cerr << "--------------------------------------------------------------------------------\n";

}


void summary()
{


  //
  // Get variables/levels for the fstrata of interest
  //

  std::set<int>::const_iterator kk = match_strata_ids.begin();

  // (indiv, cmd, var) counts of every selected stratum, in one pass where the
  // source can (typed DuckDB: one grouped query per table)
  std::map<int,packets_t> counted = source->enumerate_strata( match_strata_ids );

  std::map<std::string,int64_t> e_inds, e_cmds, e_vars;
  std::map<std::string,std::map<std::string,int64_t> > e_faclvl;

  while ( kk != match_strata_ids.end() )
    {

      // strata details
      const strata_t & strata = writer.strata[ *kk ];

      // enumerate variables, for this strata
      const packets_t & packets = counted[ *kk ];

      packets_t::const_iterator pp = packets.begin();
      while ( pp != packets.end() )
	{

	  const std::string & indiv_name = writer.individuals[ pp->indiv_id ].indiv_name ;
	  const std::string & var_name = writer.variables[ pp->var_id ].var_name;
	  const std::string & cmd_name = writer.commands[ pp->cmd_id ].cmd_name;

	  const int count = pp->value.i;

	  e_inds[ indiv_name ] += count;
	  e_vars[ cmd_name + "/" + var_name ] += count;
	  e_cmds[ cmd_name ] += count;

	  // Also count level/factor instances
	  std::map<factor_t,level_t>::const_iterator ll = strata.levels.begin();
	  while ( ll != strata.levels.end() )
	    {
	      e_faclvl[ ll->first.factor_name ][ ll->second.level_name ] += count;
	      ++ll;
	    }

	  // next packet
	  ++pp;
	}


      // next strata
      ++kk;
    }

  //
  // Report for fstrata of interest
  //

  bool empty = e_inds.size() == 0 || e_vars.size() == 0 ;

  if ( empty ) return;

  bool baseline_level = fmatch.factors.size() <= 1 ;


  // -1 from factors size to exclude [COMMAND]
  std::cerr << "Factors: " << ( baseline_level ? "NA" : Helper::int2str( (int)fmatch.factors.size() -1 ) ) << "\n";

  if ( baseline_level )
    std::cerr << "     [ default/baseline ]\n\n";
  else
    {


      std::set<factor_t>::const_iterator gg = fmatch.factors.begin();
      while ( gg != fmatch.factors.end() )
	{
	  // command
	  if ( gg->factor_name[0] == '_' ) { ++gg; continue; }

	  // timepoint?
	  bool is_tp = gg->factor_name == "E" || gg->factor_name == "T";

	  if ( ! is_tp )
	    {

	      std::cerr << "     [" << gg->factor_name << "] " << e_faclvl[ gg->factor_name ].size() << " levels\n     ->";

	      std::map<std::string,int64_t> & ss = e_faclvl[ gg->factor_name ];
	      int cnt = 0;
	      std::map<std::string,int64_t>::const_iterator ii = ss.begin();
	      while ( ii != ss.end() )
		{
		  if ( ii == ss.begin() )
		    std::cerr << " ";
		  else
		    std::cerr << ", ";

		  std::cerr << ii->first ;
		  ++cnt;
		  if( cnt > 12 ) { std::cerr << " ..." ; break; }
		  ++ii;
		}
	      std::cerr << "\n";
	    }
	  else
	    std::cerr << "     [" << gg->factor_name << "] (time/epoch marker)\n";

	  std::cerr << "\n";

	  ++gg;

	}

    }


  std::cerr << "Individuals: " << e_inds.size() << "\n";

  int c = 0;
  std::cerr << "    ";
  std::map<std::string,int64_t>::const_iterator ii = e_inds.begin();
  while ( ii != e_inds.end() )
    {
      std::cerr << " " << ii->first ;
      //if ( ++c > 8 ) { std::cerr << "..."; break; }
      if ( ++c > 8 ) { std::cerr << "\n     "; c = 0; }
      ++ii;
    }

  std::cerr << "\n\n";

  std::cerr << "Commands: " << e_cmds.size() << "\n    ";
  c = 0;
  ii = e_cmds.begin();
  while ( ii != e_cmds.end() )
    {
      std::cerr << " " << ii->first ; // << "(" << ii->second << ")";
      //      if ( ++c > 6 ) { std::cerr << " ...";  break; }
      if ( ++c > 6 ) { std::cerr << "\n     "; c = 0; }
      ++ii;
    }
  std::cerr << "\n\n";

  std::cerr << "Variables: " << e_vars.size() << "\n    ";
  c = 0;
  ii = e_vars.begin();
  while ( ii != e_vars.end() )
    {
      std::cerr << " " << ii->first ; // << "(" << ii->second << ")";
      //      if ( ++c > 6 ) { std::cerr << " ...";  break; }
      if ( ++c > 6 ) { std::cerr << "\n     "; c = 0; }
      ++ii;
    }
  std::cerr << "\n";

}



bool get_matching_strata( bool show_table)
{


  //
  // factor-only strata (i.e. collapse across levels)
  //

  std::map<fstrata_t,int> fstrata;
  std::map<fstrata_t,std::set<int> > fstrata2strata_id;

  //
  // Always insert the baseline strata
  //

  fstrata_t baseline;
  fstrata[ baseline ] = 1;

  // and then actual strata

  std::map<int,strata_t>::const_iterator ss = writer.strata.begin();
  while ( ss != writer.strata.end() )
    {
      std::set<factor_t> factors;
      std::map<factor_t,level_t>::const_iterator ff = ss->second.levels.begin();
      while ( ff != ss->second.levels.end() )
	{
	  factors.insert( ff->first );
	  ++ff;
	}

      // store/increase count
      fstrata_t f;
      f.factors = factors;

      // tmp fix,i.e.. only add non-baseline factors
      if ( factors.size() > 0 )
	{
	  fstrata[ f ]++;
	  fstrata2strata_id[ f ].insert( ss->first );
	}

      ++ss;
    }


  //
  // Count number of actually observed strata
  //

  //  std::map<int,int> StratOutDBase::count_strata()

  if ( run_summary && show_table )
    {

      std::map<int,std::set<int> > vars_by_strata = vars_by_stratum();

      // ignore baseline
      std::cerr << "distinct strata group(s):\n";

      std::cerr << "  commands      : factors           : levels        : variables \n";
      std::cerr << "----------------:-------------------:---------------:---------------------------\n";

      std::map<fstrata_t,int>::const_iterator ff = fstrata.begin();
      while ( ff != fstrata.end() )
	{


	  // get variable names
	  std::set<std::string> vars;
	  std::set<int> strata_ids = fstrata2strata_id[ ff->first ];

	  std::set<int>::const_iterator ii = strata_ids.begin();
	  while ( ii != strata_ids.end() )
	    {
	      if ( vars_by_strata.find( *ii ) == vars_by_strata.end() )
		{
		  ++ii; continue;
		}
	      const std::set<int> & vs = vars_by_strata[ *ii ];
	      std::set<int>::const_iterator vv = vs.begin();
	      while ( vv != vs.end() )
		{
		  vars.insert( writer.variables[ *vv ].var_name );
		  ++vv;
		}
	      ++ii;
	    }

	  // strata groups -- and expecting one "_COMMAND" strata

	  // baseline, handle separaetly
	  if ( ff->first.factors.size() == 0 )
	    {
	      // special ID == '1'
	      if ( vars_by_strata.find( 1 ) == vars_by_strata.end() )
		{
		  ++ff; continue;
		}
	      else
		{
		  const std::set<int> & vs = vars_by_strata[ 1 ];
		  std::set<int>::const_iterator vv = vs.begin();
		  while ( vv != vs.end() )
		    {
		      vars.insert( writer.variables[ *vv ].var_name );
		      ++vv;
		    }
		}

	      if ( vars.size() == 0 )
		{
		  ++ff; continue;
		}

	      std::cerr << "  "
			<< std::left << std::setw( 14 ) << "[ NA ]"
			<< std::left << std::setw( 20 ) << ": ."
			<< std::left << std::setw( 16 ) << ": ."
			<< ":";
	    }

	  // display strata group

	  if ( ff->first.factors.size() > 0 )
	    {
	      bool has_tp = false;
	      std::cerr << "  " ;
	      std::string msg = "[ NA ]";

	      // first show _COMMAND strata if present
	      std::set<factor_t>::const_iterator gg = ff->first.factors.begin();
	      while ( gg != ff->first.factors.end() )
		{
		  if ( gg->factor_name[0] == '_' )
		    {
		      msg = "[" + gg->factor_name.substr(1) + "]";
		    }
		  ++gg;
		}

	      std::cerr << std::left << std::setw(14) << msg;

	      // then show normal strata
	      msg = ":";
	      gg = ff->first.factors.begin();
	      while ( gg != ff->first.factors.end() )
		{
		  if ( gg->factor_name[0] == '_' ) { ++gg; continue; }
		  msg += " " + gg->factor_name ;
		  if ( gg->factor_name == "E" || gg->factor_name == "T" ) has_tp = true;
		  ++gg;
		}

	      if ( msg == ":" ) msg += " .";

	      std::cerr << std::left << std::setw(20) << msg;

	      if ( has_tp )
		std::cerr << std::left << std::setw(16) << ": (...)" << ":";
	      else
		{
		  std::string msg = ": " + Helper::int2str(ff->second) + " level(s)";
		  std::cerr << std::left << std::setw(16) << msg << ":";
		}

	    }

	  int w = 0;
	  std::set<std::string>::const_iterator vv = vars.begin();
	  while ( vv != vars.end() )
	    {
	      std::cerr << " " << *vv;
	      w += 1 + vv->size();
	      if ( w > 30 )
		{
		  std::cerr << "\n"
			    << "                :                   :               :";
		  w = 0;
		}
	      ++vv;
	    }

	  // if ( ff->first.epoch ) { if ( ff->first.factors.size() > 0 ) { std::cerr << " x "; } std::cerr << "E"; }
	  // if ( ff->first.interval ) { if ( ff->first.factors.size() > 0 ) { std::cerr << " x "; } std::cerr << "T"; }

	  std::cerr << "\n"
		    << "                :                   :               : \n";
	  ++ff;
	}

      std::cerr << "----------------:-------------------:---------------:---------------------------\n";

    }


  //
  // Specifics factors requested?
  //

  std::set<factor_t> requested;

  std::set<request_t>::const_iterator ii = rvars.begin();
  while ( ii != rvars.end() )
    {
      if ( writer.factors_idmap.find( ii->fac ) == writer.factors_idmap.end() )
	{ ++ii; continue; }
      requested.insert( writer.factors[ writer.factors_idmap[ ii->fac ] ] );
      ++ii;
    }

  ii = cvars.begin();
  while ( ii != cvars.end() )
    {
      if ( writer.factors_idmap.find( ii->fac ) == writer.factors_idmap.end() )
	{ ++ii; continue; }
      requested.insert( writer.factors[ writer.factors_idmap[ ii->fac ] ] );
      ++ii;
    }

  req_epoch = rvars.find( request_t("E") ) != rvars.end() || cvars.find( request_t("E") ) != cvars.end();
  req_interval = rvars.find( request_t("T") ) != rvars.end() || cvars.find( request_t("T") ) != cvars.end();
  req_timepoints = req_epoch || req_interval;

  rvar_timepoint = rvars.find( request_t("E") ) != rvars.end() || rvars.find( request_t("T") ) != rvars.end();
  cvar_timepoint = cvars.find( request_t("E") ) != cvars.end() || cvars.find( request_t("T") ) != cvars.end();

  //
  // Nothing to do?  ... should show base level here instead of returning..
  //

  baseline_request = requested.empty() && ! req_timepoints;
  if ( baseline_request ) return true;


  //
  // Consider each fstrata -- does this match with input variables?
  // It can, by definition, only match one fstrata (or none)
  //

  bool match_found = false;

  std::map<fstrata_t,int>::const_iterator mm = fstrata.begin();
  while ( mm != fstrata.end() )
    {
      if ( mm->first.matches( requested , req_epoch , req_interval ) == 1 )
	{
	  if ( match_found ) Helper::halt( "internal error") ;
	  match_found = true;
	  fmatch = mm->first;
	}
      ++mm;
    }

  if ( ! match_found )
    {
      std::string requested_cmd = ".";
      std::stringstream reqss;
      bool first = true;

      std::set<request_t>::const_iterator ri = rvars.begin();
      while ( ri != rvars.end() )
        {
          if ( ri->fac.size() > 0 && ri->fac[0] == '_' )
            {
              requested_cmd = ri->fac;
              break;
            }
          ++ri;
        }

      if ( requested_cmd == "." )
        {
          ri = cvars.begin();
          while ( ri != cvars.end() )
            {
              if ( ri->fac.size() > 0 && ri->fac[0] == '_' )
                {
                  requested_cmd = ri->fac;
                  break;
                }
              ++ri;
            }
        }

      if ( requested_cmd != "." )
        {
          reqss << "[" << requested_cmd.substr(1) << "]";
          first = false;
        }

      ri = rvars.begin();
      while ( ri != rvars.end() )
        {
          if ( ri->fac == "E" || ri->fac == "T" ) { ++ri; continue; }
          if ( ri->fac.size() > 0 && ri->fac[0] == '_' ) { ++ri; continue; }
          if ( ! first ) reqss << " ";
          reqss << ri->fac;
          first = false;
          ++ri;
        }

      ri = cvars.begin();
      while ( ri != cvars.end() )
        {
          if ( ri->fac == "E" || ri->fac == "T" ) { ++ri; continue; }
          if ( ri->fac.size() > 0 && ri->fac[0] == '_' ) { ++ri; continue; }
          if ( ! first ) reqss << " ";
          reqss << ri->fac;
          first = false;
          ++ri;
        }

      std::stringstream availss;
      bool first_avail = true;
      std::map<fstrata_t,int>::const_iterator fm = fstrata.begin();
      while ( fm != fstrata.end() )
        {
          bool has_requested_cmd = requested_cmd == ".";
          std::stringstream tblss;
          bool first_tbl = true;

          std::set<factor_t>::const_iterator ff = fm->first.factors.begin();
          while ( ff != fm->first.factors.end() )
            {
              const std::string & fac = ff->factor_name;

              if ( fac.size() > 0 && fac[0] == '_' )
                {
                  if ( requested_cmd != "." && fac == requested_cmd ) has_requested_cmd = true;
                  ++ff;
                  continue;
                }

              if ( ! first_tbl ) tblss << ",";
              tblss << fac;
              first_tbl = false;
              ++ff;
            }

          if ( ! has_requested_cmd ) { ++fm; continue; }

          const std::string label = tblss.str().size() == 0 ? "." : tblss.str();
          if ( ! first_avail ) availss << " | ";
          availss << label;
          first_avail = false;
          ++fm;
        }

      std::string msg = "no matching strata found for request "
        + std::string( reqss.str().size() ? reqss.str() : "[baseline]" );

      if ( availss.str().size() )
        msg += "; available strata: " + availss.str();

      if ( databases.size() > 1 )
        {
          std::cerr << "skipping " << current_database << ": " << msg << "\n";
          return false;
        }
      Helper::halt( msg );
    }

  std::set<request_t>::const_iterator ri = rvars.begin();
  while ( ri != rvars.end() )
    {
      if ( ri->fac == "E" || ri->fac == "T" ) { ++ri; continue; }
      if ( ri->fac.size() > 0 && ri->fac[0] == '_' ) { ++ri; continue; }
      if ( writer.factors_idmap.find( ri->fac ) == writer.factors_idmap.end() ) { ++ri; continue; }

      const factor_t & factor = writer.factors[ writer.factors_idmap[ ri->fac ] ];
      if ( fmatch.factors.find( factor ) == fmatch.factors.end() )
        Helper::halt( "requested row factor " + ri->fac + " is not present in the matched strata" );

      ++ri;
    }

  ri = cvars.begin();
  while ( ri != cvars.end() )
    {
      if ( ri->fac == "E" || ri->fac == "T" ) { ++ri; continue; }
      if ( ri->fac.size() > 0 && ri->fac[0] == '_' ) { ++ri; continue; }
      if ( writer.factors_idmap.find( ri->fac ) == writer.factors_idmap.end() ) { ++ri; continue; }

      const factor_t & factor = writer.factors[ writer.factors_idmap[ ri->fac ] ];
      if ( fmatch.factors.find( factor ) == fmatch.factors.end() )
        Helper::halt( "requested column factor " + ri->fac + " is not present in the matched strata" );

      ++ri;
    }


  //
  // Now report variable summary for matching strata
  //

  // Find matching stata_t instances

  std::set<int> m0 = fstrata2strata_id[ fmatch ];

  //
  // And now prune out based on any level-specific criteria
  //

  std::set<int>::const_iterator qq = m0.begin();
  while ( qq != m0.end() )
    {
      const int strata_id = *qq;
      const strata_t & strata = writer.strata[ strata_id ];
      bool okay = true;

      std::set<request_t>::const_iterator rr = rvars.begin();
      while ( rr != rvars.end() )
	{
	  if ( rr->is_level_specific() )
	    {
	      const factor_t & factor = writer.factors[ writer.factors_idmap[ rr->fac ] ];
	      if ( strata.levels.find( factor ) == strata.levels.end() ) Helper::halt( "internal error" );
	      const level_t & level = strata.levels.find( factor )->second;
	      if ( ! rr->includes( level.level_name ) ) okay = false;
	    }
	  ++rr;
	}

      std::set<request_t>::const_iterator cc = cvars.begin();
      while ( cc != cvars.end() )
	{
	  if ( cc->is_level_specific() )
	    {
	      const factor_t & factor = writer.factors[ writer.factors_idmap[ cc->fac ] ];
	      if ( strata.levels.find( factor ) == strata.levels.end() ) Helper::halt( "internal error" );
	      const level_t & level = strata.levels.find( factor )->second;
	      if ( ! cc->includes( level.level_name ) ) okay = false;
	    }
	  ++cc;
	}

      if ( okay ) match_strata_ids.insert( strata_id );

      ++qq;
    }


  return true;
}



void open_reader_database( const std::string & filename )
{
  writer.clear();
  source = luna_reader::open_source( filename );
  source->load( writer );
  for ( const auto & k : source->factor_kinds() ) factor_kinds[k.first].insert( k.second );
}

void close_reader_database()
{
  source.reset();
  writer.clear();
}

using factor_levels_t = std::map<std::string,std::string>;
using cell_key_t = std::pair<size_t,size_t>; // variable ID, column-stratum ID

struct cell_hash_t
{
  size_t operator()( const cell_key_t & k ) const
  {
    return std::hash<size_t>()( k.first )
      ^ ( std::hash<size_t>()( k.second ) + 0x9e3779b9
          + ( k.first << 6 ) + ( k.first >> 2 ) );
  }
};

struct output_row_t
{
  std::unordered_map<cell_key_t,luna_reader::cell_t,cell_hash_t> cells;
};

struct output_individual_t
{
  std::unordered_map<size_t,output_row_t> rows;
  std::vector<size_t> row_order;
};

std::map<std::string,output_individual_t> output_individuals;
std::map<std::string,size_t> output_variables;
std::map<factor_levels_t,size_t> output_row_ids, output_column_ids;
// std::map keys have stable addresses, so row metadata is stored only once.
std::vector<const factor_levels_t *> output_row_levels;
std::vector<std::string> output_column_labels;
std::vector<std::string> column_factor_order;
bool have_column_factor_order = false;

struct labels_t
{
  size_t row = 0, column = 0;
};

labels_t make_labels( int strata_id, const timepoint_t & timepoint )
{
  labels_t labels;
  factor_levels_t rows, columns;
  const auto stratum = writer.strata.find( strata_id );
  if ( stratum != writer.strata.end() )
    for ( const auto & entry : stratum->second.levels )
      {
        const std::string & factor = entry.first.factor_name;
        if ( ! options.dump_directory.empty() && ! factor.empty() && factor[0] == '_' )
          continue;
        std::string level = entry.second.level_name;
        if ( factor == "E" && timepoint.is_epoch() )
          level = Helper::int2str( timepoint.epoch );
        else if ( factor == "T" && timepoint.is_interval() )
          level = Helper::int2str( timepoint.start )
            + ( options.dump_directory.empty() ? "_" : "-" )
            + Helper::int2str( timepoint.stop );

        if ( cfacs.count( factor ) )
          {
            if ( ! factor.empty() && factor[0] != '_' ) columns.emplace( factor, level );
          }
        else
          rows.emplace( factor, level );
      }

  auto row = output_row_ids.emplace( std::move(rows), output_row_ids.size() );
  labels.row = row.first->second;
  if ( row.second ) output_row_levels.push_back( &row.first->first );

  auto column = output_column_ids.emplace( std::move(columns), output_column_ids.size() );
  labels.column = column.first->second;
  if ( column.second )
    {
      std::string label;
      for ( const auto & factor : column_factor_order )
        {
          const auto level = column.first->first.find( factor );
          if ( level == column.first->first.end() ) continue;
          if ( ! label.empty() ) label += options.strata_delim;
          label += factor + options.faclvl_delim + level->second;
        }
      output_column_labels.push_back( label.empty() ? "." : std::move(label) );
    }
  return labels;
}

void extract()
{
  if ( ! baseline_request && match_strata_ids.empty() && ! dump_include_root ) return;

  luna_reader::extract_request_t req;
  req.strata = &match_strata_ids;
  req.baseline = baseline_request;
  req.dump = ! options.dump_directory.empty();
  req.include_root = dump_include_root;
  req.timepoints = req_timepoints;
  req.inds = &inds_id;
  req.vars = &vars_id;
  req.cmds = &cmds_id;

  if ( ! have_column_factor_order )
    {
      // Preserve a single file's existing column labels; use that same
      // factor order for subsequent files, irrespective of their local IDs.
      for ( const auto & factor : writer.factors )
        if ( cfacs.count( factor.second.factor_name )
             && ! factor.second.factor_name.empty()
             && factor.second.factor_name[0] != '_' )
          column_factor_order.push_back( factor.second.factor_name );
      have_column_factor_order = true;
    }

  int previous_stratum = -2, previous_timepoint = -2;
  labels_t labels;
  // Reuse label IDs within a stratum.
  std::unordered_map<int,labels_t> label_cache;
  std::unordered_map<int,output_individual_t *> individual_cache;
  std::unordered_map<int,size_t> variable_cache;

  // Sources deliver ascending strata, then emission order within each
  // stratum, so later values replace earlier ones as in destrat.
  source->extract( req, [&]( const luna_reader::datapoint_t & dp ) {
      const int stratum = dp.strata;
      const int tp = req.timepoints || req.dump ? dp.tp_key : -1;
      if ( stratum != previous_stratum || tp != previous_timepoint )
        {
          if ( stratum != previous_stratum ) label_cache.clear();
          auto cached = label_cache.find( tp );
          if ( cached != label_cache.end() )
            labels = cached->second;
          else
            {
              labels = make_labels( stratum, dp.tp );
              label_cache.emplace( tp, labels );
            }
          previous_stratum = stratum;
          previous_timepoint = tp;
        }

      auto person = individual_cache.find( dp.indiv );
      if ( person == individual_cache.end() )
        person = individual_cache.emplace( dp.indiv,
          &output_individuals[writer.individuals.at( dp.indiv ).indiv_name] ).first;
      auto variable = variable_cache.find( dp.var );
      if ( variable == variable_cache.end() )
        {
          const auto global_var = output_variables.emplace(
            writer.variables.at( dp.var ).var_name, output_variables.size() );
          variable = variable_cache.emplace( dp.var, global_var.first->second ).first;
        }

      auto & individual = *person->second;
      auto row = individual.rows.try_emplace( labels.row );
      if ( row.second ) individual.row_order.push_back( labels.row );
      // Later values replace earlier ones, including across input files.
      row.first->second.cells[cell_key_t( variable->second, labels.column )] = dp.value;
    } );
}

std::string format_value( const luna_reader::cell_t & value )
{
  const std::string text = luna_reader::cell_text( value );
  if ( text.empty() ) return "NA";
  if ( options.full || value.kind != luna_reader::cell_t::real ) return text;
  std::ostringstream formatted;
  formatted << std::fixed << std::setprecision( options.prec ) << value.d;
  return formatted.str();
}

std::vector<size_t> sorted_output_columns()
{
  std::vector<size_t> columns;
  for ( size_t i = 0; i < output_column_labels.size(); ++i ) columns.push_back( i );
  std::stable_sort( columns.begin(), columns.end(), [](size_t a, size_t b) {
    return output_column_labels[a] < output_column_labels[b];
  } );
  return columns;
}

struct aggregate_measure_t
{
  cell_key_t key;
  std::string name;
};

std::vector<aggregate_measure_t> aggregate_measures()
{
  std::vector<aggregate_measure_t> measures;
  const std::vector<size_t> columns = sorted_output_columns();
  for ( const auto & variable : output_variables )
    for ( const size_t column : columns )
      {
        std::string name = options.prepend + variable.first;
        if ( output_column_labels[column] != "." ) name += "." + output_column_labels[column];
        measures.push_back( { cell_key_t( variable.second, column ), std::move(name) } );
      }
  return measures;
}

bool has_visible_row_factors()
{
  for ( const auto & factor : rfacs )
    if ( ! factor.empty() && factor[0] != '_' ) return true;
  return false;
}

void print_aggregate_row_levels( const size_t row_id, const bool leading_delimiter = true )
{
  const auto & levels = *output_row_levels[row_id];
  bool delimiter = leading_delimiter;
  for ( const auto & factor : rfacs )
    if ( ! factor.empty() && factor[0] != '_' )
      {
        const auto level = levels.find( factor );
        if ( delimiter ) output() << '\t';
        output() << ( level == levels.end() ? "NA" : level->second );
        delimiter = true;
      }
}

std::string format_aggregate_number( const double value )
{
  std::ostringstream formatted;
  if ( options.full ) formatted << std::setprecision( 10 ) << value;
  else formatted << std::fixed << std::setprecision( options.prec ) << value;
  return formatted.str();
}

std::string aggregate_value( std::vector<double> values, const std::string & metric )
{
  if ( metric == "N" ) return std::to_string( values.size() );
  if ( values.empty() ) return "NA";
  if ( metric == "MEAN" || metric == "SD" )
    {
      const double mean = std::accumulate( values.begin(), values.end(), 0.0 ) / values.size();
      if ( metric == "MEAN" ) return format_aggregate_number( mean );
      if ( values.size() < 2 ) return "NA";
      double ss = 0;
      for ( const double value : values ) ss += ( value - mean ) * ( value - mean );
      return format_aggregate_number( std::sqrt( ss / ( values.size() - 1 ) ) );
    }
  std::sort( values.begin(), values.end() );
  if ( metric == "MIN" ) return format_aggregate_number( values.front() );
  if ( metric == "MAX" ) return format_aggregate_number( values.back() );
  if ( metric == "MEDIAN" )
    {
      const size_t middle = values.size() / 2;
      const double median = values.size() % 2 ? values[middle]
        : ( values[middle - 1] + values[middle] ) / 2;
      return format_aggregate_number( median );
    }
  Helper::halt( "internal error: unknown aggregate metric " + metric );
  return "NA";
}

std::vector<std::string> aggregate_metrics()
{
  std::vector<std::string> metrics{ "N" };
  if ( options.mean ) metrics.push_back( "MEAN" );
  if ( options.median ) metrics.push_back( "MEDIAN" );
  if ( options.sd ) metrics.push_back( "SD" );
  if ( options.range ) { metrics.push_back( "MIN" ); metrics.push_back( "MAX" ); }
  return metrics;
}

void display_aggregate()
{
  if ( output_individuals.empty() ) return;

  const std::vector<aggregate_measure_t> measures = aggregate_measures();

  if ( options.tabulate )
    {
      constexpr size_t tabulate_limit = 100;
      if ( ! requested_variables )
        {
          std::map<size_t,size_t> counts;
          for ( const auto & person : output_individuals )
            for ( const auto & row : person.second.rows ) ++counts[row.first];
          if ( counts.size() > tabulate_limit && ! options.tabulate_all )
            Helper::halt( "tabulation would produce " + std::to_string( counts.size() )
                          + " groups; this may be a continuous factor; re-run with --tabulate-all to confirm" );
          std::cerr << "tabulation: " << counts.size() << " group(s)\n";
          for ( const auto & factor : rfacs )
            if ( ! factor.empty() && factor[0] != '_' ) output() << factor << '\t';
          output() << "_N\n";
          for ( const auto & count : counts )
            {
              print_aggregate_row_levels( count.first, false );
              if ( has_visible_row_factors() ) output() << '\t';
              output() << count.second << '\n';
            }
          return;
        }

      std::unordered_map<cell_key_t,std::string,cell_hash_t> measure_names;
      for ( const auto & measure : measures ) measure_names.emplace( measure.key, measure.name );
      std::map<std::tuple<size_t,std::string,std::string>,size_t> counts;
      for ( const auto & person : output_individuals )
        for ( const auto & row : person.second.rows )
          for ( const auto & cell : row.second.cells )
            {
              const std::string text = luna_reader::cell_text( cell.second );
              if ( ! text.empty() && text != "NA" )
                counts[std::make_tuple( row.first, measure_names.at( cell.first ), text )]++;
            }
      if ( counts.size() > tabulate_limit && ! options.tabulate_all )
        Helper::halt( "tabulation would produce " + std::to_string( counts.size() )
                      + " groups; this may be a continuous value; re-run with --tabulate-all to confirm" );
      std::cerr << "tabulation: " << counts.size() << " group(s)\n";
      for ( const auto & factor : rfacs )
        if ( ! factor.empty() && factor[0] != '_' ) output() << factor << '\t';
      output() << "_METRIC\t_VALUE\t_N\n";
      for ( const auto & count : counts )
        {
          print_aggregate_row_levels( std::get<0>( count.first ), false );
          if ( has_visible_row_factors() ) output() << '\t';
          output() << std::get<1>( count.first ) << '\t'
                   << std::get<2>( count.first ) << '\t' << count.second << '\n';
        }
      return;
    }

  std::vector<std::unordered_map<cell_key_t,std::vector<double>,cell_hash_t>> values( output_row_levels.size() );
  for ( const auto & person : output_individuals )
    for ( const auto & row : person.second.rows )
      for ( const auto & cell : row.second.cells )
        {
          const std::string text = luna_reader::cell_text( cell.second );
          if ( text.empty() || text == "NA" ) continue;
          double value;
          if ( ! Helper::str2dbl( text, &value ) || ! std::isfinite( value ) )
            Helper::halt( "cannot summarize nonnumeric value '" + text + "'" );
          values[row.first][cell.first].push_back( value );
        }

  const std::vector<std::string> metrics = aggregate_metrics();
  if ( options.metrics_rows )
    {
      output() << "_METRIC";
      for ( const auto & factor : rfacs )
        if ( ! factor.empty() && factor[0] != '_' ) output() << '\t' << factor;
      for ( const auto & measure : measures ) output() << '\t' << measure.name;
      output() << '\n';
      for ( size_t row_id = 0; row_id < output_row_levels.size(); ++row_id )
        for ( const auto & metric : metrics )
          {
            output() << metric;
            print_aggregate_row_levels( row_id );
            for ( const auto & measure : measures )
              {
                const auto found = values[row_id].find( measure.key );
                output() << '\t' << aggregate_value(
                  found == values[row_id].end() ? std::vector<double>{} : found->second, metric );
              }
            output() << '\n';
          }
      return;
    }

  bool first = true;
  for ( const auto & factor : rfacs )
    if ( ! factor.empty() && factor[0] != '_' )
      {
        if ( ! first ) output() << '\t';
        output() << factor;
        first = false;
      }
  for ( const auto & measure : measures )
    for ( const auto & metric : metrics )
      {
        if ( ! first ) output() << '\t';
        output() << measure.name << '_' << metric;
        first = false;
      }
  output() << '\n';
  for ( size_t row_id = 0; row_id < output_row_levels.size(); ++row_id )
    {
      bool first_value = true;
      const auto & levels = *output_row_levels[row_id];
      for ( const auto & factor : rfacs )
        if ( ! factor.empty() && factor[0] != '_' )
          {
            if ( ! first_value ) output() << '\t';
            const auto level = levels.find( factor );
            output() << ( level == levels.end() ? "NA" : level->second );
            first_value = false;
          }
      for ( const auto & measure : measures )
        for ( const auto & metric : metrics )
          {
            if ( ! first_value ) output() << '\t';
            const auto found = values[row_id].find( measure.key );
            output() << aggregate_value(
              found == values[row_id].end() ? std::vector<double>{} : found->second, metric );
            first_value = false;
          }
      output() << '\n';
    }
}

void clear_output_table()
{
  output_individuals.clear();
  output_variables.clear();
  output_row_levels.clear();
  output_row_ids.clear();
  output_column_ids.clear();
  output_column_labels.clear();
  column_factor_order.clear();
  have_column_factor_order = false;
}

luna_reader::cell_t text_cell( const std::string & s )
{
  luna_reader::cell_t c;
  c.kind = luna_reader::cell_t::text;
  c.s = s;
  return c;
}

// Row-factor levels for typed Parquet: missing numeric levels are NULL; numeric
// factors become BIGINT/DOUBLE when every level parses (T's start_stop
// labels and any text factor stay VARCHAR). Typed DuckDB inputs declare
// integer/real; SQLite records only "numeric", so integers are inferred.
bool missing_level( const std::string & s ) { return s.empty() || s == "." || s == "NA"; }

luna_reader::cell_t level_cell( const std::string & factor, const std::string & level )
{
  luna_reader::cell_t c;
  const auto & kinds = factor_kinds[factor];
  if ( ! kinds.count( 't' ) )
    {
      // As in the typed writer, '.'/NA is a missing numeric level; a text
      // factor keeps its levels verbatim.
      if ( missing_level( level ) ) return c;
      int64_t i;
      const auto r = std::from_chars( level.data(), level.data() + level.size(), i );
      // A declared real factor stays real even for whole-number levels.
      if ( ! kinds.count( 'r' ) && r.ec == std::errc() && r.ptr == level.data() + level.size() )
        { c.kind = luna_reader::cell_t::integer; c.i = i; return c; }
      double d;
      if ( Helper::str2dbl( level, &d ) ) { c.kind = luna_reader::cell_t::real; c.d = d; return c; }
      return text_cell( level );
    }
  return text_cell( level );
}

std::string combine_types( const std::set<int> & kinds )
{
  using luna_reader::cell_t;
  if ( kinds.empty() || kinds.count( cell_t::text ) ) return "VARCHAR";
  if ( kinds.count( cell_t::real ) ) return "DOUBLE";
  if ( kinds.count( cell_t::integer ) ) return "BIGINT";
  return "BOOLEAN";
}

std::vector<std::string> parquet_types( size_t ncolumns )
{
  std::vector<std::string> types{ "VARCHAR" };
  std::vector<std::set<int>> row_kinds;
  for ( const auto & factor : rfacs )
    if ( ! factor.empty() && factor[0] != '_' )
      {
        std::set<int> k;
        for ( const auto * levels : output_row_levels )
          {
            const auto level = levels->find( factor );
            if ( level == levels->end() ) continue;
            const auto cell = level_cell( factor, level->second );
            if ( cell.kind != luna_reader::cell_t::null ) k.insert( cell.kind );
          }
        types.push_back( combine_types( k ) );
      }
  // Variable columns take the union of their values' types.
  std::map<cell_key_t,std::set<int>> cell_kinds;
  for ( const auto & person : output_individuals )
    for ( const auto & row : person.second.rows )
      for ( const auto & cell : row.second.cells )
        if ( cell.second.kind != luna_reader::cell_t::null ) cell_kinds[cell.first].insert( cell.second.kind );
  const std::vector<size_t> columns = sorted_output_columns();
  for ( const auto & variable : output_variables )
    for ( size_t column : columns )
      types.push_back( combine_types( cell_kinds[cell_key_t( variable.second, column )] ) );
  (void)ncolumns;
  return types;
}

void display()
{
  if ( output_individuals.empty() ) return;
  if ( aggregate_requested() )
    {
      display_aggregate();
      return;
    }

  const std::vector<size_t> columns = sorted_output_columns();

  std::vector<std::string> header{"ID"};
  for (const auto &factor : rfacs)
    if (!factor.empty() && factor[0] != '_') header.push_back(factor);

  std::vector<cell_key_t> cells;
  for (const auto &variable : output_variables)
    for (size_t column : columns) {
      std::string name = options.prepend + variable.first;
      if (output_column_labels[column] != ".") name += "." + output_column_labels[column];
      header.push_back(name);
      cells.emplace_back(variable.second,column);
    }
  if (!parquet.path.empty()) parquet.columns(header, parquet_types(columns.size()));
  else {
    for (size_t i=0; i<header.size(); ++i) output() << (i ? "\t" : "") << header[i];
    output() << '\n';
  }

  // Padding traverses shared row IDs in first-encounter order. Missing cells
  // are printed directly, never inserted into the sparse value store.
  const output_row_t empty_row;
  for ( const auto & person : output_individuals )
    for ( size_t r = 0, n = options.print_empty_rows ? output_row_levels.size()
            : person.second.row_order.size(); r < n; ++r )
      {
        const size_t row_id = options.print_empty_rows ? r : person.second.row_order[r];
        const auto found = person.second.rows.find( row_id );
        const auto & row = found == person.second.rows.end() ? empty_row : found->second;
        const auto & levels = *output_row_levels[row_id];
        if (!parquet.path.empty()) {
          std::vector<luna_reader::cell_t> fields{text_cell(person.first)};
          for (const auto &factor : rfacs)
            if (!factor.empty() && factor[0] != '_') {
              const auto level = levels.find(factor);
              fields.push_back(level == levels.end() ? luna_reader::cell_t() : level_cell(factor, level->second));
            }
          for (const auto &key : cells) {
            const auto cell = row.cells.find(key);
            fields.push_back(cell == row.cells.end() ? luna_reader::cell_t() : cell->second);
          }
          parquet.append(fields);
          continue;
        }
        output() << person.first;
        for (const auto &factor : rfacs)
          if (!factor.empty() && factor[0] != '_') {
            const auto level = levels.find(factor);
            output() << '\t' << (level == levels.end() ? std::string("NA") : level->second);
          }
        for (const auto &key : cells) {
          const auto cell = row.cells.find(key);
          output() << '\t' << (cell == row.cells.end() ? "NA" : format_value(cell->second));
        }
        output() << '\n';
      }
}

// The catalog stores only table identities and source strata IDs. Values are
// merged one table at a time.
struct dump_source_t
{
  std::set<int> strata, commands;
  bool root = false;
};

struct dump_table_t
{
  std::vector<std::string> factor_order;
  std::map<size_t,dump_source_t> sources;
  std::filesystem::path filename;
};

using dump_key_t = std::pair<std::string,std::set<std::string>>;

// Preserve ordinary Luna names while keeping database labels inside -t's
// directory. Encode '%' too so literal escape sequences remain distinguishable.
std::string filename_component( const std::string & name )
{
  static const char hex[] = "0123456789ABCDEF";
  std::string encoded;
  for ( const unsigned char c : name )
    if ( ( c >= 'a' && c <= 'z' ) || ( c >= 'A' && c <= 'Z' )
         || ( c >= '0' && c <= '9' ) || c == '_' || c == '-' || c == '.' )
      encoded += c;
    else
      {
        encoded += '%';
        encoded += hex[c >> 4];
        encoded += hex[c & 15];
      }
  return encoded;
}

bool dump_selection( const std::set<std::string> & people, bool filter_variables )
{
  inds_id.clear();
  vars_id.clear();
  for ( const auto & person : writer.individuals )
    if ( people.count( person.second.indiv_name ) ) inds_id.insert( person.first );
  for ( const auto & variable : writer.variables )
    if ( ! filter_variables || vars.count( variable.second.var_name ) ) vars_id.insert( variable.first );
  return ( people.empty() || ! inds_id.empty() ) && ! vars_id.empty();
}

void dump_all( const std::string & command, const std::set<std::string> & people, bool filter_variables )
{
  namespace fs = std::filesystem;
  std::map<dump_key_t,dump_table_t> tables;
  for ( size_t d = 0; d < databases.size(); ++d )
    {
      current_database = databases[d];
      open_reader_database( current_database );
      if ( ! dump_selection( people, filter_variables ) )
        {
          close_reader_database();
          continue;
        }
      for ( const auto & found : source->dump_sources( vars_id, inds_id ) ) {
        const int cmd_id = found.first;
        const auto cmd = writer.commands.find( cmd_id );
        if ( cmd == writer.commands.end() ) Helper::halt( "undefined command in " + current_database );
        if ( command != "." && command != "_" + cmd->second.cmd_name ) continue;
        const bool root = found.second < 0;
        const int sid = found.second;
        std::vector<std::string> order;
        if ( ! root )
          {
            const auto stratum = writer.strata.find( sid );
            if ( stratum == writer.strata.end() ) Helper::halt( "undefined stratum in " + current_database );
            for ( const auto & level : stratum->second.levels )
              {
                const auto & name = level.first.factor_name;
                if ( ! name.empty() && name[0] != '_' ) order.push_back( name );
              }
          }
        dump_key_t key( cmd->second.cmd_name, std::set<std::string>( order.begin(), order.end() ) );
        auto added = tables.try_emplace( key );
        auto & table = added.first->second;
        if ( added.second ) table.factor_order = std::move(order);
        auto & source = table.sources[d];
        source.commands.insert( cmd_id );
        if ( root ) source.root = true;
        else source.strata.insert( sid );
      }
      close_reader_database();
    }

  const fs::path directory( Helper::expand( options.dump_directory ) );
  std::set<fs::path> destinations;
  // Check all names before writing any table: separate factor sets must never
  // overwrite each other. Existing exports are replaced, matching destrat's
  // established default behavior.
  for ( auto & entry : tables )
    {
      std::string name = filename_component( entry.first.first );
      if ( name.empty() ) name = "NA";
      for ( const auto & factor : entry.second.factor_order )
        name += "_" + filename_component( factor );
      entry.second.filename = directory / ( name + ( options.compressed ? ".txt.gz" : ".txt" ) );
      if ( ! destinations.insert( entry.second.filename ).second )
        Helper::halt( "different tables produce the same output filename: " + entry.second.filename.string() );
    }
  std::error_code error;
  fs::create_directories( directory, error );
  if ( error ) Helper::halt( "cannot create output directory: " + directory.string() + ": " + error.message() );

  size_t active = databases.size();
  size_t written = 0;
  auto use = [&]( size_t d ) {
    if ( active == d ) return;
    if ( active != databases.size() ) close_reader_database();
    active = d;
    current_database = databases[active];
    open_reader_database( current_database );
  };
  for ( const auto & entry : tables )
    {
      clear_output_table();
      rfacs = entry.first.second;
      cfacs.clear();
      baseline_request = false;
      // Include NULL as well as non-NULL timepoints when dumping stored data.
      req_timepoints = true;

      // A table read directly from typed DuckDB inputs (see fast_plan); else,
      // or if an individual is in several inputs, the general path below.
      if ( ! std::getenv( "DESTRAT_NO_FAST" ) )
        {
          fast_reset();
          bool direct = true;
          for ( const auto & part : entry.second.sources )
            {
              use( part.first );
              if ( ! dump_selection( people, filter_variables ) ) continue;
              match_strata_ids = part.second.strata;
              cmds_id = part.second.commands;
              dump_include_root = part.second.root;
              if ( fast_plan( entry.first.first, &entry.first.second ) < 0 ) { direct = false; break; }
            }
          bool done = false;
          if ( direct && fast_planned() )
            {
              output_file_t file;
              file.open( entry.second.filename.string(), options.compressed );
              done = fast_emit();
              file.finish();
              if ( done ) ++written;
            }
          else if ( direct ) done = true;   // nothing selected: no file, as below
          fast_reset();
          if ( done ) continue;
        }

      for ( const auto & part : entry.second.sources )
        {
          use( part.first );
          if ( ! dump_selection( people, filter_variables ) ) continue;
          match_strata_ids = part.second.strata;
          cmds_id = part.second.commands;
          dump_include_root = part.second.root;
          extract();
        }
      if ( output_individuals.empty() ) continue;
      output_file_t file;
      file.open( entry.second.filename.string(), options.compressed );
      display();
      file.finish();
      ++written;
    }
  if ( active != databases.size() ) close_reader_database();
  clear_output_table();
  std::cerr << "wrote " << written << " combined table(s) to " << directory.string() << "\n";
}


// ---------------------------------------------------------------------------
// Wide extraction from one typed DuckDB table, without per-value emission.
//
// The general path (extract + display) streams every value through the source
// adapter, sorted by (stratum, _seq), and holds the whole output table as maps
// of cells. When a request selects exactly one stored table of a single typed
// DuckDB input, for wide output (no -e, -t, -x, -d or summaries, no column
// factor or level filter on E/T), this gives the same output from a few
// queries: a pre-pass over the table's factor-level combinations (the
// adapter's strata, numbered by first emission, min _seq) with their value
// counts, which fixes the output variables, columns and types; then the rows,
// read in batches of individuals and ordered and merged in memory exactly as
// extract() does (individuals by name; within one, rows in first-encounter
// order over (stratum, _seq); a later value replaces an earlier one), and
// printed with the same formatters. DESTRAT_NO_FAST=1 forces the general path.
// ---------------------------------------------------------------------------

namespace fast {

using namespace luna_duck;
using luna_reader::cell_t;

// A streaming query with typed chunk access.
class rows_t {
  duckdb_prepared_statement stmt = nullptr;
  duckdb_result res{};
  bool have = false;
public:
  duckdb_data_chunk chunk = nullptr;
  idx_t size = 0;
  rows_t( connection & db, const std::string & sql ) : rows_t( db.handle, sql ) { }
  rows_t( duckdb_connection handle, const std::string & sql )
  {
    if ( duckdb_prepare( handle, sql.c_str(), &stmt ) != DuckDBSuccess )
      throw std::runtime_error( duckdb_prepare_error( stmt ) );
    duckdb_pending_result pending;
    if ( duckdb_pending_prepared_streaming( stmt, &pending ) != DuckDBSuccess )
      {
        const std::string e = duckdb_pending_error( pending );
        duckdb_destroy_pending( &pending );
        throw std::runtime_error( e );
      }
    const auto state = duckdb_execute_pending( pending, &res );
    duckdb_destroy_pending( &pending );
    have = true;
    if ( state != DuckDBSuccess ) throw std::runtime_error( duckdb_result_error( &res ) );
  }
  rows_t( const rows_t & ) = delete;
  ~rows_t()
  {
    if ( chunk ) duckdb_destroy_data_chunk( &chunk );
    if ( have ) duckdb_destroy_result( &res );
    duckdb_destroy_prepare( &stmt );
  }
  bool next()
  {
    while ( true )
      {
        if ( chunk ) duckdb_destroy_data_chunk( &chunk );
        chunk = duckdb_fetch_chunk( res );
        if ( ! chunk )
          {
            if ( const char * e = duckdb_result_error( &res ) ) throw std::runtime_error( e );
            return false;
          }
        size = duckdb_data_chunk_get_size( chunk );
        if ( size ) return true;
      }
  }
  template <class T> const T * data( idx_t c ) const
  { return static_cast<const T *>( duckdb_vector_get_data( duckdb_data_chunk_get_vector( chunk, c ) ) ); }
  uint64_t * valid( idx_t c ) const { return duckdb_vector_get_validity( duckdb_data_chunk_get_vector( chunk, c ) ); }
  static bool ok( uint64_t * v, idx_t r ) { return ! v || duckdb_validity_row_is_valid( v, r ); }
  std::string text( idx_t c, idx_t r ) const
  {
    duckdb_string_t x = data<duckdb_string_t>( c )[r];
    return std::string( duckdb_string_t_data( &x ), duckdb_string_t_length( x ) );
  }
};

// SQL type a column is read as (as typed_source's stream_t::cell reads it).
const char * read_type( ltype t )
{
  switch ( t ) {
  case ltype::integer: return "BIGINT";
  case ltype::real: return "DOUBLE";
  case ltype::boolean: return "BOOLEAN";
  case ltype::timepoint: return "UBIGINT";
  default: return "VARCHAR";
  }
}

// One value of a column read as read_type(t), as typed_source's cell().
cell_t read_cell( const rows_t & q, idx_t c, idx_t r, ltype t )
{
  cell_t x;
  if ( ! rows_t::ok( q.valid( c ), r ) ) return x;
  switch ( t ) {
  case ltype::integer: x.kind = cell_t::integer; x.i = q.data<int64_t>( c )[r]; break;
  case ltype::real: x.kind = cell_t::real; x.d = q.data<double>( c )[r]; break;
  case ltype::boolean: x.kind = cell_t::boolean; x.i = q.data<bool>( c )[r]; break;
  case ltype::timepoint: x.kind = cell_t::integer; x.i = int64_t( q.data<uint64_t>( c )[r] ); break;
  default: x.kind = cell_t::text; x.s = q.text( c, r );
  }
  return x;
}

// A factor level as the typed adapter names it (writer_t::level formatting).
std::string level_text( const cell_t & c )
{
  switch ( c.kind ) {
  case cell_t::integer: return std::to_string( c.i );
  case cell_t::real: return Helper::dbl2str( c.d );
  case cell_t::text: return c.s;
  default: return ".";
  }
}

int value_kind( ltype t )
{
  switch ( t ) {
  case ltype::integer: case ltype::timepoint: return cell_t::integer;
  case ltype::real: return cell_t::real;
  case ltype::boolean: return cell_t::boolean;
  default: return cell_t::text;
  }
}

struct tvar_t {
  std::string name, sql;
  ltype type = ltype::text;
};

struct combo_t {
  std::vector<cell_t> values;         // non-time factor levels (factor-column order)
  std::vector<std::string> levels;    // their level names
  int64_t first = 0;                  // min _seq: stratum order
  std::vector<int64_t> counts;        // selected values per variable
  int64_t rows = 0;                   // selected rows with any value
  int rank = 0, row_part = 0, column = 0;
};

// One variable's values in a batch, typed, with presence.
struct values_t {
  int kind = cell_t::null;             // the cell kind of every value
  bool timepoint = false;              // read as UBIGINT
  std::vector<int64_t> i;              // integer, boolean
  std::vector<double> d;               // real
  std::vector<std::string> s;          // text
  std::vector<uint8_t> ok;
  void clear() { i.clear(); d.clear(); s.clear(); ok.clear(); }

  void append( const rows_t & q, idx_t c, idx_t m )
  {
    uint64_t * valid = q.valid( c );
    const size_t base = ok.size();
    ok.resize( base + m );
    for ( idx_t r = 0; r < m; ++r ) ok[ base + r ] = rows_t::ok( valid, r );
    switch ( kind ) {
    case cell_t::integer:
      if ( timepoint ) { const uint64_t * x = q.data<uint64_t>( c ); for ( idx_t r = 0; r < m; ++r ) i.push_back( int64_t( x[r] ) ); }
      else { const int64_t * x = q.data<int64_t>( c ); i.insert( i.end(), x, x + m ); }
      break;
    case cell_t::boolean: { const bool * x = q.data<bool>( c ); for ( idx_t r = 0; r < m; ++r ) i.push_back( x[r] ); break; }
    case cell_t::real: { const double * x = q.data<double>( c ); d.insert( d.end(), x, x + m ); break; }
    default:
      for ( idx_t r = 0; r < m; ++r ) s.push_back( ok[ base + r ] ? q.text( c, r ) : std::string() );
    }
  }

  cell_t cell( size_t r ) const
  {
    cell_t x;
    if ( ! ok[r] ) return x;
    x.kind = cell_t::kind_t( kind );
    if ( kind == cell_t::real ) x.d = d[r];
    else if ( kind == cell_t::text ) x.s = s[r];
    else x.i = i[r];
    return x;
  }

  // format_value( cell( r ) ) for a present value, appended to out
  void text( size_t r, std::string & out ) const
  {
    char buf[64];
    switch ( kind ) {
    case cell_t::integer: out.append( buf, std::to_chars( buf, buf + sizeof buf, i[r] ).ptr ); return;
    case cell_t::boolean: out += i[r] ? '1' : '0'; return;
    case cell_t::text: out += s[r].empty() ? std::string( "NA" ) : s[r]; return;
    default: break;
    }
    if ( ! options.full ) { out += format_value( cell( r ) ); return; }
    const double v = d[r];
    // as luna_reader::cell_text: whole-number reals as integers, else %!.15g
    if ( std::isfinite( v ) && v == std::floor( v ) && v > -9.2233720368547e18 && v < 9.2233720368547e18 )
      out.append( buf, std::to_chars( buf, buf + sizeof buf, int64_t( v ) ).ptr );
    else
      out.append( buf, luna_reader::sqlite_real_text( v, buf ) );
  }
};

// One batch of stored rows, columnar.
struct batch_t {
  std::vector<int64_t> indiv, seq, epoch;
  std::vector<uint64_t> start, stop;
  std::vector<int32_t> combo;
  std::vector<values_t> values;        // per table variable
};

struct person_t { std::vector<int64_t> refs; int64_t rows = 0; };

// One input planned for the direct read (fast_plan), completed by fast_emit.
struct file_t {
  std::string path, table;
  int e_col = -1, t_col = -1;
  std::string e_sql, t0_sql, t1_sql;
  std::vector<std::string> fnames, fsql;   // non-time factor columns
  std::vector<ltype> ftypes;
  std::vector<tvar_t> tvars;
  std::string where, present;
  std::vector<combo_t> combos;
  std::vector<int> selected;
  std::map<std::string,person_t> persons;
  // set by fast_emit
  std::vector<std::vector<std::string>> row_parts;
  std::vector<std::vector<cell_t>> part_cells;
  std::vector<int> grid_of_var;   // per tvar: output variable, or -1
  std::vector<int> var_of_out;    // per output variable: tvar, or -1
  std::vector<int> part_global;   // per row part: global row part
  std::string rows_sql, from_sql, idx_sql;
  idx_t first_var = 0;
};

std::vector<file_t> files;
std::vector<std::string> column_order;
bool have_column_order = false;
double t_plan = 0;

} // namespace fast

bool fast_planned() { return ! fast::files.empty(); }
void fast_reset() { fast::files.clear(); fast::column_order.clear(); fast::have_column_order = false; fast::t_plan = 0; }

// Threads for the direct read and its DuckDB queries (--threads N, else all cores).
unsigned fast_threads()
{
  return options.threads > 0 ? unsigned( options.threads ) : std::max( 1u, std::thread::hardware_concurrency() );
}

// Plans the direct read of the current input (called for each input in turn,
// after strata matching): returns -1 if this input cannot be read directly,
// in which case every input takes the general path. Reads only the input's
// catalog, its level combinations (the adapter's strata, in their order) with
// value counts, and per-individual row counts; fast_emit() does the rest.
int fast_plan( const std::string & dump_command, const std::set<std::string> * dump_factors )
{
  using namespace fast;
  const bool verbose = std::getenv( "DESTRAT_FAST_VERBOSE" ) != nullptr;
  const auto started_at = std::chrono::steady_clock::now();

  // -t (dump_all) plans one stored table at a time: its command and factor
  // set, every value (timepoints need not be requested), all as rows.
  const bool dump = dump_factors != nullptr;
  if ( std::string( source->format() ) != "DuckDB" ) return -1;
  if ( run_summary || baseline_request ) return -1;
  if ( ! dump && ( ! options.dump_directory.empty() || ! cmds_id.empty() || match_strata_ids.empty() ) ) return -1;
  if ( cfacs.count( "E" ) || cfacs.count( "T" ) ) return -1;

  // the matched stored factor set and command
  std::string command = dump_command;
  std::set<std::string> factors;
  if ( dump ) factors = *dump_factors;
  else
    for ( const auto & f : fmatch.factors )
      if ( ! f.factor_name.empty() && f.factor_name[0] == '_' ) command = f.factor_name.substr( 1 );
      else factors.insert( f.factor_name );
  if ( command.empty() ) return -1;

  std::map<std::string,const request_t *> level_requests;
  for ( const auto * requests : { &rvars, &cvars } )
    for ( const auto & r : *requests )
      if ( r.is_level_specific() )
        {
          if ( r.fac == "E" || r.fac == "T" || r.fac.empty() || r.fac[0] == '_' ) return -1;
          level_requests[ r.fac ] = &r;
        }

  connection db;
  db.open( current_database.c_str(), true );
  db.exec( "SET threads = " + std::to_string( fast_threads() ) );
  const catalog_t cat = load_catalog( db );

  // exactly one stored table for this command and factor set
  const table_def * table = nullptr;
  int e_col = -1, t_col = -1;
  std::vector<int> fcols;
  for ( const auto & t : cat.tables )
    {
      if ( t.command != command ) continue;
      std::set<std::string> names;
      int e = -1, tc = -1;
      std::vector<int> fc;
      for ( const auto & c : t.columns )
        if ( c.role == role_factor && c.name == "E" ) { e = c.ordinal; names.insert( c.name ); }
        else if ( c.role == role_factor ) { fc.push_back( c.ordinal ); names.insert( c.name ); }
        else if ( c.role == role_interval_start ) { tc = c.ordinal; names.insert( c.name ); }
      if ( names != factors ) continue;
      if ( table ) return -1;
      table = &t; e_col = e; t_col = tc; fcols = fc;
    }
  if ( ! table ) return -1;
  if ( t_col >= 0 && table->columns[t_col].name != "T" ) return -1;
  if ( ! dump && ( e_col >= 0 || t_col >= 0 ) != req_timepoints ) return -1;

  // Column labels use the factor declaration order of the first input that
  // reaches extraction (as extract() does).
  if ( ! have_column_order )
    {
      for ( const auto & f : writer.factors )
        if ( cfacs.count( f.second.factor_name ) && ! f.second.factor_name.empty()
             && f.second.factor_name[0] != '_' )
          column_order.push_back( f.second.factor_name );
      have_column_order = true;
    }

  auto col = [&]( int c ) { return "t." + quote_ident( table->columns[c].sql_name ); };

  file_t F;
  F.path = current_database;
  F.table = table->sql_name;
  F.e_col = e_col; F.t_col = t_col;
  if ( e_col >= 0 ) F.e_sql = col( e_col );
  if ( t_col >= 0 ) { F.t0_sql = col( t_col ); F.t1_sql = col( t_col + 1 ); }
  for ( const int c : fcols )
    {
      F.fnames.push_back( table->columns[c].name );
      F.fsql.push_back( col( c ) );
      F.ftypes.push_back( table->columns[c].type );
    }
  for ( const auto & c : table->columns )
    if ( c.role == role_variable && vars.count( c.name ) )
      F.tvars.push_back( { c.name, col( c.ordinal ), c.type } );
  if ( verbose ) std::cerr << "destrat: fast path, " << F.path << ", table " << table->sql_name << "\n";
  if ( F.tvars.empty() ) return 0;   // nothing selected from this input
  const size_t nv = F.tvars.size(), nf = fcols.size();

  // selected rows: individuals, a timepoint (when requested), any value
  std::set<std::string> people;
  for ( const int id : inds_id ) people.insert( writer.individuals.at( id ).indiv_name );
  F.where = "TRUE";
  if ( ! people.empty() )
    {
      std::string refs;
      cursor c( db, "SELECT indiv_ref, indiv_id FROM luna_individuals" );
      while ( c.next() )
        if ( people.count( c.text( 1 ) ) ) refs += ( refs.empty() ? "" : "," ) + c.text( 0 );
      if ( refs.empty() ) return 0;
      F.where += " AND t._indiv IN (" + refs + ")";
    }
  if ( ! dump )
    {
      if ( e_col >= 0 ) F.where += " AND " + col( e_col ) + " IS NOT NULL";
      if ( t_col >= 0 ) F.where += " AND " + col( t_col ) + " IS NOT NULL";
    }
  else if ( e_col >= 0 || t_col >= 0 )
    {
      // -t keeps values without a timepoint; they take the general path
      cursor c( db, "SELECT count(*) FROM " + quote_ident( F.table ) + " AS t WHERE "
                + ( e_col >= 0 ? col( e_col ) : col( t_col ) ) + " IS NULL" );
      if ( c.next() && c.text( 0 ) != "0" ) return -1;
    }
  for ( const auto & v : F.tvars ) F.present += ( F.present.empty() ? "(" : " OR " ) + v.sql + " IS NOT NULL";
  F.present += ")";

  // Pre-pass: level combinations (strata), numbered by first emission over
  // the whole table, with selected value counts.
  auto & combos = F.combos;
  {
    std::string q = "SELECT ";
    for ( size_t f = 0; f < nf; ++f )
      q += "CAST(" + F.fsql[f] + " AS " + read_type( F.ftypes[f] ) + "), ";
    q += "min(t._seq)";
    for ( const auto & v : F.tvars ) q += ", count(" + v.sql + ") FILTER (WHERE " + F.where + ")";
    q += ", count(*) FILTER (WHERE " + F.where + " AND " + F.present + ")";
    q += " FROM " + quote_ident( F.table ) + " AS t";
    if ( nf ) q += " GROUP BY ALL";
    rows_t r( db, q );
    while ( r.next() )
      for ( idx_t i = 0; i < r.size; ++i )
        {
          if ( ! rows_t::ok( r.valid( nf ), i ) ) continue;   // empty table
          combo_t c;
          for ( size_t f = 0; f < nf; ++f )
            {
              c.values.push_back( read_cell( r, f, i, F.ftypes[f] ) );
              c.levels.push_back( level_text( c.values.back() ) );
            }
          c.first = r.data<int64_t>( nf )[i];
          for ( size_t v = 0; v < nv; ++v ) c.counts.push_back( r.data<int64_t>( nf + 1 + v )[i] );
          c.rows = r.data<int64_t>( nf + 1 + nv )[i];
          combos.push_back( std::move( c ) );
        }
  }
  std::sort( combos.begin(), combos.end(), []( const combo_t & a, const combo_t & b ) { return a.first < b.first; } );

  // strata kept by level filters, holding values
  for ( size_t k = 0; k < combos.size(); ++k )
    {
      combos[k].rank = int( k );
      bool keep = combos[k].rows > 0;
      for ( size_t f = 0; f < nf && keep; ++f )
        {
          const auto r = level_requests.find( F.fnames[f] );
          if ( r != level_requests.end() && ! r->second->includes( combos[k].levels[f] ) ) keep = false;
        }
      if ( keep ) F.selected.push_back( int( k ) );
    }
  if ( F.selected.empty() ) return 0;

  // individuals by name, with their stored refs and selected rows
  {
    std::map<int64_t,std::string> names;
    {
      cursor c( db, "SELECT indiv_ref, indiv_id FROM luna_individuals" );
      while ( c.next() ) names[ std::stoll( c.text( 0 ) ) ] = c.text( 1 );
    }
    rows_t r( db, "SELECT t._indiv, count(*) FROM " + quote_ident( F.table ) + " AS t WHERE "
              + F.where + " AND " + F.present + " GROUP BY 1" );
    while ( r.next() )
      for ( idx_t i = 0; i < r.size; ++i )
        {
          const int64_t ref = r.data<int64_t>( 0 )[i];
          auto & p = F.persons[ names.at( ref ) ];
          p.refs.push_back( ref );
          p.rows += r.data<int64_t>( 1 )[i];
        }
  }
  files.push_back( std::move( F ) );
  t_plan += std::chrono::duration<double>( std::chrono::steady_clock::now() - started_at ).count();
  return 0;
}

// Writes the planned inputs' wide output. Returns false, having written
// nothing, if an individual appears in more than one input: the general path
// then merges their rows.
bool fast_emit()
{
  using namespace fast;
  const bool verbose = std::getenv( "DESTRAT_FAST_VERBOSE" ) != nullptr;
  const auto started_at = std::chrono::steady_clock::now();
  double t_read = 0, t_sort = 0;

  // individuals by name, each from one input
  struct who_t { size_t file; const std::string * name; const person_t * person; };
  std::vector<who_t> everyone;
  {
    std::map<std::string,who_t> named;   // (names point into files[].persons)
    for ( size_t f = 0; f < files.size(); ++f )
      for ( const auto & p : files[f].persons )
        if ( ! named.emplace( p.first, who_t{ f, &p.first, &p.second } ).second )
          {
            std::cerr << "destrat: individual " << p.first
                      << " appears in several inputs; using the general reader (slower)\n";
            return false;
          }
    for ( const auto & p : named ) everyone.push_back( p.second );
  }
  if ( files.empty() ) return true;
  if ( verbose ) std::cerr << "destrat: plan " << t_plan << "s\n";

  const unsigned nthreads = fast_threads();
  std::vector<std::string> row_factors;              // visible row factors, header order
  for ( const auto & f : rfacs ) if ( ! f.empty() && f[0] != '_' ) row_factors.push_back( f );

  // output variables (with any selected value in any input), sorted by name
  std::vector<std::string> out_names;
  {
    std::set<std::string> named;
    for ( const auto & F : files )
      for ( size_t v = 0; v < F.tvars.size(); ++v )
        {
          int64_t n = 0;
          for ( const int k : F.selected ) n += F.combos[k].counts[v];
          if ( n ) named.insert( F.tvars[v].name );
        }
    out_names.assign( named.begin(), named.end() );
  }

  // columns (labels over all inputs, sorted) and each input's row parts
  std::vector<std::string> column_labels;
  {
    std::map<std::string,int> labels;
    std::vector<std::map<int,std::string>> label_of( files.size() );
    for ( size_t fi = 0; fi < files.size(); ++fi )
      {
        file_t & F = files[fi];
        std::map<std::vector<std::string>,int> parts;
        for ( const int k : F.selected )
          {
            std::map<std::string,std::string> levels;
            for ( size_t f = 0; f < F.fnames.size(); ++f ) levels[ F.fnames[f] ] = F.combos[k].levels[f];
            std::string label;
            for ( const auto & factor : column_order )
              {
                const auto level = levels.find( factor );
                if ( level == levels.end() ) continue;
                if ( ! label.empty() ) label += options.strata_delim;
                label += factor + options.faclvl_delim + level->second;
              }
            if ( label.empty() ) label = ".";
            labels.emplace( label, 0 );
            label_of[fi][k] = label;
            std::vector<std::string> part;
            for ( const auto & factor : row_factors )
              {
                const auto level = levels.find( factor );
                part.push_back( level == levels.end() ? std::string() : level->second );
              }
            F.combos[k].row_part = parts.emplace( part, int( parts.size() ) ).first->second;
          }
        F.row_parts.resize( parts.size() );
        for ( const auto & p : parts ) F.row_parts[ p.second ] = p.first;
      }
    // columns are printed sorted by label (as sorted_output_columns)
    int n = 0;
    for ( auto & l : labels ) { l.second = n++; column_labels.push_back( l.first ); }
    for ( size_t fi = 0; fi < files.size(); ++fi )
      for ( const int k : files[fi].selected ) files[fi].combos[k].column = labels.at( label_of[fi].at( k ) );
  }
  const size_t ncols = column_labels.size(), ngrid = out_names.size() * ncols;
  for ( auto & F : files )
    {
      F.grid_of_var.assign( F.tvars.size(), -1 );
      F.var_of_out.assign( out_names.size(), -1 );
      for ( size_t v = 0; v < F.tvars.size(); ++v )
        {
          const auto at = std::lower_bound( out_names.begin(), out_names.end(), F.tvars[v].name );
          if ( at == out_names.end() || *at != F.tvars[v].name ) continue;
          F.grid_of_var[v] = int( at - out_names.begin() );
          F.var_of_out[ size_t( F.grid_of_var[v] ) ] = int( v );
        }
    }

  // header and (Parquet) column types
  std::vector<std::string> header{ "ID" };
  for ( const auto & f : row_factors ) header.push_back( f );
  for ( const auto & name : out_names )
    for ( const auto & label : column_labels )
      header.push_back( options.prepend + name + ( label != "." ? "." + label : "" ) );
  const bool to_parquet = ! parquet.path.empty();
  const bool aggregate = aggregate_requested(), empty_rows = options.print_empty_rows;
  const bool registry = aggregate || empty_rows;   // needs the global row list
  std::vector<std::string> types{ "VARCHAR" };
  if ( to_parquet )
    {
      for ( size_t i = 0; i < row_factors.size(); ++i )
        {
          std::set<int> kinds;
          const std::string & f = row_factors[i];
          if ( f == "E" || f == "T" )
            {
              const auto c = level_cell( f, f == "E" ? "1" : "1_2" );
              if ( c.kind != cell_t::null ) kinds.insert( c.kind );
            }
          else
            for ( const auto & F : files )
              for ( const auto & part : F.row_parts )
                {
                  const auto c = level_cell( f, part[i] );
                  if ( c.kind != cell_t::null ) kinds.insert( c.kind );
                }
          types.push_back( combine_types( kinds ) );
        }
      for ( size_t j = 0; j < out_names.size(); ++j )
        for ( size_t c = 0; c < ncols; ++c )
          {
            std::set<int> kinds;
            for ( const auto & F : files )
              {
                const int v = F.var_of_out[j];
                if ( v < 0 ) continue;
                int64_t n = 0;
                for ( const int k : F.selected ) if ( F.combos[k].column == int( c ) ) n += F.combos[k].counts[ size_t( v ) ];
                if ( n ) kinds.insert( value_kind( F.tvars[ size_t( v ) ].type ) );
              }
            types.push_back( combine_types( kinds ) );
          }
    }
  // Parquet streams through a table function into COPY unless column names
  // clash (case-insensitively, as DuckDB compares them): then the general
  // writer reports the error as before.
  bool stream_parquet = to_parquet;
  {
    std::set<std::string> lower;
    for ( auto name : header )
      {
        std::transform( name.begin(), name.end(), name.begin(), []( unsigned char c ) { return char( std::tolower( c ) ); } );
        if ( ! lower.insert( name ).second ) stream_parquet = false;
      }
  }
  if ( to_parquet && ! stream_parquet ) parquet.columns( header, types );
  if ( ! to_parquet && ! aggregate )
    {
      for ( size_t i = 0; i < header.size(); ++i ) output() << ( i ? "\t" : "" ) << header[i];
      output() << '\n';
    }

  // One DuckDB instance, every input attached read-only (as d0, d1, ...).
  connection db;
  db.open( nullptr );
  db.exec( "SET threads = " + std::to_string( nthreads ) );
  for ( size_t fi = 0; fi < files.size(); ++fi )
    {
      file_t & F = files[fi];
      const std::string alias = quote_ident( "d" + std::to_string( fi ) );
      db.exec( "ATTACH " + quote_sql( F.path, '\'' ) + " AS " + alias + " (READ_ONLY)" );
      const size_t nf = F.fnames.size();
      std::string & q = F.rows_sql;
      F.idx_sql = nf ? "s.idx" : std::to_string( F.selected[0] );
      q = "SELECT t._indiv, " + F.idx_sql + ", t._seq";
      if ( F.e_col >= 0 ) q += ", CAST(" + F.e_sql + " AS BIGINT)";
      if ( F.t_col >= 0 ) q += ", CAST(" + F.t0_sql + " AS UBIGINT), CAST(" + F.t1_sql + " AS UBIGINT)";
      F.first_var = 3 + ( F.e_col >= 0 ? 1 : 0 ) + ( F.t_col >= 0 ? 2 : 0 );
      for ( const auto & v : F.tvars ) q += ", CAST(" + v.sql + " AS " + read_type( v.type ) + ")";
      std::string & from = F.from_sql;
      from = " FROM " + alias + ".main." + quote_ident( F.table ) + " AS t";
      if ( nf )
        {
          std::string on;
          for ( size_t f = 0; f < nf; ++f )
            on += ( f ? " AND " : "" ) + std::string( "CAST(" ) + F.fsql[f] + " AS "
              + read_type( F.ftypes[f] ) + ") IS NOT DISTINCT FROM s.c" + std::to_string( f );
          from += " JOIN temp.luna_fast_" + std::to_string( fi ) + " AS s ON " + on;
        }
      from += " WHERE " + F.where + " AND " + F.present;
      q += from;
    }

  // The selected strata of each input, for its row query's join. Temp tables
  // belong to one connection, so each reading connection makes its own.
  auto make_selections = [&]( duckdb_connection con ) {
    for ( size_t fi = 0; fi < files.size(); ++fi )
      {
        const file_t & F = files[fi];
        const size_t nf = F.fnames.size();
        if ( ! nf ) continue;
        const std::string name = "luna_fast_" + std::to_string( fi );
        std::string ddl = "CREATE OR REPLACE TEMP TABLE " + name + "(idx INTEGER";
        for ( size_t f = 0; f < nf; ++f )
          ddl += ", c" + std::to_string( f ) + " " + read_type( F.ftypes[f] );
        {
          duckdb_result res;
          const bool made = duckdb_query( con, ( ddl + ")" ).c_str(), &res ) == DuckDBSuccess;
          const std::string e = made ? "" : duckdb_result_error( &res );
          duckdb_destroy_result( &res );
          if ( ! made ) throw std::runtime_error( e );
        }
        duckdb_appender app = nullptr;
        if ( duckdb_appender_create_ext( con, "temp", "main", name.c_str(), &app ) != DuckDBSuccess )
          {
            duckdb_appender_destroy( &app );
            throw std::runtime_error( "creating stratum selection" );
          }
        auto ok = [&]( duckdb_state st ) {
          if ( st == DuckDBSuccess ) return;
          const std::string e = duckdb_appender_error( app ) ? duckdb_appender_error( app ) : "appending stratum selection";
          duckdb_appender_destroy( &app );
          throw std::runtime_error( e );
        };
        for ( const int k : F.selected )
          {
            ok( duckdb_append_int32( app, k ) );
            for ( const auto & v : F.combos[k].values )
              switch ( v.kind ) {
              case cell_t::integer: ok( duckdb_append_int64( app, v.i ) ); break;
              case cell_t::real: ok( duckdb_append_double( app, v.d ) ); break;
              case cell_t::boolean: ok( duckdb_append_bool( app, v.i != 0 ) ); break;
              case cell_t::text: ok( duckdb_append_varchar_length( app, v.s.data(), v.s.size() ) ); break;
              default: ok( duckdb_append_null( app ) );
              }
            ok( duckdb_appender_end_row( app ) );
          }
        ok( duckdb_appender_close( app ) );
        duckdb_appender_destroy( &app );
      }
  };

  // Row parts shared across inputs (by their levels).
  std::vector<std::vector<std::string>> gparts;
  {
    std::map<std::vector<std::string>,int> ids;
    for ( auto & F : files )
      for ( const auto & part : F.row_parts )
        {
          const auto r = ids.emplace( part, int( gparts.size() ) );
          if ( r.second ) gparts.push_back( part );
          F.part_global.push_back( r.first->second );
        }
  }

  // -e and summaries: every output row of every input, numbered in order of
  // first encounter as the general path streams values (input by input;
  // within one, by stratum, then emission order), identified by its levels.
  struct gkey_t {
    int part; int64_t e; uint64_t s0, s1;
    bool operator==( const gkey_t & o ) const { return part == o.part && e == o.e && s0 == o.s0 && s1 == o.s1; }
  };
  struct gkey_hash {
    size_t operator()( const gkey_t & k ) const
    {
      uint64_t h = uint64_t( k.part ) * 0x9e3779b97f4a7c15ULL;
      for ( const uint64_t v : { uint64_t( k.e ), k.s0, k.s1 } ) h = ( h ^ v ) * 0xff51afd7ed558ccdULL + ( h >> 29 );
      return size_t( h );
    }
  };
  std::vector<gkey_t> grows;
  std::unordered_map<gkey_t,uint32_t,gkey_hash> grow_id;
  auto gkey = [&]( const file_t & F, int row_part, int64_t epoch, uint64_t start, uint64_t stop ) {
    timepoint_t tp;
    if ( F.e_col >= 0 ) tp.epoch = int( epoch );
    if ( F.t_col >= 0 ) { tp.start = start; tp.stop = stop; }
    return gkey_t{ F.part_global[ size_t( row_part ) ], tp.is_epoch() ? int64_t( tp.epoch ) : -1,
                   tp.is_interval() ? tp.start : 0, tp.is_interval() ? tp.stop : 0 };
  };
  if ( registry )
    {
      make_selections( db.handle );
      for ( const auto & F : files )
        {
          std::string q = "SELECT " + F.idx_sql;
          if ( F.e_col >= 0 ) q += ", CAST(" + F.e_sql + " AS BIGINT)";
          if ( F.t_col >= 0 ) q += ", CAST(" + F.t0_sql + " AS UBIGINT), CAST(" + F.t1_sql + " AS UBIGINT)";
          q += ", min(t._seq)" + F.from_sql + " GROUP BY ALL";
          const idx_t tc = F.e_col >= 0 ? 2 : 1, sc = tc + ( F.t_col >= 0 ? 2 : 0 );
          std::unordered_map<gkey_t,std::pair<int,int64_t>,gkey_hash> first;
          rows_t r( db, q );
          while ( r.next() )
            for ( idx_t i = 0; i < r.size; ++i )
              {
                const combo_t & c = F.combos[ size_t( r.data<int32_t>( 0 )[i] ) ];
                const gkey_t k = gkey( F, c.row_part, F.e_col >= 0 ? r.data<int64_t>( 1 )[i] : -1,
                                       F.t_col >= 0 ? r.data<uint64_t>( tc )[i] : 0,
                                       F.t_col >= 0 ? r.data<uint64_t>( tc + 1 )[i] : 0 );
                const std::pair<int,int64_t> o( c.rank, r.data<int64_t>( sc )[i] );
                const auto at = first.emplace( k, o ).first;
                if ( o < at->second ) at->second = o;
              }
          std::vector<std::pair<std::pair<int,int64_t>,gkey_t>> order;
          for ( const auto & x : first ) order.push_back( { x.second, x.first } );
          std::sort( order.begin(), order.end(), []( const auto & a, const auto & b ) { return a.first < b.first; } );
          for ( const auto & x : order )
            if ( grow_id.emplace( x.second, uint32_t( grows.size() ) ).second ) grows.push_back( x.second );
        }
    }

  // Rows, a batch of individuals (all from one input) at a time. Batches are
  // independent: worker threads each read, order and lay out whole batches on
  // their own DuckDB connection while the main thread writes finished batches
  // strictly in order, so the output does not depend on the number of threads.
  int64_t max_ref = 0, total_rows = 0;
  for ( const auto & F : files )
    for ( const auto & p : F.persons )
      {
        total_rows += p.second.rows;
        for ( const int64_t ref : p.second.refs ) max_ref = std::max( max_ref, ref );
      }
  // a few batches per thread, of 0.5M-2M rows (8M on one thread)
  const int64_t batch_rows = nthreads == 1 ? 8000000
    : std::max<int64_t>( 500000, std::min<int64_t>( 2000000, total_rows / ( int64_t( nthreads ) * 4 ) + 1 ) );

  struct group_t {
    size_t file = 0;
    std::vector<std::pair<const std::string *,const person_t *>> members;
  };
  std::vector<group_t> groups;
  {
    int64_t pending = 0;
    for ( const auto & who : everyone )
      {
        if ( groups.empty() || groups.back().file != who.file || pending >= batch_rows )
          {
            groups.emplace_back();
            groups.back().file = who.file;
            pending = 0;
          }
        groups.back().members.emplace_back( who.name, who.person );
        pending += who.person->rows;
      }
  }

  // Row factors typed for Parquet: once per row part (E and T vary by row).
  // level_cell() is also called here for E and T so that later calls in worker
  // threads only look up factor_kinds.
  for ( auto & F : files )
    {
      F.part_cells.assign( F.row_parts.size(), {} );
      for ( size_t k = 0; k < F.row_parts.size(); ++k )
        for ( size_t i = 0; i < row_factors.size(); ++i )
          F.part_cells[k].push_back( row_factors[i] == "E" || row_factors[i] == "T" ? cell_t() : level_cell( row_factors[i], F.row_parts[k][i] ) );
    }
  std::vector<std::vector<cell_t>> gpart_cells( gparts.size() );
  for ( size_t k = 0; k < gparts.size(); ++k )
    for ( size_t i = 0; i < row_factors.size(); ++i )
      gpart_cells[k].push_back( row_factors[i] == "E" || row_factors[i] == "T" ? cell_t() : level_cell( row_factors[i], gparts[k][i] ) );
  const bool e_integer = level_cell( "E", "1" ).kind == cell_t::integer;
  level_cell( "T", "1_2" );

  constexpr uint32_t none = UINT32_MAX;
  struct work_t {
    batch_t b;
    std::vector<int> member_of;
    std::vector<uint32_t> order, cells, first_of, slot, local_of;
    std::unordered_map<std::string,uint32_t> keyed;   // intervals / sparse epochs
    size_t n = 0, lo = 0, hi = 0;
    const group_t * group = nullptr;
    const file_t * file = nullptr;
    const std::string * id = nullptr;
    double t_read = 0, t_sort = 0;
  };
  auto new_work = [&]() {
    work_t w;
    w.member_of.assign( size_t( max_ref ) + 1, -1 );
    return w;
  };

  // Reads one batch and puts its rows in emission order.
  auto load_group = [&]( work_t & w, duckdb_connection con, const group_t & g ) {
    auto clock0 = std::chrono::steady_clock::now();
    if ( w.group ) for ( const auto & p : w.group->members ) for ( const int64_t ref : p.second->refs ) w.member_of[ size_t( ref ) ] = -1;
    w.group = &g;
    const file_t & F = files[ g.file ];
    w.file = &F;
    const size_t nv = F.tvars.size();
    batch_t & b = w.b;
    b.indiv.clear(); b.seq.clear(); b.epoch.clear(); b.start.clear(); b.stop.clear(); b.combo.clear();
    b.values.resize( nv );
    for ( size_t v = 0; v < nv; ++v )
      {
        b.values[v].clear();
        b.values[v].kind = value_kind( F.tvars[v].type );
        b.values[v].timepoint = F.tvars[v].type == ltype::timepoint;
      }
    std::string refs;
    for ( size_t k = 0; k < g.members.size(); ++k )
      for ( const int64_t ref : g.members[k].second->refs )
        {
          refs += ( refs.empty() ? "" : "," ) + std::to_string( ref );
          w.member_of[ size_t( ref ) ] = int( k );
        }
    {
      rows_t r( con, F.rows_sql + " AND t._indiv IN (" + refs + ")" );
      while ( r.next() )
        {
          const idx_t m = r.size;
          auto put = [&]( auto & to, const auto * from ) { to.insert( to.end(), from, from + m ); };
          put( b.indiv, r.data<int64_t>( 0 ) );
          put( b.combo, r.data<int32_t>( 1 ) );
          put( b.seq, r.data<int64_t>( 2 ) );
          if ( F.e_col >= 0 ) put( b.epoch, r.data<int64_t>( 3 ) );
          if ( F.t_col >= 0 ) { const idx_t tc = F.e_col >= 0 ? 4 : 3; put( b.start, r.data<uint64_t>( tc ) ); put( b.stop, r.data<uint64_t>( tc + 1 ) ); }
          for ( size_t v = 0; v < nv; ++v )
            if ( F.grid_of_var[v] >= 0 ) b.values[v].append( r, F.first_var + v, m );
        }
    }
    const size_t n = w.n = b.seq.size();
    auto clock1 = std::chrono::steady_clock::now();
    w.t_read += std::chrono::duration<double>( clock1 - clock0 ).count();

    // Emission order: individual (by name), stratum, then _seq. Bucket rows
    // by (individual, stratum), then order each bucket by _seq.
    const size_t nranks = F.combos.size();
    auto & order = w.order;
    order.resize( n );
    std::vector<size_t> bucket( n );
    for ( size_t i = 0; i < n; ++i )
      bucket[i] = size_t( w.member_of[ size_t( b.indiv[i] ) ] ) * nranks + size_t( F.combos[ b.combo[i] ].rank );
    const size_t nbuckets = g.members.size() * nranks;
    std::vector<size_t> bounds;
    if ( nbuckets <= 4 * n + 1024 )
      {
        bounds.assign( nbuckets + 1, 0 );
        for ( size_t i = 0; i < n; ++i ) ++bounds[ bucket[i] + 1 ];
        for ( size_t k = 0; k < nbuckets; ++k ) bounds[k + 1] += bounds[k];
        std::vector<size_t> at( bounds.begin(), bounds.end() - 1 );
        for ( size_t i = 0; i < n; ++i ) order[ at[ bucket[i] ]++ ] = uint32_t( i );
      }
    else
      {
        std::iota( order.begin(), order.end(), 0 );
        std::stable_sort( order.begin(), order.end(), [&]( uint32_t x, uint32_t y ) { return bucket[x] < bucket[y]; } );
        bounds.push_back( 0 );
        for ( size_t j = 1; j <= n; ++j )
          if ( j == n || bucket[ order[j] ] != bucket[ order[j - 1] ] ) bounds.push_back( j );
      }
    for ( size_t k = 0; k + 1 < bounds.size(); ++k )
      {
        auto from = order.begin() + std::ptrdiff_t( bounds[k] ), to = order.begin() + std::ptrdiff_t( bounds[k + 1] );
        auto by_seq = [&]( uint32_t x, uint32_t y ) { return b.seq[x] < b.seq[y]; };
        if ( ! std::is_sorted( from, to, by_seq ) ) std::sort( from, to, by_seq );
      }
    w.t_sort += std::chrono::duration<double>( std::chrono::steady_clock::now() - clock1 ).count();
    w.lo = w.hi = 0;
  };

  // The output rows of the individual whose stored rows start at w.lo.
  auto load_person = [&]( work_t & w ) {
    const file_t & F = *w.file;
    const batch_t & b = w.b;
    const auto & order = w.order;
    const size_t lo = w.lo, n = w.n, nv = F.tvars.size(), nparts = F.row_parts.size();
    const int g = w.member_of[ size_t( b.indiv[ order[lo] ] ) ];
    size_t hi = lo;
    while ( hi < n && w.member_of[ size_t( b.indiv[ order[hi] ] ) ] == g ) ++hi;
    w.hi = hi;
    w.id = w.group->members[ size_t( g ) ].first;
    // keyed by (row part, timepoint label), in first-encounter order
    int64_t lo_e = 0, hi_e = 0;
    if ( F.e_col >= 0 )
      {
        lo_e = hi_e = b.epoch[ order[lo] ];
        for ( size_t j = lo; j < hi; ++j ) { lo_e = std::min( lo_e, b.epoch[ order[j] ] ); hi_e = std::max( hi_e, b.epoch[ order[j] ] ); }
      }
    const uint64_t span = F.e_col >= 0 ? uint64_t( hi_e - lo_e ) + 1 : 1;
    const bool direct = F.t_col < 0 && span <= 64 * ( hi - lo ) + 1024 && nparts * span <= 4 * ( hi - lo ) + ( uint64_t( 1 ) << 20 );
    if ( direct ) w.slot.assign( nparts * span, none );
    w.keyed.clear();
    w.first_of.clear();
    w.cells.clear();
    for ( size_t j = lo; j < hi; ++j )
      {
        const uint32_t x = order[j];
        const combo_t & c = F.combos[ b.combo[x] ];
        uint32_t * at;
        if ( direct )   // an epoch of -1 (label ".") is its own key here too
          at = &w.slot[ size_t( c.row_part ) * span + ( F.e_col >= 0 ? uint64_t( b.epoch[x] - lo_e ) : 0 ) ];
        else
          {
            timepoint_t tp;
            if ( F.e_col >= 0 ) tp.epoch = int( b.epoch[x] );
            if ( F.t_col >= 0 ) { tp.start = b.start[x]; tp.stop = b.stop[x]; }
            const int64_t e = tp.is_epoch() ? tp.epoch : -1;
            const uint64_t s0 = tp.is_interval() ? tp.start : 0, s1 = tp.is_interval() ? tp.stop : 0;
            std::string key( reinterpret_cast<const char *>( &c.row_part ), sizeof c.row_part );
            key.append( reinterpret_cast<const char *>( &e ), sizeof e );
            key.append( reinterpret_cast<const char *>( &s0 ), sizeof s0 );
            key.append( reinterpret_cast<const char *>( &s1 ), sizeof s1 );
            at = &w.keyed.try_emplace( std::move( key ), none ).first->second;
          }
        if ( *at == none )
          {
            *at = uint32_t( w.first_of.size() );
            w.first_of.push_back( x );
            w.cells.resize( w.cells.size() + ngrid, none );
          }
        const size_t base = size_t( *at ) * ngrid + size_t( c.column );
        for ( size_t v = 0; v < nv; ++v )
          if ( F.grid_of_var[v] >= 0 && b.values[v].ok[x] )
            w.cells[ base + size_t( F.grid_of_var[v] ) * ncols ] = x;
      }
  };

  // An output row: its levels and its cells (null for a row the person lacks,
  // which -e prints with every cell missing), and its global row.
  struct row_t {
    const std::vector<std::string> * part;
    const std::vector<cell_t> * part_cells;
    int64_t epoch;
    uint64_t start, stop;
    const uint32_t * cells;
    uint32_t grow;
  };
  auto global_row = [&]( uint32_t gr ) {
    const gkey_t & k = grows[gr];
    return row_t{ &gparts[ size_t( k.part ) ], &gpart_cells[ size_t( k.part ) ], k.e, k.s0, k.s1, nullptr, gr };
  };

  // Calls f( row ) for each output row of the loaded batch, person by person
  // (w.id): a person's rows in first-encounter order, or with -e every global
  // row in order.
  auto each_row = [&]( work_t & w, auto && f ) {
    const file_t & F = *w.file;
    const batch_t & b = w.b;
    auto stored = [&]( size_t o ) {
      const uint32_t x = w.first_of[o];
      const int part = F.combos[ b.combo[x] ].row_part;
      row_t r{ &F.row_parts[ size_t( part ) ], &F.part_cells[ size_t( part ) ],
               F.e_col >= 0 ? b.epoch[x] : -1, F.t_col >= 0 ? b.start[x] : 0, F.t_col >= 0 ? b.stop[x] : 0,
               &w.cells[ o * ngrid ], 0 };
      if ( registry ) r.grow = grow_id.at( gkey( F, part, r.epoch, r.start, r.stop ) );
      return r;
    };
    for ( w.lo = 0; w.lo < w.n; w.lo = w.hi )
      {
        load_person( w );
        if ( ! empty_rows )
          for ( size_t o = 0; o < w.first_of.size(); ++o ) f( stored( o ) );
        else
          {
            w.local_of.assign( grows.size(), none );
            for ( size_t o = 0; o < w.first_of.size(); ++o ) w.local_of[ stored( o ).grow ] = uint32_t( o );
            for ( uint32_t gr = 0; gr < grows.size(); ++gr )
              f( w.local_of[gr] != none ? stored( w.local_of[gr] ) : global_row( gr ) );
          }
      }
  };

  // The batch values of the variable in grid cell g (set only when present).
  auto values_of = [&]( const work_t & w, size_t g ) -> const values_t & {
    return w.b.values[ size_t( w.file->var_of_out[ g / ncols ] ) ];
  };

  // A row-factor level of an output row.
  auto level = [&]( const row_t & r, size_t i, std::string & out ) {
    const std::string & f = row_factors[i];
    char buf[48];
    if ( f == "E" )
      {
        if ( r.epoch != -1 ) out.append( buf, std::to_chars( buf, buf + sizeof buf, int( r.epoch ) ).ptr );
        else out += '.';
      }
    else if ( f == "T" )
      {
        if ( ! ( r.start == 0 && r.stop == 0 ) )
          {
            out.append( buf, std::to_chars( buf, buf + sizeof buf, r.start ).ptr );
            out += options.dump_directory.empty() ? '_' : '-';
            out.append( buf, std::to_chars( buf, buf + sizeof buf, r.stop ).ptr );
          }
        else out += '.';
      }
    else out += ( *r.part )[i];
  };

  // Text: one batch formatted.
  auto format_batch = [&]( work_t & w, std::string & text ) {
    each_row( w, [&]( const row_t & r ) {
      text += *w.id;
      for ( size_t i = 0; i < row_factors.size(); ++i ) { text += '\t'; level( r, i, text ); }
      for ( size_t g = 0; g < ngrid; ++g )
        {
          text += '\t';
          if ( ! r.cells || r.cells[g] == none ) text += "NA";
          else values_of( w, g ).text( r.cells[g], text );
        }
      text += '\n';
    } );
  };

  // Summaries: one batch's contributions, merged by the main thread in batch
  // order (so each cell's values are in person order, as display_aggregate
  // collects them). Values are numbers as the general path reads them: the
  // printed text (luna_reader::cell_text) parsed back.
  struct halt_error : std::runtime_error { using std::runtime_error::runtime_error; };
  struct product_t {
    std::string text;
    std::vector<std::pair<uint64_t,double>> values;            // (row * ngrid + cell, value)
    std::unordered_map<uint32_t,uint64_t> row_counts;           // --tabulate
    std::unordered_map<std::string,uint64_t> value_counts;     // --tabulate -v: (row, cell, text)
    bool done = false;
    std::exception_ptr error;
  };
  auto number = [&]( const values_t & v, uint32_t x, double & out ) -> bool {
    switch ( v.kind ) {
    case cell_t::integer: out = double( v.i[x] ); return true;
    case cell_t::boolean: out = v.i[x] ? 1 : 0; return true;
    case cell_t::real:
      {
        const double d = v.d[x];
        if ( std::isfinite( d ) && d == std::floor( d ) && d > -9.2233720368547e18 && d < 9.2233720368547e18 )
          { out = double( int64_t( d ) ); return true; }
        char buf[64];
        const std::string t( buf, size_t( luna_reader::sqlite_real_text( d, buf ) ) );
        if ( ! Helper::str2dbl( t, &out ) || ! std::isfinite( out ) )
          throw halt_error( "cannot summarize nonnumeric value '" + t + "'" );
        return true;
      }
    default:
      {
        const std::string & t = v.s[x];
        if ( t.empty() || t == "NA" ) return false;
        if ( ! Helper::str2dbl( t, &out ) || ! std::isfinite( out ) )
          throw halt_error( "cannot summarize nonnumeric value '" + t + "'" );
        return true;
      }
    }
  };
  auto summarize_batch = [&]( work_t & w, product_t & p ) {
    each_row( w, [&]( const row_t & r ) {
      if ( options.tabulate && ! requested_variables ) { ++p.row_counts[ r.grow ]; return; }
      for ( size_t g = 0; g < ngrid; ++g )
        {
          const uint32_t x = r.cells[g];
          if ( x == none ) continue;
          const values_t & v = values_of( w, g );
          if ( options.tabulate )
            {
              const std::string text = luna_reader::cell_text( v.cell( x ) );
              if ( text.empty() || text == "NA" ) continue;
              const uint32_t g32 = uint32_t( g );
              std::string key( reinterpret_cast<const char *>( &r.grow ), sizeof r.grow );
              key.append( reinterpret_cast<const char *>( &g32 ), sizeof g32 );
              ++p.value_counts[ key + text ];
            }
          else
            {
              double d;
              if ( number( v, x, d ) ) p.values.emplace_back( uint64_t( r.grow ) * ngrid + g, d );
            }
        }
    } );
  };

  // Parquet: one batch laid out as typed columns (with the types the general
  // writer declares, and its conversions: parquet_table::append), then
  // written by COPY from a table function serving those columns.
  enum { col_bigint, col_double, col_boolean, col_varchar };
  std::vector<int> col_type;
  for ( const auto & t : types )
    col_type.push_back( t == "BIGINT" ? col_bigint : t == "DOUBLE" ? col_double : t == "BOOLEAN" ? col_boolean : col_varchar );
  struct column_t {
    std::vector<int64_t> i;
    std::vector<double> d;
    std::vector<uint8_t> b, valid;
    std::vector<std::string_view> s;
  };
  struct columns_t {
    std::vector<column_t> cols;
    std::deque<std::string> arena;   // text made for this batch
    size_t rows = 0;
    void clear() { for ( auto & c : cols ) { c.i.clear(); c.d.clear(); c.b.clear(); c.valid.clear(); c.s.clear(); } arena.clear(); rows = 0; }
  };
  auto layout_batch = [&]( work_t & w, columns_t & out ) {
    out.cols.resize( types.size() );
    out.clear();
    auto push = [&]( size_t c, bool ok ) {   // a slot in column c
      column_t & col = out.cols[c];
      col.valid.push_back( ok );
      switch ( col_type[c] ) {
      case col_bigint: col.i.push_back( 0 ); break;
      case col_double: col.d.push_back( 0 ); break;
      case col_boolean: col.b.push_back( 0 ); break;
      default: col.s.emplace_back();
      }
      return &col;
    };
    auto put_cell = [&]( size_t c, const cell_t & v ) {
      column_t * col = push( c, v.kind != cell_t::null );
      if ( v.kind == cell_t::null ) return;
      switch ( col_type[c] ) {
      case col_bigint: col->i.back() = v.i; break;
      case col_double: col->d.back() = v.kind == cell_t::real ? v.d : double( v.i ); break;
      case col_boolean: col->b.back() = v.i != 0; break;
      default:
        if ( v.kind == cell_t::text ) { out.arena.push_back( v.s ); col->s.back() = out.arena.back(); }
        else { out.arena.push_back( luna_reader::cell_text( v ) ); col->s.back() = out.arena.back(); }
      }
    };
    std::string l;
    each_row( w, [&]( const row_t & r ) {
      size_t c = 0;
      push( c++, true )->s.back() = *w.id;
      for ( size_t i = 0; i < row_factors.size(); ++i, ++c )
        {
          const std::string & f = row_factors[i];
          if ( f == "E" && e_integer && col_type[c] == col_bigint )
            {
              const bool ok = r.epoch != -1;
              push( c, ok )->i.back() = ok ? int( r.epoch ) : 0;
            }
          else if ( f == "E" || f == "T" ) { l.clear(); level( r, i, l ); put_cell( c, level_cell( f, l ) ); }
          else
            {
              const cell_t & v = ( *r.part_cells )[i];
              if ( v.kind == cell_t::text && col_type[c] == col_varchar ) push( c, true )->s.back() = v.s;
              else put_cell( c, v );
            }
        }
      const uint32_t * row = r.cells;
      for ( size_t g = 0; g < ngrid; ++g, ++c )
        {
          if ( ! row || row[g] == none ) { push( c, false ); continue; }
          const values_t & v = values_of( w, g );
          if ( ! v.ok[ row[g] ] ) { push( c, false ); continue; }
          if ( col_type[c] == col_double && v.kind == cell_t::real ) push( c, true )->d.back() = v.d[ row[g] ];
          else if ( col_type[c] == col_bigint && v.kind == cell_t::integer ) push( c, true )->i.back() = v.i[ row[g] ];
          else if ( col_type[c] == col_varchar && v.kind == cell_t::text ) push( c, true )->s.back() = v.s[ row[g] ];
          else put_cell( c, v.cell( row[g] ) );
        }
      ++out.rows;
    } );
  };

  // A private in-memory DuckDB (one thread) that writes a columns_t to a
  // Parquet file through a table function.
  struct parquet_out_t {
    const std::vector<std::string> * names = nullptr;
    const std::vector<int> * kinds = nullptr;
    const columns_t * src = nullptr;
    size_t at = 0;
    std::string error;
    connection out;
  };
  auto open_parquet_out = [&]( parquet_out_t & po ) {
    po.names = &header; po.kinds = &col_type;
    po.out.open( nullptr );
    po.out.exec( "SET threads = 1" );
    duckdb_table_function tf = duckdb_create_table_function();
    duckdb_table_function_set_name( tf, "luna_destrat_rows" );
    duckdb_table_function_set_extra_info( tf, &po, nullptr );
    duckdb_table_function_set_bind( tf, []( duckdb_bind_info info ) {
      const auto * po = static_cast<const parquet_out_t *>( duckdb_bind_get_extra_info( info ) );
      for ( size_t i = 0; i < po->names->size(); ++i )
        {
          const int k = ( *po->kinds )[i];
          duckdb_logical_type lt = duckdb_create_logical_type( k == col_bigint ? DUCKDB_TYPE_BIGINT
            : k == col_double ? DUCKDB_TYPE_DOUBLE : k == col_boolean ? DUCKDB_TYPE_BOOLEAN : DUCKDB_TYPE_VARCHAR );
          duckdb_bind_add_result_column( info, ( *po->names )[i].c_str(), lt );
          duckdb_destroy_logical_type( &lt );
        }
    } );
    duckdb_table_function_set_init( tf, []( duckdb_init_info info ) { duckdb_init_set_max_threads( info, 1 ); } );
    duckdb_table_function_set_function( tf, []( duckdb_function_info info, duckdb_data_chunk chunk ) {
      auto * po = static_cast<parquet_out_t *>( duckdb_function_get_extra_info( info ) );
      const columns_t & src = *po->src;
      const size_t m = std::min<size_t>( duckdb_vector_size(), src.rows - po->at ), at = po->at;
      for ( size_t c = 0; c < src.cols.size(); ++c )
        {
          const column_t & col = src.cols[c];
          duckdb_vector vec = duckdb_data_chunk_get_vector( chunk, c );
          void * data = duckdb_vector_get_data( vec );
          switch ( ( *po->kinds )[c] ) {
          case col_bigint: std::memcpy( data, col.i.data() + at, m * sizeof( int64_t ) ); break;
          case col_double: std::memcpy( data, col.d.data() + at, m * sizeof( double ) ); break;
          case col_boolean: for ( size_t r = 0; r < m; ++r ) static_cast<bool *>( data )[r] = col.b[ at + r ] != 0; break;
          default:
            for ( size_t r = 0; r < m; ++r )
              if ( col.valid[ at + r ] )
                duckdb_vector_assign_string_element_len( vec, r, col.s[ at + r ].data(), col.s[ at + r ].size() );
          }
          for ( size_t r = 0; r < m; ++r )
            if ( ! col.valid[ at + r ] )
              {
                duckdb_vector_ensure_validity_writable( vec );
                duckdb_validity_set_row_invalid( duckdb_vector_get_validity( vec ), r );
              }
        }
      duckdb_data_chunk_set_size( chunk, m );
      po->at += m;
    } );
    const bool registered = duckdb_register_table_function( po.out.handle, tf ) == DuckDBSuccess;
    duckdb_destroy_table_function( &tf );
    if ( ! registered ) throw std::runtime_error( "registering the Parquet row source" );
  };
  auto write_parquet = [&]( parquet_out_t & po, const columns_t & src, const std::string & path ) {
    po.src = &src; po.at = 0;
    po.out.exec( "COPY (SELECT * FROM luna_destrat_rows()) TO " + quote_sql( path, '\'' ) + " (FORMAT PARQUET)" );
  };

  if ( to_parquet && ! stream_parquet )
    {
      // Column names clash: the general writer reports it, as before.
      work_t w = new_work();
      make_selections( db.handle );
      for ( const auto & grp : groups )
        {
          load_group( w, db.handle, grp );
          each_row( w, [&]( const row_t & r ) {
            std::vector<cell_t> fields{ text_cell( *w.id ) };
            std::string l;
            for ( size_t i = 0; i < row_factors.size(); ++i ) { l.clear(); level( r, i, l ); fields.push_back( level_cell( row_factors[i], l ) ); }
            for ( size_t g = 0; g < ngrid; ++g )
              {
                const uint32_t src = r.cells ? r.cells[g] : none;
                fields.push_back( src == none ? cell_t() : values_of( w, g ).cell( src ) );
              }
            parquet.append( fields );
          } );
        }
      t_read = w.t_read; t_sort = w.t_sort;
    }
  else
    {
      // Parquet with several batches: each is written to its own file in a
      // private temporary directory, and DuckDB then copies the parts, in
      // order, into the output file (read_parquet keeps file and row order).
      const bool parts = to_parquet && groups.size() > 1;
      std::filesystem::path part_dir;
      if ( parts )
        {
          std::random_device rd;
          for ( int attempt = 0; ; ++attempt )
            {
              part_dir = std::filesystem::temp_directory_path() / ( "destrat-" + std::to_string( rd() ) + std::to_string( rd() ) );
              std::error_code ec;
              if ( std::filesystem::create_directory( part_dir, ec ) ) break;
              if ( attempt == 20 ) throw std::runtime_error( "cannot create a temporary directory for Parquet output" );
            }
        }
      struct cleanup_t {
        std::filesystem::path dir;
        ~cleanup_t() { if ( ! dir.empty() ) { std::error_code ec; std::filesystem::remove_all( dir, ec ); } }
      } cleanup{ part_dir };
      auto part_path = [&]( size_t k ) { return ( part_dir / ( "part-" + std::to_string( k ) + ".parquet" ) ).string(); };

      std::vector<product_t> products( groups.size() );
      std::mutex mu;
      std::condition_variable cv;
      size_t next_job = 0, written = 0;
      bool stop = false;
      const size_t nworkers = std::max<size_t>( 1, std::min<size_t>( nthreads, groups.size() ) );
      const size_t window = nworkers + 1;   // batches in memory at once, at most
      std::mutex time_mu;

      auto worker = [&]() {
        duckdb_connection con = nullptr;
        work_t w = new_work();
        std::unique_ptr<parquet_out_t> po;
        columns_t cols;
        std::exception_ptr setup_error;
        try
          {
            if ( duckdb_connect( db.db, &con ) != DuckDBSuccess ) throw std::runtime_error( "connecting to DuckDB" );
            make_selections( con );
            if ( to_parquet ) { po.reset( new parquet_out_t ); open_parquet_out( *po ); }
          }
        catch ( ... ) { setup_error = std::current_exception(); }
        while ( true )
          {
            size_t k;
            {
              std::unique_lock<std::mutex> lock( mu );
              cv.wait( lock, [&] { return stop || next_job >= groups.size() || next_job < written + window; } );
              if ( stop || next_job >= groups.size() ) break;
              k = next_job++;
            }
            product_t p;
            if ( setup_error ) p.error = setup_error;
            else
              try
                {
                  load_group( w, con, groups[k] );
                  if ( aggregate ) summarize_batch( w, p );
                  else if ( ! to_parquet ) format_batch( w, p.text );
                  else
                    {
                      layout_batch( w, cols );
                      try { write_parquet( *po, cols, parts ? part_path( k ) : parquet.path ); }
                      catch ( const std::exception & e ) { throw std::runtime_error( po->error.empty() ? e.what() : po->error ); }
                    }
                }
              catch ( ... ) { p.error = std::current_exception(); }
            {
              std::lock_guard<std::mutex> lock( mu );
              p.done = true;
              if ( p.error ) stop = true;
              products[k] = std::move( p );
            }
            cv.notify_all();
          }
        po.reset();
        if ( con ) duckdb_disconnect( &con );
        std::lock_guard<std::mutex> lock( time_mu );
        t_read += w.t_read; t_sort += w.t_sort;
      };

      std::vector<std::thread> pool;
      struct join_t {
        std::vector<std::thread> & pool; std::mutex & mu; std::condition_variable & cv; bool & stop;
        ~join_t() { { std::lock_guard<std::mutex> lock( mu ); stop = true; } cv.notify_all(); for ( auto & t : pool ) if ( t.joinable() ) t.join(); }
      } joiner{ pool, mu, cv, stop };
      for ( size_t t = 0; t < nworkers; ++t ) pool.emplace_back( worker );

      // summaries, merged in batch order
      const size_t nkeys = grows.size() * ngrid;
      const bool dense = nkeys <= ( size_t( 1 ) << 26 );
      std::vector<std::vector<double>> dense_values;
      std::unordered_map<uint64_t,std::vector<double>> sparse_values;
      if ( aggregate && ! options.tabulate && dense ) dense_values.resize( nkeys );
      std::vector<uint64_t> row_counts( aggregate ? grows.size() : 0 );
      std::map<std::tuple<size_t,std::string,std::string>,size_t> value_counts;

      // write (or merge) finished batches in order
      for ( size_t k = 0; k < groups.size(); ++k )
        {
          product_t p;
          {
            std::unique_lock<std::mutex> lock( mu );
            cv.wait( lock, [&] { return products[k].done; } );
            p = std::move( products[k] );
            products[k] = product_t();
          }
          if ( p.error )
            {
              { std::lock_guard<std::mutex> lock( mu ); stop = true; }
              cv.notify_all();
              for ( auto & t : pool ) if ( t.joinable() ) t.join();
              try { std::rethrow_exception( p.error ); }
              catch ( const halt_error & e ) { Helper::halt( e.what() ); }
            }
          const std::string & text = p.text;
          if ( ! text.empty() ) output().write( text.data(), std::streamsize( text.size() ) );
          for ( const auto & x : p.values ) ( dense ? dense_values[ x.first ] : sparse_values[ x.first ] ).push_back( x.second );
          for ( const auto & x : p.row_counts ) row_counts[ x.first ] += x.second;
          for ( const auto & x : p.value_counts )
            {
              uint32_t gr, g;
              std::memcpy( &gr, x.first.data(), sizeof gr );
              std::memcpy( &g, x.first.data() + sizeof gr, sizeof g );
              value_counts[ std::make_tuple( size_t( gr ), header[ 1 + row_factors.size() + g ], x.first.substr( sizeof gr + sizeof g ) ) ] += x.second;
            }
          {
            std::lock_guard<std::mutex> lock( mu );
            written = k + 1;
          }
          cv.notify_all();
        }
      { std::lock_guard<std::mutex> lock( mu ); stop = true; }
      cv.notify_all();
      for ( auto & t : pool ) t.join();
      pool.clear();

      if ( parts )
        {
          std::string list;
          for ( size_t k = 0; k < groups.size(); ++k ) list += ( k ? ", " : "" ) + quote_sql( part_path( k ), '\'' );
          connection merge;
          merge.open( nullptr );
          merge.exec( "SET threads = " + std::to_string( nthreads ) );
          merge.exec( "COPY (SELECT * FROM read_parquet([" + list + "])) TO " + quote_sql( parquet.path, '\'' ) + " (FORMAT PARQUET)" );
        }
      if ( to_parquet ) parquet.path.clear();   // written: main() must not finish the general writer

      // Summaries, printed as display_aggregate prints them.
      if ( aggregate )
        {
          const size_t nrf = row_factors.size();
          std::string out;
          auto levels = [&]( uint32_t gr, bool leading ) {
            const row_t r = global_row( gr );
            for ( size_t i = 0; i < nrf; ++i ) { if ( leading || i ) out += '\t'; level( r, i, out ); }
          };
          if ( options.tabulate )
            {
              constexpr size_t tabulate_limit = 100;
              if ( ! requested_variables )
                {
                  size_t n = 0;
                  for ( const uint64_t c : row_counts ) n += c != 0;
                  if ( n > tabulate_limit && ! options.tabulate_all )
                    Helper::halt( "tabulation would produce " + std::to_string( n )
                                  + " groups; this may be a continuous factor; re-run with --tabulate-all to confirm" );
                  std::cerr << "tabulation: " << n << " group(s)\n";
                  for ( const auto & f : row_factors ) out += f + '\t';
                  out += "_N\n";
                  for ( uint32_t gr = 0; gr < row_counts.size(); ++gr )
                    {
                      if ( ! row_counts[gr] ) continue;
                      levels( gr, false );
                      if ( nrf ) out += '\t';
                      out += std::to_string( row_counts[gr] ) + '\n';
                    }
                }
              else
                {
                  if ( value_counts.size() > tabulate_limit && ! options.tabulate_all )
                    Helper::halt( "tabulation would produce " + std::to_string( value_counts.size() )
                                  + " groups; this may be a continuous value; re-run with --tabulate-all to confirm" );
                  std::cerr << "tabulation: " << value_counts.size() << " group(s)\n";
                  for ( const auto & f : row_factors ) out += f + '\t';
                  out += "_METRIC\t_VALUE\t_N\n";
                  for ( const auto & c : value_counts )
                    {
                      levels( uint32_t( std::get<0>( c.first ) ), false );
                      if ( nrf ) out += '\t';
                      out += std::get<1>( c.first ) + '\t' + std::get<2>( c.first ) + '\t' + std::to_string( c.second ) + '\n';
                    }
                }
            }
          else
            {
              const std::vector<std::string> metrics = aggregate_metrics();
              const std::vector<double> none_values;
              auto values_at = [&]( uint32_t gr, size_t g ) -> const std::vector<double> & {
                const uint64_t key = uint64_t( gr ) * ngrid + g;
                if ( dense ) return dense_values[ key ];
                const auto at = sparse_values.find( key );
                return at == sparse_values.end() ? none_values : at->second;
              };
              const size_t first_measure = 1 + nrf;
              if ( options.metrics_rows )
                {
                  out += "_METRIC";
                  for ( const auto & f : row_factors ) out += '\t' + f;
                  for ( size_t g = 0; g < ngrid; ++g ) out += '\t' + header[ first_measure + g ];
                  out += '\n';
                  for ( uint32_t gr = 0; gr < grows.size(); ++gr )
                    for ( const auto & metric : metrics )
                      {
                        out += metric;
                        levels( gr, true );
                        for ( size_t g = 0; g < ngrid; ++g ) out += '\t' + aggregate_value( values_at( gr, g ), metric );
                        out += '\n';
                      }
                }
              else
                {
                  bool first = true;
                  for ( const auto & f : row_factors ) { if ( ! first ) out += '\t'; out += f; first = false; }
                  for ( size_t g = 0; g < ngrid; ++g )
                    for ( const auto & metric : metrics )
                      { if ( ! first ) out += '\t'; out += header[ first_measure + g ] + '_' + metric; first = false; }
                  out += '\n';
                  for ( uint32_t gr = 0; gr < grows.size(); ++gr )
                    {
                      levels( gr, false );
                      bool first_value = nrf == 0;
                      for ( size_t g = 0; g < ngrid; ++g )
                        for ( const auto & metric : metrics )
                          {
                            if ( ! first_value ) out += '\t';
                            out += aggregate_value( values_at( gr, g ), metric );
                            first_value = false;
                          }
                      out += '\n';
                    }
                }
            }
          output().write( out.data(), std::streamsize( out.size() ) );
        }
    }
  if ( verbose )
    std::cerr << "destrat: read " << t_read << "s, order " << t_sort << "s, total "
              << std::chrono::duration<double>( std::chrono::steady_clock::now() - started_at ).count() << "s\n";
  return true;
}
