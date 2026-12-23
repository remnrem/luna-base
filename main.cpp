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

#include "luna.h"
#include "main.h"
#include "cli_workers.h"
#include "helper/worker_context.h"
#include "param.h"
#include "tests/tests.h"
#include "stats/dpp-fit.h"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <chrono>
#include <ctime>
#include <memory>
#include <cmath>
#include "fftw/transform.h"

#ifdef HAS_ORT
#include <onnxruntime/core/session/onnxruntime_c_api.h>
#endif

//
// global resources
//

extern globals global;

#include "duckdb/format.h"
#include "duckdb/malloc_arena.h"
#ifdef HAS_DUCKDB
#include <duckdb.h>
#include "duckdb/writer.h"
static bool duckdb_output = false;
static bool duckdb_append = false;
#endif
static bool sqlite_output = false;
extern writer_t writer;

// Built with DuckDB, -o writes typed DuckDB (as does -d, an explicit alias)
// unless --sqlite is given; without DuckDB, -o writes SQLite. -a appends in
// the existing file's own format, read from its header irrespective of
// extension, so older SQLite files can still be extended; a new -a file gets
// the default format. -o/-d --append appends to a DuckDB file only.
static void attach_output(const std::string &path)
{
  const std::string file = Helper::expand(path);
  const luna_duck::file_format format = luna_duck::detect_format(file);
#ifdef HAS_DUCKDB
  const bool fresh = format == luna_duck::file_format::absent || format == luna_duck::file_format::empty;
  // decided per file: with a ^ wildcard, each -a file keeps its own format
  const bool duck = duckdb_output || (cmd_t::append_stout_file &&
      (format == luna_duck::file_format::duckdb || (fresh && !sqlite_output)));
  if (duck) {
    // Close DuckDB in main's error handler, before process shutdown tears
    // down DuckDB's runtime. Helper::halt() otherwise calls std::exit().
    globals::bail_function = [](const std::string &msg) {
      throw std::runtime_error(msg);
    };
    if (cmd_t::append_stout_file) {
      if (format == luna_duck::file_format::sqlite)
        Helper::halt(file + " is an SQLite database: --append requires a DuckDB file (use -a to append to SQLite)");
      if (format == luna_duck::file_format::other)
        Helper::halt(file + " is not a DuckDB database");
      if (format == luna_duck::file_format::empty) Helper::deleteFile(file);
    }
    writer.attach(path, false, make_duckdb_output(format == luna_duck::file_format::duckdb));
    return;
  }
#else
  if (cmd_t::append_stout_file && format == luna_duck::file_format::duckdb)
    Helper::halt(file + " is a DuckDB database: appending requires Luna built with DUCKDB=1");
#endif
  writer.attach(path);
}

static bool is_output_option(const std::string &arg)
{
#ifdef HAS_DUCKDB
  if (Helper::iequals(arg, "-d")) return true;
#endif
  return Helper::iequals(arg, "-o") || Helper::iequals(arg, "-a") || Helper::iequals(arg, "-t");
}

extern logger_t logger;

extern freezer_t freezer;

namespace pops_calibration {
  void run( param_t & param );
}

namespace {

std::string lc( const std::string & s );
bool contains_ci( const std::string & s , const std::string & q );
void show_options();
int gcd_int( int a , int b );
int parse_ascii_fs_arg( const std::string & raw );

struct start_override_t
{
  bool has_date = false;
  bool has_time = false;
  std::string date;
  std::string time;
};

typedef std::map<std::string,start_override_t> start_override_map_t;

std::string normalize_start_file_id( const std::string & raw )
{
  std::string id = Helper::trim( raw );
  while ( id.size() >= 6
	  && Helper::iequals( id.substr( id.size() - 6 ) , ".annot" ) )
    id.erase( id.size() - 6 );
  return id;
}

bool is_missing_start_value( const std::string & raw )
{
  const std::string x = Helper::trim( Helper::unquote( raw ) );
  return x == "" || x == "." || Helper::iequals( x , "NA" )
    || Helper::iequals( x , "N/A" );
}

std::string parse_start_file_date( const std::string & raw ,
				   const std::string & id ,
				   const int line_n )
{
  const std::string x = Helper::trim( Helper::unquote( raw ) );
  if ( ! date_t::is_valid( x , DMY ) )
    Helper::halt( "invalid START_DATE in start-file for ID " + id
		  + " (line " + Helper::int2str( line_n ) + "): " + x );
  date_t d( x , DMY );
  return d.as_string( '.' , 2 );
}

std::string parse_start_file_time( const std::string & raw ,
				   const std::string & id ,
				   const int line_n )
{
  const std::string x = Helper::trim( Helper::unquote( raw ) );
  clocktime_t t( x );
  if ( ! t.valid || t.s >= 60.0 || fabs( t.s - round( t.s ) ) > 1e-9 )
    Helper::halt( "invalid START_TIME in start-file for ID " + id
		  + " (line " + Helper::int2str( line_n )
		  + "): expected hh:mm:ss or hh.mm.ss with whole seconds: " + x );
  return t.as_string( '.' , false );
}

start_override_map_t read_start_file( const std::string & raw_filename )
{
  const std::string filename = Helper::expand( raw_filename );
  std::ifstream IN = LunaIO::open_ifstream( filename , std::ios::in );
  if ( ! IN.good() ) Helper::halt( "could not open start-file: " + filename );

  std::string line;
  Helper::safe_getline( IN , line );
  if ( line == "" ) Helper::halt( "empty start-file: " + filename );
  std::vector<std::string> header = Helper::parse( line , "\t" , true );
  if ( header.size() < 2 )
    Helper::halt( "start-file requires a tab-delimited header with ID and START_DATE/START_TIME: " + filename );

  int date_col = -1 , time_col = -1;
  for ( int c=0; c<header.size(); c++ )
    {
      const std::string h = Helper::toupper( Helper::trim( Helper::unquote( header[c] ) ) );
      if ( c == 0 && h != "ID" )
	Helper::halt( "first start-file column must be ID: " + filename );
      if ( h == "START_DATE" ) date_col = c;
      if ( h == "START_TIME" ) time_col = c;
    }
  if ( date_col < 0 && time_col < 0 )
    Helper::halt( "start-file must contain START_DATE and/or START_TIME: " + filename );

  start_override_map_t ret;
  int line_n = 1;
  while ( ! IN.eof() )
    {
      Helper::safe_getline( IN , line );
      ++line_n;
      if ( line == "" || line[0] == '#' ) continue;
      std::vector<std::string> tok = Helper::parse( line , "\t" , true );
      if ( tok.size() != header.size() )
        Helper::halt( "start-file line " + Helper::int2str( line_n )
                      + " has " + Helper::int2str( (int)tok.size() )
                      + " columns; expected " + Helper::int2str( (int)header.size() ) );

      const std::string raw_id = Helper::trim( Helper::unquote( tok[0] ) );
      const std::string id = normalize_start_file_id( raw_id );
      if ( id == "" ) Helper::halt( "blank ID in start-file line " + Helper::int2str( line_n ) );

      start_override_t ov;
      if ( date_col >= 0 && ! is_missing_start_value( tok[date_col] ) )
	{
	  ov.has_date = true;
	  ov.date = parse_start_file_date( tok[date_col] , id , line_n );
	}
      if ( time_col >= 0 && ! is_missing_start_value( tok[time_col] ) )
	{
	  ov.has_time = true;
	  ov.time = parse_start_file_time( tok[time_col] , id , line_n );
	}
      if ( ! ov.has_date && ! ov.has_time )
	Helper::halt( "start-file line " + Helper::int2str( line_n )
		      + " has neither a START_DATE nor START_TIME value" );
      if ( ret.find( id ) != ret.end() )
	Helper::halt( "duplicate ID in start-file: " + id );
      ret[ id ] = ov;
    }
  IN.close();
  logger << "  loaded " << ret.size() << " start-time overrides from " << filename << "\n";
  return ret;
}

const start_override_t * find_start_override( const start_override_map_t & overrides ,
					       const std::string & raw_id )
{
  std::string id = normalize_start_file_id( raw_id );
  start_override_map_t::const_iterator i = overrides.find( id );
  if ( i != overrides.end() ) return &i->second;

  const size_t p = id.find_last_of( "/\\" );
  if ( p != std::string::npos )
    {
      i = overrides.find( id.substr( p + 1 ) );
      if ( i != overrides.end() ) return &i->second;
    }
  return NULL;
}

namespace fs = std::filesystem;

struct worker_slice_t
{
  int first = 0;
  int last = 0;
  int seed = 0;
};

worker_slice_t worker_slice;

int positive_integer(const std::string &value, const char *label)
{
  int number = 0;
  const char *end = value.data() + value.size();
  const auto parsed = std::from_chars(value.data(), end, number);
  if (parsed.ec != std::errc() || parsed.ptr != end || number < 1)
    throw std::runtime_error(std::string(label) + " must be a positive integer");
  return number;
}

bool terminal_stdin()
{
#ifdef _WIN32
  DWORD mode;
  return GetConsoleMode(GetStdHandle(STD_INPUT_HANDLE), &mode) != 0;
#elif defined(__EMSCRIPTEN__)
  return false;
#else
  return isatty(STDIN_FILENO) == 1;
#endif
}

bool single_recording(const std::string &path)
{
  return path == "." || globals::param.has("-fs")
    || Helper::file_extension(path, "edf") || Helper::file_extension(path, "rec")
    || Helper::file_extension(path, "edfz") || Helper::file_extension(path, "edf.gz")
    || Helper::file_extension(path, "sedf")
    || (edf_t::has_lsf() && Helper::file_extension(path, "lsf"));
}

bool row_in_range(int row)
{
  return (globals::sample_list_min == -1 && globals::sample_list_max == -1)
    || (row >= globals::sample_list_min && row <= globals::sample_list_max);
}

std::set<std::string> matched_ids;   // requested IDs (id= etc) seen in the sample list

bool row_id_selected(const std::string &id)
{
  if (globals::sample_list_ids.count(id)) matched_ids.insert(id);
  return (globals::sample_list_ids.empty() || globals::sample_list_ids.count(id))
    && !globals::sample_list_ids_skips.count(id);
}

// An option given without its value (e.g. loc-path, not loc-path=T) is taken as
// an ID to select. If nothing in the list has that ID, point this out.
void check_unmatched_ids()
{
  for (const auto &id : globals::sample_list_ids) {
    if (matched_ids.count(id)) continue;
    std::string option = id;
    for (char &c : option) c = char(std::tolower((unsigned char)c));
    const auto type = globals::optdefs().get_type(option);
    if (type == OPT_UNDEFINED_T && !cmd_t::is_special(option)) continue;
    logger << "  *** no match for ID '" << id << "': did you mean "
           << option << (type == OPT_BOOL_T ? "=T" : "=<value>") << " ?\n";
  }
}

bool row_id_included(const std::string &id)
{
  return !globals::id_excludes.count(id)
    && (globals::id_includes.empty() || globals::id_includes.count(id));
}

std::vector<std::string> sample_row(const std::string &line)
{
  auto fields = Helper::parse(line, "\t");
  if (fields.size() < 2)
    Helper::halt("requires (ID) | EDF file | (optional ANNOT files)");
  return fields;
}

bool standalone_annotation(const std::string &path)
{
  for (const char *ext : {"annot", "eannot", "ameta", "stages", "xml", "annot.txt", "eannot.txt"})
    if (Helper::file_extension(path, ext)) return true;

  // Both sample lists and annotations can be tab-delimited .txt or .tsv.
  if (!Helper::file_extension(path, "txt") && !Helper::file_extension(path, "tsv")) return false;
  auto input = LunaIO::open_ifstream(path);
  std::string line;
  while (std::getline(input, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    const auto fields = Helper::parse(line, "\t");
    if (fields.size() < 2) return true;
    const auto file = Helper::unquote(fields[1]);
    if (file != ".") return !single_recording(file);
    if (fields.size() != 4 && fields.size() < 6) return false;
    const auto &onset = fields[fields.size() == 4 ? 2 : 3];
    double seconds;
    return Helper::str2dbl(onset, &seconds) || onset.find(':') != std::string::npos;
  }
  return false;
}

void describe_sample_list(const std::string &path)
{
  auto input = LunaIO::open_ifstream(path);
  if (!input) throw std::runtime_error("could not open sample list " + path);
  size_t rows = 0, with_edf = 0, with_annots = 0, both = 0;
  std::string line;
  while (std::getline(input, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty()) continue;
    const auto fields = sample_row(line);
    const bool edf = Helper::unquote(fields[1]) != ".";
    bool annots = false;
    for (size_t i = 2; i < fields.size() && !annots; ++i)
      for (const auto &name : Helper::parse(fields[i], globals::file_list_delimiter))
        if (!name.empty() && Helper::unquote(name) != ".") annots = true;
    ++rows;
    with_edf += edf;
    with_annots += annots;
    both += edf && annots;
  }
  if (input.bad()) throw std::runtime_error("could not read sample list " + path);
  std::cout << "Sample list: " << path << "\nRows: " << rows
            << "\nWith EDF: " << with_edf << "\nWith annotation files: " << with_annots
            << "\nWith both: " << both << "\n";
}

std::vector<int> selected_sample_rows()
{
  if (!fs::is_regular_file(fs::u8path(cmd_t::input)))
    throw std::runtime_error("workers requires a sample-list file: " + cmd_t::input);
  std::ifstream input = LunaIO::open_ifstream(cmd_t::input);
  if (!input) throw std::runtime_error("could not open sample list " + cmd_t::input);
  std::vector<int> rows;
  std::string line;
  int row = 0;
  while (!input.eof() && !luna_cli::interrupted()) {
    Helper::safe_getline(input, line);
    if (input.bad() || (input.fail() && !input.eof()))
      throw std::runtime_error("could not read sample list " + cmd_t::input);
    if (line.empty()) continue;
    if (!row_in_range(++row)) continue;
    const auto id = cmd_t::remap_id(sample_row(line)[0]);
    if (!row_id_selected(id) || !row_id_included(id)) continue;
    if (cmd_t::plaintext_mode) {
      for (const auto &component : fs::u8path(id))
        if (component == "..")
          throw std::runtime_error("worker text output requires IDs without parent path components: " + id);
    }
    rows.push_back(row);
  }
  if (!luna_cli::interrupted()) check_unmatched_ids();
  return rows;
}

struct worker_paths_t
{
  const bool text = cmd_t::plaintext_mode;
  const fs::path destination = fs::absolute(fs::u8path(Helper::expand(
      text ? cmd_t::plaintext_root : cmd_t::stout_file))).lexically_normal();
  const fs::path folder = text ? destination : destination.parent_path();
  const std::string prefix = text ? "worker" : destination.stem().u8string();
  const std::string extension = text ? ""
    : (destination.has_extension() ? destination.extension().u8string() : ".db");
  std::string name(size_t index) const
  {
    const auto number = std::to_string(index);
    return prefix + "-" + (number.size() < 4 ? std::string(4 - number.size(), '0') : "")
      + number;
  }
  fs::path output(size_t index) const { return folder / fs::u8path(name(index) + extension); }
  fs::path log(size_t index) const
  {
    return folder / fs::u8path(name(index) + (Helper::iequals(extension, ".log") ? ".worker.log" : ".log"));
  }
  fs::path fail_list(size_t index) const
  {
    return folder / fs::u8path(name(index) + ".fail-list.txt");
  }
};

bool output_exists(const fs::path &path)
{
  return fs::exists(fs::symlink_status(path));
}

void check_worker_journals(const fs::path &path)
{
  for (const char *suffix : {".wal", "-wal", "-shm", "-journal"}) {
    auto file = path;
    file += suffix;
    if (output_exists(file))
      throw std::runtime_error("worker database journal already exists: " + file.u8string());
  }
}

int parallel_cli(int argc, char **argv, int requested)
{
  luna_cli::interrupt_handler signals;
  if ((!cmd_t::plaintext_mode && cmd_t::stout_file.empty()) || cmd_t::append_stout_file
      || cmd_t::stout_file == ":memory:"
      || cmd_t::stout_file.find(globals::indiv_wildcard) != std::string::npos)
    throw std::runtime_error("workers requires -o, -d or -t with a fixed output path");

  const auto rows = selected_sample_rows();
  if (luna_cli::interrupted()) return 130;
  if (rows.empty()) {
    std::cerr << "luna: no selected sample-list records\n";
    return 0;
  }

  const bool has_script = !cmd_t::cmdline_cmds.empty();
  std::string script;
  if (!has_script) {
    char c;
    while (!luna_cli::interrupted() && std::cin.get(c)) script += c;
    if (luna_cli::interrupted()) return 130;
    if (std::cin.bad()) throw std::runtime_error("could not read command input");
  }
  const cmd_t commands = has_script ? cmd_t(true) : cmd_t(script, true);
  if (commands.empty() || !commands.valid() || !commands.process_edfs())
    throw std::runtime_error("workers requires sample-list commands");

  const worker_paths_t paths;
  if (paths.text) fs::create_directories(paths.folder);

  const size_t count = std::min<size_t>(requested, rows.size());
  std::vector<luna_cli::worker_job> jobs;
  const auto seed = std::to_string(1 + std::time(nullptr) % (CRandom::IM - 1));
  size_t start = 0;
  for (size_t index = 1; index <= count; ++index) {
    const size_t size = rows.size() / count + (index <= rows.size() % count);
    const auto output = paths.output(index);
    const auto log = paths.log(index);
    if (!paths.text) check_worker_journals(output);
    if (globals::write_naughty_list && output_exists(paths.fail_list(index)))
      throw std::runtime_error("worker fail-list already exists: " + paths.fail_list(index).u8string());
    std::vector<std::string> arguments{
      argv[0], "--luna-worker", "0", std::to_string(rows[start]),
      std::to_string(rows[start + size - 1]), std::to_string(index), seed
    };
    arguments.insert(arguments.end(), argv + 1, argv + argc);
    jobs.push_back({std::move(arguments), log, output, size});
    start += size;
  }

  std::cerr << "luna: processing " << rows.size() << " selected records with "
            << count << " worker" << (count == 1 ? "" : "s") << '\n';
  if (globals::write_log)
    std::cerr << "luna: using separate worker logs instead of " << globals::log_file << '\n';

  return luna_cli::run_workers(jobs, has_script ? nullptr : &script, globals::worker_progress);
}

}


int main(int argc , char ** argv ) try
{

#ifdef __EMSCRIPTEN__
  if (argc > 1 && std::string(argv[1]) == "--luna-worker")
    throw std::runtime_error("Luna subprocess workers are unavailable in this browser build");
#endif
  std::unique_ptr<luna_cli::interrupt_handler> worker_signals;
  if (argc > 1 && std::string(argv[1]) == "--luna-worker") {
    if (argc < 8) throw std::runtime_error("invalid internal worker arguments");
    luna_cli::set_worker_progress(argv[luna_cli::worker_progress_arg]);
    worker_slice.first = positive_integer(argv[3], "worker first row");
    worker_slice.last = positive_integer(argv[4], "worker last row");
    luna_cli_worker_index = positive_integer(argv[5], "worker index");
    worker_slice.seed = positive_integer(argv[6], "worker seed");
    argv[6] = argv[0];
    argv += 6;
    argc -= 6;
    worker_signals = std::make_unique<luna_cli::interrupt_handler>();
  }

  // keep glibc malloc arenas within a ulimit -v cap (see duckdb/malloc_arena.h)
  luna_limit_malloc_arenas();

#if defined(WINDOWS) || defined(_WIN32)
  // Allow Chinese (and other non-ASCII) characters to display correctly
  // in the Windows console by switching both input and output to UTF-8.
  SetConsoleOutputCP(CP_UTF8);
  SetConsoleCP(CP_UTF8);
#endif

  //
  // initial check for display of all commands
  // and save, if writing to log=luna.log
  //

  std::string cmd_dump = log_commands( argc , argv );
    
  //
  // initiate global defintions
  //
  
  std::set_new_handler(NoMem);

  global.init_defs();
  if (worker_signals) {
    CRandom::srand(luna_worker_seed(worker_slice.seed));
    globals::bail_function = [](const std::string &message) { throw std::runtime_error(message); };
  }

  //
  // display version info?
  //
  
  bool show_version = argc >= 2 
    && ( strcmp( argv[1] ,"-v" ) == 0
	 || strcmp( argv[1] ,"--version" ) == 0 );
  
  if ( show_version )  
    {
      global.api();
      std::cerr << luna_base_version() ;
      std::cerr << "Libraries:\n";
      std::cerr << "  Eigen:         v"
		<< EIGEN_WORLD_VERSION << "."
		<< EIGEN_MAJOR_VERSION << "."
		<< EIGEN_MINOR_VERSION << "\n";
      std::cerr << "  SQLite:        v"
		<< sqlite3_libversion() << "\n";
#ifdef HAS_DUCKDB
      std::cerr << "  DuckDB:        " << duckdb_library_version() << "\n";
#endif
      std::cerr << "  FFT:           " << luna_fft::version() << "\n";
#ifdef HAS_LGBM
      std::cerr << "  LightGBM:      enabled";
#ifdef LUNA_LGBM_VERSION
      std::cerr << " (v" << LUNA_LGBM_VERSION << ")\n";
#else
      std::cerr << " (version unavailable)\n";
#endif
#else
      std::cerr << "  LightGBM:      disabled\n";
#endif
#ifdef HAS_ORT
      std::cerr << "  ONNX Runtime:  enabled (v"
                << OrtGetApiBase()->GetVersionString() << ")\n";
#else
      std::cerr << "  ONNX Runtime:  disabled\n";
#endif
      if ( edf_t::has_lsf() )
        std::cerr << "  LSF:           enabled\n";
      std::exit( globals::retcode );
    }
  
  
  //
  // primary usage
  //
  
  std::string usage_msg = luna_base_version() +
    "\n"
    "primary usage: luna [sample-list|EDF" + std::string( edf_t::has_lsf() ? "|LSF" : "" ) + "] [n1] [n2] [id=ID] [@param-file] \n"
    "                    [sig=s1,s2] [workers=N] [var1=val1] [-o out.db"
#ifdef HAS_DUCKDB
    " [--sqlite]"
#endif
    "] [-s COMMANDS] [< command-file]\n"
    "\n"
    "  Without a script, terminal input defaults to DESC for recordings or annotations,\n"
    "  or a row summary for a sample list.\n\n"
    "                 url: http://zzz-luna.org/luna/\n\n"
    "                help: luna -h [domain|COMMAND]\n"
    "         search help: luna -hs term\n"
    " verbose domain help: luna -hv domain\n";
  
  //
  // degenerate command line?
  //
  
  if ( argc == 1 && terminal_stdin() )
    {      
      logger << usage_msg << "\n";
      logger.off();
      std::exit(1);
    }
  
  if ( std::cin.eof() || ! std::cin.good() ) 
    Helper::halt( "no input, quitting" );
  

  //
  // debug/dummy options (internal testing)
  //
  
  if ( argc >= 2 && strcmp( argv[1] ,"-d" ) == 0 )
    {
      std::string p = argc >= 3 ? argv[2] : "";
      std::string p2 = argc >= 4 ? argv[3] : "";
      global.api();
      proc_dummy( p , p2 );
      std::exit( globals::retcode );
    }

  //
  // integrated test suite: luna __LUNA_TESTS__ [group] [verbose]
  //

  if ( argc >= 2 && strcmp( argv[1] , "__LUNA_TESTS__" ) == 0 )
    {
      std::string grp  = argc >= 3 ? argv[2] : "all";
      bool verbose     = argc >= 4 && std::string(argv[3]) == "verbose";
      global.api();
      proc_tests( grp , verbose );
      std::exit( globals::retcode );
    }
  
  
  //
  // help mode
  //

  if ( argc >= 2
       && ( strcmp( argv[1] , "-h" ) == 0
	    || strcmp( argv[1] , "-H" ) == 0
	    || strcmp( argv[1] , "-hv" ) == 0
	    || strcmp( argv[1] , "-hs" ) == 0 ) ) 
    {
      
      global.api();

      const bool primary = false;
      
      if ( strcmp( argv[1] , "-hs" ) == 0 )
	{
	  if ( argc < 3 )
	    Helper::halt( "expecting a search term after -hs" );

	  const std::string q = argv[2];
	  const std::vector<std::string> doms = globals::cmddefs().fetch_doms();
	  std::set<std::string> listed_cmds;
	  bool any = false;

	  std::cout << "\nHelp search: " << q << "\n";
	  std::cout << std::string( 13 + q.size() , '-' ) << "\n\n";

	  for (int i=0;i<doms.size();i++)
	    {
	      const std::string & dom = doms[i];
	      const std::string label = globals::cmddefs().fetch_label_dom( dom );
	      const std::string desc = globals::cmddefs().fetch_desc_dom( dom );
	      if ( contains_ci( dom , q ) || contains_ci( label , q ) || contains_ci( desc , q ) )
		{
		  any = true;
		  std::string str = dom + " : " + desc;
		  std::cout << str << "\n"
			    << std::string( str.size() , '-' ) << "\n\n"
			    << globals::cmddefs().help_commands( dom , false )
			    << "\n";
		  const std::vector<std::string> cmds = globals::cmddefs().fetch_cmds( dom );
		  for (int j=0;j<cmds.size();j++) listed_cmds.insert( cmds[j] );
		}
	    }

	  std::stringstream ss;
	  for (int i=0;i<doms.size();i++)
	    {
	      const std::vector<std::string> cmds = globals::cmddefs().fetch_cmds( doms[i] );
	      for (int j=0;j<cmds.size();j++)
		{
		  const std::string & cmd = cmds[j];
		  if ( listed_cmds.find( cmd ) != listed_cmds.end() ) continue;
		  const std::string desc = globals::cmddefs().fetch_desc_cmd( cmd );
		  if ( contains_ci( cmd , q ) || contains_ci( desc , q ) )
		    {
		      any = true;
		      ss << globals::cmddefs().help( cmd , true , false , false );
		    }
		}
	    }

	  if ( ss.str() != "" )
	    {
	      std::cout << "Matching commands\n"
			<< "-----------------\n"
			<< ss.str()
			<< "\n";
	    }

	  std::string opts;
	  for ( const auto & group : globals::optdefs().get_domains() )
	    for ( const auto & opt : globals::optdefs().get_opts( group ) )
	      if ( contains_ci( opt , q ) || contains_ci( globals::optdefs().get_desc( opt ) , q ) )
		opts += globals::optdefs().help( opt );

	  if ( opts != "" )
	    {
	      any = true;
	      std::cout << "Matching global options\n"
			<< "-----------------------\n"
			<< opts << "\n";
	    }

	  if ( ! any )
	    std::cout << "No matching domains, commands or options\n\n";
	}
      else if ( strcmp( argv[1] , "-hv" ) == 0 )
	{
	  if ( argc < 3 )
	    Helper::halt( "expecting a domain after -hv" );

	  std::string p = argv[2];

	  if ( p == "options" )
	    {
	      show_options();
	      std::exit(0);
	    }

	  if ( ! globals::cmddefs().is_domain( p ) )
	    Helper::halt( "option [" + p + "] not recognized as a domain" );

	  std::string str = p + " : " + globals::cmddefs().help_domain( p );
	  std::cout << "\n"
		    << str << "\n"
		    << std::string( str.size(),'-')
		    << "\n";

	  const std::vector<std::string> cmds = globals::cmddefs().fetch_cmds( p );
	  for (int i=0;i<cmds.size();i++)
	    std::cout << globals::cmddefs().help( cmds[i] , true , true , false ) << "\n";
	}
      else if ( argc == 2 )  // -h 
	{

	  std::cout << "\n" << usage_msg << "\n";

	  std::cout << "List of domains\n"
		    << "---------------\n";
	  
	  std::cout << globals::cmddefs().help_domains()
		    << "\n"
		    << "options    Global options (special variables), e.g. sig, path, workers\n"
		    << "\n";

	  std::cout << "For commands within a domain, add the domain label after -h, e.g.\n"
		    << "  luna -h annot\n\n";

	  std::cout << "For options and output for a given command, add the (upper-case) command after -h, e.g.\n"
		    << "  luna -h SIGSTATS\n\n";

	  std::cout << "For all global options, or just one, use\n"
		    << "  luna -h options\n"
		    << "  luna -h sig\n\n";

	  std::cout << "To search help text across domains, commands and options, use -hs, e.g.\n"
		    << "  luna -hs annot\n\n";

	  std::cout << "For verbose help for all commands in one domain, use -hv, e.g.\n"
		    << "  luna -hv summ\n\n";

	}
      else // --h all
	{
	  std::string p = argv[2] ;

	  const bool is_option = globals::optdefs().has( p );

	  // 'all'  list all commands for all domains
	  if ( p == "all" ) 
	    {
	      std::cout << globals::cmddefs().help_commands() << "\n";

	    }
	  // -h options  list all global options, by group
	  else if ( p == "options" )
	    show_options();

	  // -h {domain}  list all commands (non-verbose)
	  else if ( globals::cmddefs().is_domain(p) ) 
	    {
	      std::string str = p + " : " + globals::cmddefs().help_domain(p);
	      std::cout << "\n"
			<< str << "\n"
			<< std::string(str.size(),'-') 
			<< "\n\n"
			<< globals::cmddefs().help_commands( p , primary )
			<< "\n";
	      // e.g. annot is both a domain and an option
	      if ( is_option )
		std::cout << "There is also a global option with this name:\n\n"
			  << globals::optdefs().help( p ) << "\n";
	    }
	  
	  // -h {cmd}  list all options/tables (verbose)
	  else if ( globals::cmddefs().is_cmd(p) ) 
	    {
	      std::cout << globals::cmddefs().help( p , true , true , primary ) << "\n";
	    }
	  
	  // -h {option}  a single global option
	  else if ( is_option )
	    std::cout << "\nGlobal option, set as " << p << "=value\n\n"
		      << globals::optdefs().help( p ) << "\n";

	  // otherwise, complain
	  else  
	    std::cout << "option [" << p << "] not recognized as a domain, command or global option\n";
	}      
      std::exit(0);
    }



  
  //
  // Parse the command line
  //  --> this may execute special commands (e.g. --build)
  //      and quit, i.e. as we don't want to invoke the
  //      full output mechansism/banner etc
  //
  
  int param_from_command_line;
  
  cmdline_proc_t cmdline = parse_cmdline( argc , argv , &param_from_command_line );

  // --sqlite qualifies -o or -a; it is accepted (and has no effect) in
  // builds without DuckDB, where -o always writes SQLite
  if ( sqlite_output && cmd_t::stout_file.empty() )
    Helper::halt( "--sqlite applies only to -o or -a" );

#ifdef HAS_DUCKDB
  if ( sqlite_output && duckdb_output )
    Helper::halt( "--sqlite cannot be combined with -d" );
  // -o writes DuckDB by default (-a keeps an existing file's format)
  if ( ! sqlite_output && ! cmd_t::stout_file.empty() && ! cmd_t::append_stout_file )
    duckdb_output = true;
  // --append qualifies -o/-d DuckDB output (-a appends to either format)
  if ( duckdb_append )
    {
      if ( ! duckdb_output ) Helper::halt( "--append requires -o or -d DuckDB output (use -a to append to SQLite)" );
      cmd_t::append_stout_file = true;
    }
#endif

  if (cmdline == NOPROC && argc >= 2 && !worker_signals && terminal_stdin()
      && cmd_t::cmdline_cmds.empty() && !Helper::iequals(argv[argc-1], "-s")) {
    if (!single_recording(cmd_t::input)) {
      if (!standalone_annotation(cmd_t::input)) {
        describe_sample_list(cmd_t::input);
        return 0;
      }
    }
    cmd_t::add_cmdline_cmd("DESC");
  }

  const auto workers = cmd_t::vars.find("workers");
  if (worker_signals) {
    if (cmdline != NOPROC || worker_slice.first > worker_slice.last)
      throw std::runtime_error("invalid worker slice");
    globals::sample_list_min = worker_slice.first;
    globals::sample_list_max = worker_slice.last;
    globals::write_log = false;
    const worker_paths_t paths;
    const auto output = paths.output(luna_cli_worker_index);
    if (cmd_t::plaintext_mode) {
      if (!fs::create_directory(output))
        throw std::runtime_error("worker text output already exists: " + output.u8string());
      cmd_t::plaintext_root = output.u8string();
    } else {
      cmd_t::stout_file = output.u8string();
    }
    if (globals::write_naughty_list) {
      const auto fail_list = paths.fail_list(luna_cli_worker_index);
      if (output_exists(fail_list))
        throw std::runtime_error("worker fail-list already exists: " + fail_list.u8string());
      globals::naughty_list = fail_list.u8string();
    }
  } else if (workers != cmd_t::vars.end()) {
    const int requested = positive_integer(workers->second, "workers");
    if (cmdline != NOPROC || single_recording(cmd_t::input))
      throw std::runtime_error("workers requires a sample-list analysis");
    if (requested > 1) return parallel_cli(argc, argv, requested);
    if (!cmd_t::plaintext_mode && cmd_t::stout_file.empty())
      throw std::runtime_error("workers requires file output");
  }

  if (globals::write_naughty_list) {
    auto file = LunaIO::open_ofstream(globals::naughty_list);
    if (!file) throw std::runtime_error("could not initialize fail-list " + globals::naughty_list);
  }

  //
  // mirror log to file?
  //
  
  if ( globals::write_log )
    {
      logger.write_log( Helper::expand( globals::log_file ) );
      
      // if we previously did a command-line dump (w/ --log) then
      // write that out now - it will already have been sent to std::cerr
      // before the logger was started properly

      if ( cmd_dump != "" ) logger.print_to_file( cmd_dump );

    }
  
  //
  // banner
  //
  
  logger.banner( globals::version , globals::date );


  //
  // initialize output to a STOUT db or not?
  //
  
  if ( cmd_t::stout_file.find( globals::indiv_wildcard ) != std::string::npos )
    {
      cmd_t::has_indiv_wildcard = true;
      cmd_t::stout_template = cmd_t::stout_file;
    }
  
  //
  // text-table mode?
  //
  
  // --hdstats-pc-desc is a stdout-only utility.  In particular, retain
  // compatibility with an old "-o out.db" invocation without attaching to
  // (or truncating) that database.
  if ( cmdline == PROC_HDSTATS_PC_DESC || cmdline == PROC_HDSTATS_DESC )
    writer.nodb();
  else if ( cmd_t::plaintext_mode )
    {
      writer.use_plaintext( cmd_t::plaintext_root );
    }
  // else was an output db specified?
  else if ( cmd_t::stout_file != "" )
    {
      
      // if using indiv-specific output databases, postpone this...
      if ( ! cmd_t::has_indiv_wildcard ) 
	{
	  if (worker_signals) {
	    const auto output = fs::u8path(cmd_t::stout_file);
	    check_worker_journals(output);
	    if (fs::is_directory(fs::symlink_status(output)))
	      throw std::runtime_error("worker database path is a directory: " + output.u8string());
	    fs::remove(output);
	  } else if (!cmd_t::append_stout_file) {
	    Helper::deleteFile(cmd_t::stout_file);
	  }
	  
	  attach_output( cmd_t::stout_file );
	}
    }
  // otherwise, just send to std out
  else 
    writer.nodb();

  
  //
  // branch off to run any cmdline driven special functions not already done
  // then quit
  //
  
  if ( cmdline != NOPROC )
    {
      exec_cmdline_procs( cmdline , argc, argv, param_from_command_line );
      writer.close();
      return 0;
    }
  
  
  //
  // if here, we're expecting to apply luna commands to one or more data inputs
  //   --> iterate through the primary sample-list
  //
  
  int processed = 0, failed = 0;
  int actually_processed = 0;
  
  while ( ! std::cin.eof() && !luna_cli::interrupted() )
    {
      cmd_t cmd ; // scans STDIN for next command
	    
      if ( cmd.empty() ) break;

      ++processed;

      if ( ! cmd.valid() )
	++failed;
      else
	{
	  
	  // process command ( most will iterate over 1 or more EDFs)
	  if ( cmd.process_edfs() ) 
	    process_edfs(cmd);
	  else // handle any exceptions 
	    {

	      // [ currently, this single exception not used ...
	      //   --> if needed, better to hook in as a command-line
	      //       function
	      
	      // i.e. commands where we do not simply iterate over the
	      // EDF filelist; note, these currently are only
	      // applicable in the single command mode;
	      
	      if ( cmd.is( 0 , "INTERVALS" ) ) 
		proc_intervals( cmd.param(0) , cmd.data() );
	      
	    }
	  
	}
      
      // if received command from the -s option, we are all done
      if ( cmd_t::cmdline_cmds != "" ) break;
      
    }
  

  //
  // wrap up
  //

  logger << "...processed " << processed << " command set(s), ";

  if ( failed == 0 ) logger << " all of which passed" << "\n";
  else logger << failed << " of which failed\n";
  
  writer.close();
  if (luna_cli::interrupted()) return 130;
  return globals::retcode;
}
catch (const std::exception &e)
{
  logger.off();
  writer.close();
  std::cerr << "error : " << e.what() << "\n";
  return 1;
}

void process_edfs( cmd_t & cmd )
{
  
  //
  // Iterate over some or all of a list of EDFs and annotations,
  // performing one or more commands
  //

  if ( cmd.num_cmds() == 0 ) return;  // nothing to do
  
  if ( ! Helper::fileExists( cmd.data() )
       && !( edf_t::has_lsf() && Helper::file_extension(cmd.data(),"lsf")
             && Helper::fileExists(cmd.data() + "/manifest.txt") ) )
    Helper::halt( "could not find file list, " + cmd.data() );

  
  //
  // Open sample-list, or working with single EDF (or ASCII file)?
  //

  const bool recording = single_recording(cmd.data());
  const bool single_annot = !recording && cmd.num_cmds() == 1 && cmd.is(0, "DESC")
    && standalone_annotation(cmd.data());
  const bool single_edf = recording || single_annot;
  const bool single_txt = globals::param.has("-fs");
  const bool empty_edf = cmd.data() == "." || single_annot;

  // Read this once for the whole input, rather than once per EDF.  The
  // override is applied below after an EDF has been created/attached and
  // before annotations are initialized or loaded.
  start_override_map_t start_overrides;
  bool have_start_overrides = false;
  std::map<std::string,std::string>::const_iterator sf = cmd_t::vars.find( "start-file" );
  if ( sf == cmd_t::vars.end() ) sf = cmd_t::vars.find( "--start-file" );
  if ( sf == cmd_t::vars.end() ) sf = cmd_t::vars.find( "-start-file" );
  if ( sf != cmd_t::vars.end() )
    {
      start_overrides = read_start_file( sf->second );
      have_start_overrides = true;
    }
    
  std::ifstream EDFLIST;

  if ( ! single_edf )
    EDFLIST = LunaIO::open_ifstream( cmd.data() , std::ios::in );
  
  //
  // Do we have a search path for EDFs and ANNOTs?
  //

  if ( single_edf && globals::param.has( "path" ) )
    Helper::halt( "cannot specify project path in single EDF mode" );

  // nb. loc-path=T has no effect for a single EDF
  const bool has_project_path = ! single_edf && Helper::set_project_path( cmd.data() );

  if ( has_project_path )
    logger << "path    : " << globals::project_path << "\n";

  //
  // Report on any slices
  //

  if ( ! single_edf )
    {
      if ( globals::sample_list_min != -1 || globals::sample_list_max != -1 )
	{
	  if ( globals::sample_list_min == globals::sample_list_max ) 
	    logger << "row(s)  : #" << globals::sample_list_min << " ( n = 1 )\n";
	  else
	    logger << "row(s)  : #" << globals::sample_list_min << " -> #"
		   << globals::sample_list_max
		   << " ( n = " << globals::sample_list_max - globals::sample_list_min + 1 << " )\n";
	}
      else if ( globals::sample_list_ids.size() )
	{
	  // list the IDs (the first few, if many), e.g. to make it clear if
	  // an option missing its =value was taken as an ID
	  const size_t n = globals::sample_list_ids.size() , max_shown = 5;
	  logger << "row(s)  : with ID" << ( n == 1 ? " " : "s " );
	  size_t shown = 0;
	  for ( const auto & id : globals::sample_list_ids )
	    {
	      if ( shown == max_shown ) { logger << ", ..."; break; }
	      logger << ( shown++ ? ", " : "" ) << "'" << id << "'";
	    }
	  logger << " ( n = " << n << " )\n";
	}
      else	
	logger << "row(s)  : all\n";
    }
  

  //
  // Start iterating through it
  //
  
  int row = 0;
  int actual = 0;

  while ( (single_edf || ! EDFLIST.eof()) && !luna_cli::interrupted() )
    {

      // each line should contain (tab-delimited)  
      //  1  ID
      //  2  EDF file
      //  3+ other optional ANNOT files for that EDF
      
      std::string rootname;
      std::string edffile;
      std::vector<std::string> tok;
      
      if ( ! single_edf )
	{
	  std::string line;
	  
	  Helper::safe_getline( EDFLIST , line);
	  
	  if ( line == "" ) continue;

	  //
	  // If we are only looking at a subset of the sample list, 
	  // might skip here	  
	  //
	  
	  ++row;
	  if (worker_slice.last && row > worker_slice.last) break;
	  if (!row_in_range(row)) continue;

	  tok = sample_row(line);

	  // allow '.' missing value for annots?

	  if ( tok.size() == 3 && tok[2] == "." ) tok.resize(2);

	  // ignore SL annots?

	  if ( globals::skip_sl_annots ) tok.resize(2);

	  // ignore SL EDF (treat as annot-only, i.e. as if EDF field were '.')

	  if ( globals::skip_sl_edfs ) tok[1] = ".";

	  // allow annot field to be comma delimited? expand out here
	  
	  if ( tok.size() == 3 )
	    {
	      std::vector<std::string> annot_fields = Helper::parse( tok[2] , globals::file_list_delimiter );
	      if ( annot_fields.size() > 1 )
		{
		  tok.resize( 2 + annot_fields.size() );
		  for (int a=0; a<annot_fields.size();a++)
		    tok[a+2] = annot_fields[a];
		}
	    }

	  // remove any quotes (e.g. we're okay to have spaces in names now, as tab delim

	  for (int t=1;t<tok.size();t++)
	    tok[t] = Helper::unquote( tok[t] );
	  
	  // add in project path to relative paths?
	  // (but keep absolute paths or empty files (.) as they are)

	  if ( has_project_path )
	    {
	      for (int t=1;t<tok.size();t++)
		tok[t] = Helper::add_project_path( tok[t] );
	    }
	  
	  // extract main items (ID, signal EDF)

	  rootname = tok[0];
	  edffile  = tok[1];
	  
	  // swap in new ID?
	  rootname = cmd_t::remap_id( rootname );
	  
		  if (!row_id_selected(rootname)) continue;

	}
      else 
	{
	  edffile = cmd.data();
	  rootname = edffile;
	  
	  // remove .edf from ID, making file name ==> ID 
	  if ( Helper::file_extension( rootname , "edf" ) )
	    rootname = rootname.substr( 0 , rootname.size() - 4 );
	  else if ( edf_t::has_lsf() && Helper::file_extension( rootname , "lsf" ) )
	    rootname = rootname.substr( 0 , rootname.size() - 4 );
	  else if ( Helper::file_extension( rootname , "edfz" ) )
	    rootname = rootname.substr( 0 , rootname.size() - 5 );
	  else if (  Helper::file_extension( rootname , "edf.gz" ) )
	    rootname = rootname.substr( 0 , rootname.size() - 7 );
	  
	  tok.resize(2);
	  tok[0] = rootname;
	  tok[1] = edffile;
          if (single_annot) {
            tok.push_back(edffile);
            tok[1] = edffile = ".";
          }
	}


      //
      // File in exclude list? (or not in an include list?)
      //

      if (!row_id_included(rootname))
	{
	  logger << "\n"
		 << "___________________________________________________________________\n"
		 << "  **********************************\n"
		 << "  * Skipping EDF " << rootname << "\n"
		 << "  **********************************\n"
		 << "\n";

	  continue; // to the next EDF in the list
	}
      

      //
      // Begin running through the series of commands
      //
      
      logger  << "\n___________________________________________________________________\n"
	      << "Processing: " << rootname 
	      << " [ #" << (single_edf ? 1 : row) << " ]" << "\n";
      

      //
      // Do we need to open an individual-specific out-db?
      //
      
      if ( cmd_t::has_indiv_wildcard ) 
	{

	  if ( cmd_t::plaintext_mode )
	    Helper::halt( "cannot specify -t and have ^ wild card" );

	  cmd_t::stout_file = cmd_t::resolved_outdb( rootname , cmd_t::stout_template );
	  
	  // if not append-mode, first wipe it
	  if ( ! cmd_t::append_stout_file ) 
	    Helper::deleteFile( cmd_t::stout_file );
	  
	  attach_output( cmd_t::stout_file );
	  
	  logger << " writing to " << writer.name() << "\n";

	}
      

      //
      // Begin transaction
      //

      writer.begin();

      writer.clear_tags();

      writer.id( rootname , edffile );
          
      
      //
      // Unset 'problem' and 'empty' flags (i.e. for bailing for this individual)
      //
      
      globals::problem = false;

      globals::empty = false; 

      //
      // Compile annotation file names before loading
      //

      for (int i=0;i<globals::annot_files.size();i++)
	{
	  // absolute paths are kept as is; project path may be "" if not set
	  tok.push_back( Helper::add_project_path( globals::annot_files[i] ) );
	}
      
      //
      // Get annotation files (as the above may contain folders)
      //

      std::vector<std::string> afiles;
      
      if ( ! globals::skip_nonedf_annots ) 
	{
	  
	  for (int i=2;i<tok.size();i++) 
	    {
	      
	      std::string fname = Helper::expand( tok[i] );
	      
	      if ( fname[ fname.size() - 1 ] == globals::folder_delimiter ) 
		{
		  // this means we are specifying a folder, in which case search for all files that 
		  // start id_<ID>_* and attach thoses
		  DIR * dir;		  
		  struct dirent *ent;
		  if ( (dir = opendir ( fname.c_str() ) ) != NULL )
		    {
		      /* print all the files and directories within directory */
		      while ((ent = readdir (dir)) != NULL)
			{
			  std::string fname2 = ent->d_name;
			  // only annot files (.xml, .ftr, .annot, .eannot)
			  if ( Helper::file_extension( fname2 , "annot" ) ||
			       Helper::file_extension( fname2 , "txt" ) ||
			       Helper::file_extension( fname2 , "tsv" ) ||
			       Helper::file_extension( fname2 , "xml" ) ||
			       Helper::file_extension( fname2 , "ameta" ) ||
			       Helper::file_extension( fname2 , "stages" ) ||
			       Helper::file_extension( fname2 , "eannot" ) )   
			    {
			      afiles.push_back( fname + fname2 );
			    }			 
			}
		      closedir (dir);
		    }
		  else 
		    Helper::halt( "could not open folder " + fname );
		}
	      else
		{
		  
		  // only annot files (.xml, .ftr, .annot, .eannot)                                            
		  // i.e. skip .sedf files that might also be specified as 
		  // attached to this EDF
		  if ( Helper::file_extension( fname , "annot" ) ||
		       Helper::file_extension( fname , "txt" ) ||
		       Helper::file_extension( fname , "tsv" ) ||
		       Helper::file_extension( fname , "xml" ) ||
		       Helper::file_extension( fname , "ameta" ) ||
		       Helper::file_extension( fname , "stages" ) ||
		       Helper::file_extension( fname , "eannot" ) )
		    {
		      afiles.push_back( fname );	 
		    }
		  else
		    Helper::halt( "did not recognize annotation file extension: " + fname );
		} 
	      
	    }
	}
      

      //
      // Limited to specific signals to load in?
      //
      
      const std::set<std::string> * inp_signals = NULL;
      const std::set<std::string> * inp_signals_drop = NULL;
      
      if ( cmd.signals().size() > 0 ) inp_signals = &cmd.signals();
      if ( cmd.drops().size() > 0 ) inp_signals_drop = &cmd.drops();

      
      //
      // load EDF
      //

      annotation_set_t annotations;
      
      edf_t edf( &annotations );      
      
      bool okay = true; 

      //
      // Read a single input from ASCII
      //

      if ( single_txt )
	{
	  
	  int fs = parse_ascii_fs_arg( globals::param.requires( "-fs" ) ); // -ve value means exact 1/R
	  std::string startdate = globals::param.has("-date") ? globals::param.value( "-date" ) : "01.01.00" ; 
	  std::string starttime = globals::param.has("-time") ? globals::param.value( "-time" ) : "00.00.00" ; 
	  std::string id = globals::param.has("-id") ? globals::param.value( "-id" ) : rootname ; 

	  std::vector<std::string> labels;
	  if ( globals::param.has("-chs" ) ) labels = globals::param.strvector( "-chs" ); 
	  
	  okay = edf.read_from_ascii( edffile , 
				      id , 
				      fs , 
				      labels , 
				      startdate , starttime );

	}
      else if ( empty_edf || edffile == "." ) // i.e. sample-list empty EDF called for
	{	  

	  int default_nr = 60 * 60 * 6 ; // 6 hrs
	  std::string default_startdate = "01.01.00";
	  std::string default_starttime = "00.00.00";

	  const bool has_specifics = globals::param.has( "-date" )
	    || globals::param.has( "-time"  )
	    || globals::param.has( "-rs"  ) 
	    || globals::param.has( "-nr"  ) ;

	  // An empty EDF with annotation files is an annotation-only input.  In
	  // this case the EDF timeline is only a placeholder: annotation times
	  // should not determine its size, nor should the placeholder truncate
	  // annotations.  Explicit record settings and range filtering still
	  // take precedence.
	  const bool annot_only = ( empty_edf || edffile == "." )
	    && afiles.size() > 0;

	  // For annotation-only empty EDFs, detect the required start/time span
	  // by default.  This can be disabled for cases such as large overlap
	  // inputs, where the EDF duration is irrelevant and a pre-scan may be
	  // unnecessarily expensive.
	  bool detect_times_enabled = true;
	  std::map<std::string,std::string>::const_iterator dt = cmd_t::vars.find( "detect-times" );
	  if ( dt != cmd_t::vars.end() )
	    detect_times_enabled = Helper::yesno( dt->second );

	  if ( annot_only && ! detect_times_enabled
	       && ! globals::param.has( "-nr" )
	       && ! globals::param.has( "-rs" ) )
	    {
	      default_nr = 1;
	      default_startdate = "01.01.85";
	      default_starttime = "00.00.00";
	    }

	  if ( annot_only
	       && cmd_t::vars.find( "drop-annots-past-end" ) == cmd_t::vars.end() )
	    globals::drop_annots_past_end = false;
	  

	  //
	  // Update start time/date from annots (if *no* parameters otherwise given)
	  //
	  
	  if (single_annot && !has_specifics &&
              (Helper::file_extension(cmd.data(), "eannot") || Helper::file_extension(cmd.data(), "stages")
               || Helper::file_extension(cmd.data(), "eannot.txt"))) {
            // Epoch label files have one nonempty line per epoch. Size the
            // placeholder before the annotation loader checks its epoch count.
            auto labels = LunaIO::open_ifstream(cmd.data());
            if (!labels) Helper::halt("could not read epoch annotations " + cmd.data());
            int epochs = 0;
            std::string label;
            while (std::getline(labels, label))
              if (!label.empty() && label != "\r") ++epochs;
            default_nr = std::max(1, static_cast<int>(std::ceil(epochs * globals::default_epoch_len)));
          }
          else if ( detect_times_enabled && ! has_specifics )
	    annotation_set_t::detect_times( afiles ,
					    &default_starttime, &default_startdate, &default_nr );
	  	  
	  //
	  // Generate an empty EDF
	  //
	  
	  const int nr = globals::param.has( "-nr" ) 
	    ? globals::param.requires_int( "-nr" ) 
	    : default_nr ; 
	  
	  const int rs = globals::param.has( "-rs" )
	    ? globals::param.requires_int( "-rs" )
	    : 1 ; // in full seconds (integer)
	  
	  const std::string startdate = globals::param.has("-date")
	    ? globals::param.value( "-date" )
	    : default_startdate ; 

	  const std::string starttime = globals::param.has("-time")
	    ? globals::param.value( "-time" )
	    : default_starttime ; 

	  const std::string id = globals::param.has("-id")
	    ? globals::param.value( "-id" )
	    : rootname ;
	  
	  okay = edf.init_empty( id , nr , rs , startdate , starttime );
	}
      else // attach an EDF from disk
        {
          const bool profile_edf = std::getenv("LUNA_PROFILE_EDF") != nullptr;
          const auto opened = profile_edf ? std::chrono::steady_clock::now()
                                          : std::chrono::steady_clock::time_point{};
          okay = edf.attach( edffile , rootname , inp_signals , inp_signals_drop );
          if (profile_edf)
            {
              const std::chrono::duration<double, std::milli> elapsed =
                std::chrono::steady_clock::now() - opened;
              std::cerr << "LUNA_EDF_OPEN_MS=" << elapsed.count() << '\n';
            }
        }



      //
      // Check status of attached data, whatever the source
      //

      if ( ! okay )
	{
#ifdef __EMSCRIPTEN__
	  globals::retcode = 1;
#else
	  if (worker_slice.last) globals::retcode = 1;
#endif
	  globals::problem = true;

	  logger << "**warning: problem loading " 
		 << edffile << ", skipping..." << "\n";
	  
	  if ( globals::write_naughty_list )
	    {
	      logger << "**writing ID " << edf.id << " to " <<  globals::naughty_list << "\n";
	      std::ofstream PROBLEMS = LunaIO::open_ofstream( globals::naughty_list , std::ios_base::app );
	      PROBLEMS << edf.id << "\n";
	      PROBLEMS.close();
	    }
	 	  
	  writer.commit();
	  luna_cli::report_worker_record();
	  if (single_edf) break;
	  continue;
	}

      if ( have_start_overrides )
	{
	  std::string start_lookup_id = rootname;
	  // In `luna .` mode the input ID can be supplied separately.  Accept
	  // both the normal special-variable spelling and the conventional
	  // double-dash spelling for this lookup.
	  if ( empty_edf )
	    {
	      std::map<std::string,std::string>::const_iterator iid = cmd_t::vars.find( "id" );
	      if ( iid == cmd_t::vars.end() ) iid = cmd_t::vars.find( "--id" );
	      if ( iid == cmd_t::vars.end() ) iid = cmd_t::vars.find( "-id" );
	      if ( iid != cmd_t::vars.end() ) start_lookup_id = iid->second;
	    }

	  const start_override_t * ov = find_start_override( start_overrides , start_lookup_id );
	  if ( ov != NULL )
	    {
	      if ( ov->has_date ) edf.header.startdate = ov->date;
	      if ( ov->has_time ) edf.header.starttime = ov->time;
	      logger << "  start-file: set";
	      if ( ov->has_date ) logger << " START_DATE=" << ov->date;
	      if ( ov->has_time ) logger << " START_TIME=" << ov->time;
	      logger << " for " << start_lookup_id << "\n";
	    }
	  else
	    logger << "  start-file: no matching ID for " << start_lookup_id << "\n";
	}
      

      //
      // ensure we've cleaned the freezer (except this new self)
      //
      
      freezer.clean( &edf );
      
      //
      // Check labels are still unique given aliases
      //

      edf.header.check_channels();

      //
      // Give annotations some basic details about the EDF
      //

      edf.annotations->set( &edf );
      
    
      //
      // Attach annotations from files
      //
      
      for (int i=0;i<afiles.size();i++) 
	edf.load_annotations( afiles[i] );  
      
      //
      // Attach EDF Annotations, potentially
      //

      if ( edf.header.edfplus )
	{
	  // must read if EDF+D (but only the time-track will be taken in)
	  // if EDF+C, then look at 'skip-edf-annots' flag
	    
	  if ( edf.header.continuous && ! globals::skip_edf_annots )
	    edf.annotations->from_EDF( edf , edf.edfz_ptr() );
	  else if ( ! edf.header.continuous )
	    edf.annotations->from_EDF( edf , edf.edfz_ptr() );
	}
      
      
      //
      // Now, all annotations (except EPOCH-ANNOT) are attached and can be reported on
      //
      
      std::vector<std::string> names = edf.annotations->names();
      
      if ( names.size() > 0 ) logger << "\n annotations:\n";
      
      for (int a = 0 ; a < names.size() ; a++ )
	{
	  
	  annot_t * annot = edf.annotations->find( names[a] );
	  
	  if ( annot == NULL ) Helper::halt( "internal problem in list_all_annotations()" );

	  // do not show special annots [ duration_hms, duration_sec, epoch_sec, start_hms ]
	  if ( annot->special() ) continue;
	  
	  const int num_events = annot->num_interval_events();
	  const int nf = annot->types.size();


	  // verbose mode

	  if ( globals::verbose )
	    {
	      
	      logger << "  [" << names[a] << "] " 
		     << num_events << " instance(s)"
		     << " (from " << annot->file << ")\n";
	      
	      // list instance IDs (up to 4) if multiple or differnt from annot name
	      // but only if there are >1 unique value, *and* the number of unique values
	      // does not equal the total instance count (i.e. do not print if just time-stamp
	      // or count for each ID, only if some coding
	      
	      std::set<std::string> instance_ids = annot->instance_ids();
	      
	      if ( instance_ids.size() > 0 && instance_ids.size() != num_events ) 
		{
		  
		  if ( ! ( instance_ids.size() == 1 
			   && ( *instance_ids.begin()  == names[a] || *instance_ids.begin() == "." ) ) )
		    {
		      logger << "   " << instance_ids.size() << " instance IDs: ";
		      std::set<std::string>::const_iterator ii = instance_ids.begin();
		      int icnt = 0 ; 
		      while ( ii != instance_ids.end() )
			{
			  logger << " " << *ii ;
			  ++icnt;
			  if ( icnt > 4 ) { logger << " ..." ; break;  }
			  ++ii;		  
			}
		      logger << "\n";
		    }
		}
	  	
	      // lists meta-data
	      
	      if ( nf > 1 )
		{
		  logger << "   w/ " << nf << " field(s):";
		  std::map<std::string,globals::atype_t>::const_iterator aa = annot->types.begin();
		  while ( aa != annot->types.end() )
		    {
		      logger << " " << aa->first << "[" << globals::type_name[ aa->second ] << "]";
		      ++aa;
		    }
		  logger << "\n";
		}

	    }

	  //
	  // else non-verbose annotaiton listing
	  //

	  else
	    {
	      if ( a != 0 && a % 4 == 0 ) logger << "\n ";
	      else if ( a != 0 ) logger << " |";
	      else logger << " ";
	      logger << " " << names[a] << " (x" << num_events << ")";
	    }
	  
	}

      logger << "\n";
      
      
      //
      // Automatically generate channel type variables based on attached EDF
      //

      cmd.define_channel_type_variables( edf );


      //
      // Set special 'id' variable to EDF ID
      //

      cmd_t::ivars[ edf.id ][ "id" ] = edf.id;

      
      //
      // List any individual level variables (including new channel type variables, and ${id})
      //

      if ( cmd_t::ivars.find( edf.id ) != cmd_t::ivars.end() )
	{
	  logger << "\n variables:\n";
	  
	  const std::map<std::string,std::string> & newvars = cmd_t::ivars.find( edf.id )->second;
	  std::map<std::string,std::string>::const_iterator vv = newvars.begin();
	  int icnt = 0 ;
	  while ( vv != newvars.end() )
	    {

	      if ( vv->second != "" )
		{
		  if ( globals::verbose )
		    {
		      logger << "  " << vv->first << "=" << vv->second << "\n";
		    }
		  else		    
		    {
		      if ( icnt % 5 == 4 ) logger << "\n ";
		      else if ( icnt != 0 ) logger << " |";
		      else logger << " ";
		      logger << " " << vv->first << "=" << Helper::brief( vv->second , 13 ) ;		    
		      ++icnt;
		    }
		}	      
	      ++vv;
	    }
	  logger << "\n";
	}

      
      //
      // Swap in (indiv-level) variables into the command file
      //  - update any indiv-wildcards in the command list
      //  - include any @includes
      //

      cmd.replace_wildcards( rootname );

      
      //
      // Evaluate all commands
      //

      const bool cmd_okay = cmd.eval( edf );
#ifdef __EMSCRIPTEN__
      if (!cmd_okay) globals::retcode = 1;
#else
      if (worker_slice.last && !cmd_okay) globals::retcode = 1;
#endif
      

      //
      // done 
      //
      
      ++actual;

      //
      // commit output to DB
      //

      writer.commit();
      luna_cli::report_worker_record();


      //
      // clean up if using individual-specific outdb
      // or if in plaintext mode (i.e. as one folder per individual)
      //
      
      if ( cmd_t::has_indiv_wildcard || cmd_t::plaintext_mode ) 
	writer.close();


      //
      // clean the freezer
      //

      freezer.clean( &edf );


      //
      // all done / next EDF
      //
      
      if ( single_edf ) break;

      
    }
  
  
  //
  // Close sample-list if open
  //
  
  if ( ! single_edf ) 
    EDFLIST.close();
  

  //
  // All done, goodnight.
  //

  logger << "\n"
	 << "___________________________________________________________________"
	 << "\n"
	 << "...processed " << actual << " EDFs, done."
	 << "\n";

  // a worker sees only part of the list: checked by the parent process instead
  if ( ! single_edf && ! worker_slice.last && ! luna_cli::interrupted() )
    check_unmatched_ids();

}



// ------------------------------------------------------------
// ------------------------------------------------------------
//                 Misc helper functions 
// ------------------------------------------------------------
// ------------------------------------------------------------


// populate paramters from stdin instead of the command line

void build_param_from_stdin( param_t * param )
{
  
  while ( ! std::cin.eof() )
    {
      std::string x;
      std::cin >> x;      
      if ( std::cin.eof() ) break;
      if ( x == "" ) continue;
      param->parse( x ); 
    }

  // swap in wildcards: here, means @{includes} 
  param->update( "." , globals::indiv_wildcard  );

}


//
// construct parameters for command-line functions (e.g. build) 
// from the command line / stdin

void build_param( param_t * param , int argc , char** argv , int start )
{

  // get arguments from stdin (rather than the command line options)?
  
  if ( start == 0 )
    {
      build_param_from_stdin( param );
      return;
    }

  //
  // this only triggered w/ command-line commands, e.g. --fft, etc
  // where we have an --options argument;  start equals the arg after that
  //
  
  for (int i=start; i<argc; i++)
    {
      std::string x = argv[i];
      if ( x == "" ) continue;
      param->parse( x ); 
    }
  
  // swap in wildcards: here, means @{includes} 
  param->update( "." , globals::indiv_wildcard  );

}


//
// report Luna version
//

std::string luna_base_version() 
{
  std::stringstream ss;
  ss << "luna-base version " << globals::version << " (release date " << globals::date << ")\n";
  ss << "luna-base build date/time " << globals::build_date() << "\n";
  if ( ! globals::git_commit().empty() )
    ss << "luna-base git commit " << globals::git_commit() << "\n";
  ss << "luna-base platform " << globals::build_platform() << "\n";
  return ss.str();
}


//
// "handle" out-of-memory conditions
//

void NoMem()
{
  std::cerr << "*****************************************************\n"
	    << "* FATAL ERROR    Exhausted system memory            *\n"
	    << "*                                                   *\n"
	    << "* You need a smaller dataset or a bigger computer...*\n"
	    << "*                                                   *\n"
	    << "* Forced exit now...                                *\n"
	    << "*****************************************************\n\n";
  std::exit(1);
}


//
// write log output to file
//

std::string log_commands( int argc , char ** argv )
{

  std::stringstream ss;
  
  bool dump = false; 
  
  for (int i=0; i<argc; i++)
    {
      if ( strcmp( argv[i] ,"--log" ) == 0 )
	{
	  dump = true;
	  break;
	}
    }
  
  if ( ! dump ) return "";

  bool has_s = false;
  
  // note - anything in ' ' quotes is read as a single item; need to parse out first;
  std::string str ;
  for (int i=0; i<argc; i++)
    {
      str.append( argv[i] );
      str.push_back( ' ' );
    }

  // remove any tabs and newlines
  str = Helper::search_replace( str , '\n' , ' ');
  str = Helper::search_replace( str , '\t' , ' ');
  
  std::vector<std::string> tok = Helper::parse( str , ' ' );

  const int n = tok.size();
  
  ss << "\n"
     << "# " << std::string( 78 , '=' ) << "\n"
     << "\n";
  
  for (int i=0; i<n; i++)
    {
      std::string s = tok[i] ;
      if ( s == "--log" ) continue;
      
      std::string spc = i == 0 ? "" : " ";
      if ( ( ! has_s )  && ( s[0] == '-' || s.find( "=" ) != std::string::npos ) ) spc = " \\\n     ";
      else if ( s == "&" ) spc = " \n        ";  // no newline '\' char

      // now in command string?
      if ( s == "-s" ) { s = "-s '"; has_s = true; }
      
      ss << spc << s ;
      
    }
  
  if ( has_s ) ss << " '";

  ss << "\n\n"
     << "# " << std::string( 78 , '-' ) << "\n"
     << "\n";

  // send to std::cerr
  std::cerr << ss.str();
  
  // & return string (if want to save to file later, via log=file.log)
  return ss.str();
  
}


// 
// parse the command line
//

cmdline_proc_t parse_cmdline( int argc , char ** argv , int * param_from_command_line )
{

  // no inputs?
  if ( argc == 1 ) return NOPROC;

  // implement '--options' feature (i.e. args following
  //  go into a param_t that is passed to the special
  //  cmdline-function
    
  // use standard input versus command line for
  // command-line options (e.g. --massoc, --psc, etc)
  //
  // (default) get options from stdin: (param_from_command_line == 0)
  //
  //   echo "load=file.dat rows" | luna --massoc -o out.db @param.txt vars=phe.txt
  //
  // else, if --options appears as a command line option, then take
  //   everything after that as options for --command i.e. to build
  //   the param_t object
  //
  //   luna --massoc -o out.db @param.txt --options vars=phe.txt load=file.data rows
  //
  
  *param_from_command_line = 0 ; 
  
  for (int i=1; i<argc; i++)
    {
      if ( strcmp( argv[i] , "--options" ) == 0 ||
	   strcmp( argv[i] , "--opt" ) == 0 )
	{
	  *param_from_command_line = i+1;
	  break;
	}
    }	
  
  
  //
  // pick off any special functions here:
  // if the first arg is recognized as a function
  // rather than some form of data input
  //
  
  std::string arg1( argv[1] );
  
  // map of command line options

  std::map<std::string,cmdline_proc_t> clmap;
  
  // primary
  clmap[ "--validate" ]     = PROC_VALIDATE ;
  clmap[ "--build" ]        = PROC_BUILD;
  clmap[ "--waveforms" ]    = PROC_WAVEFORM_SUMMARY;
  clmap[ "--repath" ]       = PROC_REPATH;
  clmap[ "--merge" ]        = PROC_MERGE;
  clmap[ "--bind" ]         = PROC_BIND;
  clmap[ "--xml" ]          = PROC_XML1;
  clmap[ "--xml2" ]         = PROC_XML2;
  clmap[ "--eval" ]         = PROC_EVAL;
  clmap[ "--eval-verbose" ] = PROC_EVAL_VERBOSE;  
 
  // signal processing 
  clmap[ "--fft" ]          = PROC_FFT ;
  clmap[ "--cwt-design" ]   = PROC_CWT_DESIGN ;
  clmap[ "--cwt" ]          = PROC_CWT_DESIGN ;
  clmap[ "--fir-design" ]   = PROC_FIR_DESIGN ;
  clmap[ "--filter-design" ]= PROC_FILTER_DESIGN ;

  // linear models / analysis
  clmap[ "--gpa-prep" ]     = PROC_GPA_PREP ;
  clmap[ "--gpa" ]          = PROC_GPA_RUN ;
  clmap[ "--ged-group" ]    = PROC_GED_GROUP ;
  clmap[ "--cpt" ]          = PROC_CPERM_TEST ;
  clmap[ "--overlap" ]      = PROC_OVERLAP ;
  
  // dimension reduction (SVD/NMF)
  clmap[ "--psc" ]          = PROC_PSC;
  clmap[ "--nmf" ]          = PROC_NMF;
  clmap[ "--hdstats-pc" ]   = PROC_HDSTATS_PC;
  clmap[ "--hdstats-pc-desc" ] = PROC_HDSTATS_PC_DESC;
  clmap[ "--hdstats-desc" ] = PROC_HDSTATS_DESC;
  clmap[ "--hypno-pc" ]     = PROC_HYPNO_PC;

  // microstate analysis helper functions
  clmap[ "--kmer" ]         = PROC_MS_KMER;
  clmap[ "--cmp-maps" ]     = PROC_MS_CMP_MAPS;
  clmap[ "--correl-maps" ]  = PROC_MS_CORR_MAPS;
  clmap[ "--label-maps" ]   = PROC_MS_LABEL_MAPS;

  // POPS staging
  clmap[ "--pops" ]         = PROC_POPS;
  clmap[ "--eval-stages" ]  = PROC_EVAL_STAGES;
  clmap[ "--priors" ]       = PROC_POPS_ESPRIORS;
  clmap[ "--calibration" ] = PROC_POPS_CALIBRATION;
  clmap[ "--pops-calibration" ] = PROC_POPS_CALIBRATION;

  // DPP model training
  clmap[ "--dpp-fit" ]      = PROC_DPP_FIT;
  
  // some further redundant / obscure options 
  clmap[ "--otsu" ]         = PROC_OTSU;
  clmap[ "--lgbm" ]         = PROC_LGBM;
  clmap[ "--assoc" ]        = PROC_ASSOC;
  clmap[ "--massoc" ]       = PROC_MASSOC;
  clmap[ "--pdc" ]          = PROC_PDC;
  clmap[ "--pdlib" ]        = PROC_PDLIB;

  // do we recognize the first arg as a special cmd?
  // if so, stop now but pass the cmdline function
  // to main();  we still want to process other command line
  // options (before --options) as they may contain e.g.
  // info on the -o out.db etc
  
  cmdline_proc_t cmdline = NOPROC;
  
  if ( clmap.find( arg1 ) != clmap.end() )
    cmdline = clmap[ arg1 ];

  // This standalone utility intentionally accepts the compact form
  //   luna --pops-calibration file=posteriors.txt bins=10
  // in addition to Luna's usual --options form used by older utilities.
  if ( cmdline == PROC_POPS_CALIBRATION && *param_from_command_line == 0 )
    // Negative marker: accept compact calibration arguments while still
    // letting the normal command-line pass process -o/-a/-t/@file/--flag.
    *param_from_command_line = -2;
  // This utility is normally invoked in compact form, e.g.
  //   luna --hdstats-pc-desc model=reference.txt
  // rather than by piping its sole parameter through stdin.
  if ( cmdline == PROC_HDSTATS_PC_DESC && *param_from_command_line == 0 )
    *param_from_command_line = -3;
  if ( cmdline == PROC_HDSTATS_DESC && *param_from_command_line == 0 )
    *param_from_command_line = -3;
  //
  // otherwise, first element will be treated as the data source
  // (sample list, EDF or text file) 
  //

  if ( cmdline == NOPROC )
    cmd_t::input = argv[1];

  //
  // other args should be in form
  //
  //   @param-file
  //   key=value
  //   a single number or range (n, n-m) or slice (n/m)
  //   sig=S1,S2,...  (e.g. special variable)
  //   v1=N2          (e.g. standard project-level variable)
  //   --flag  ( added minus fist '-' to globals::param ), e.g. --fs, --labels
  
  //   -o  output db
  //   -a  output db  { as above, except append } 
  //   -t  output dir { text-table outputs }
  //   -s  { rest of line is script }


  //
  // process each arg
  //

  int specified = 0;
  
  for (int i=2;i<argc;i++)
    {
      
      // if we've had an --options command (which sets 'param_from_command_line')
      // then ignore any options at or past this value, i.e. as they are specific
      // for the command line tool
      
      if ( *param_from_command_line > 0 && i >= *param_from_command_line )
	continue;
      
      // parse for a key=value form
      
      std::vector<std::string> tok = 
	Helper::quoted_parse( argv[i] , "=" );
	  
      const bool is_key_value = tok.size() == 2;
      if (!is_key_value && Helper::iequals(std::string(argv[i]).substr(0, 8), "workers="))
        throw std::runtime_error("workers must be a positive integer");
      
      // if so, parse to see if it is a special variale
      // and make any settings changes;  this also
      // saves this as a standard project-level variable
      
      if ( is_key_value )
	{
	  cmd_t::parse_special( Helper::iequals(tok[0], "workers") ? "workers" : tok[0], tok[1], false );
	  continue;
	}
      
	  
      // otherwise, see if this is a cmdline flag (e.g. -s, -o etc or
      // an @include file)

      // -o : specify database for output
	  
      if (Helper::iequals(tok[0], "-d")) {
#ifdef HAS_DUCKDB
        if (i + 1 >= argc || !*argv[i+1] || argv[i+1][0] == '-')
          Helper::halt("expecting a DuckDB filename after -d");
        if (duckdb_output || !cmd_t::stout_file.empty() || cmd_t::plaintext_mode)
          Helper::halt("specify a single output mode: one of -o, -a, -d or -t");
        duckdb_output = true;
        cmd_t::stout_file = argv[++i];
        continue;
#else
        Helper::halt("-d requires DuckDB support, which was not compiled in (rebuild Luna with DUCKDB=1)");
#endif
      }
      if (Helper::iequals(tok[0], "--sqlite")) {
        sqlite_output = true;
        continue;
      }
#ifdef HAS_DUCKDB
      if (Helper::iequals(tok[0], "--append")) {
        duckdb_append = true;
        continue;
      }
      if (duckdb_output && is_output_option(tok[0]))
        Helper::halt("specify a single output mode: one of -o, -a, -d or -t");
#endif
      if ( Helper::iequals( tok[0] , "-o" ) || Helper::iequals( tok[0] , "-a" ) )
	{
	  // next arg will be DB
	  if ( i + 1 >= argc )
	    Helper::halt( "expecting database name after -o/a" );
	  if ( ! cmd_t::stout_file.empty() || cmd_t::plaintext_mode )
	    Helper::halt( "specify a single output mode: one of -o, -a, -d or -t" );
	  cmd_t::stout_file = argv[ ++i ];
	  if ( Helper::iequals( tok[0] , "-a" ) ) cmd_t::append_stout_file = true;
	  continue;
	}
      

      // -t : specify database for output
      
      if ( Helper::iequals( tok[0] , "-t" ) )
	{
	  // next arg will be root (folder) for plain-text
	  if ( i + 1 >= argc )
	    Helper::halt( "expecting database name after -t" );
	  if ( ! cmd_t::stout_file.empty() || cmd_t::plaintext_mode )
	    Helper::halt( "specify a single output mode: one of -o, -a, -d or -t" );
	  cmd_t::plaintext_root = argv[ ++i ];
	  cmd_t::plaintext_mode = true;
	  continue;
	}
      
      // -s : luna-script from command line
      
      if ( Helper::iequals( tok[0] , "-s" ) )
	{
	  if ( cmdline != NOPROC )
	    Helper::halt( "cannot specify -s with a special command-line function" );
	  
	  // rest of args will be cmd script: add it here, then we're done
	  for (int j=i+1;j<argc;j++)
	    cmd_t::add_cmdline_cmd( argv[j] );

	  return NOPROC;
	}
      
      // other special variable? e.g. --fs=200
      
      if ( argv[i][0] == '-' )
	{
	  std::string f = argv[i];	      
	  globals::param.add( f.substr(1) );
	  continue;
	}
      
      
      // @param file
      
      if ( argv[i][0] == '@' )
	{
	  include_param_file( argv[i] );
	  continue;
	}
      

      //
      // by this point, we're now expecting either an ID, a
      // numeric code (or two) or an n/m slice, i.e. args to
      // slice a sample list;  therefore, if we have a special
      // command, we can skip this and continue to the next args
      //

      if ( cmdline != NOPROC ) continue;

      //
      // otherwise, determine if we're subsetting the sample-list
      //
      
      int x;
      std::string term( argv[i] );
      const bool is_number = Helper::str2int( term , &x );
      
      // an n/m 'slice' of the sample list? 
      const bool nm_slice = term.find( "/" ) != std::string::npos; 
      
      // an string ID? 
      if ( ! ( nm_slice || is_number ) )
	{
	  // add to the ID list
	  globals::sample_list_ids.insert( term );
	  
	  // either way, we're now done selecting n m values
	  specified = 2;
	  
	  continue;
	}
      	  
      // n/m slice? 
      
      if ( nm_slice ) 
	{		  
	  
	  // set slice mode to fix globals::sample_list_min
	  // and globals::sample_list_max		  
	  
	  std::vector<std::string> tok = Helper::parse( term , "/" );
	  if ( tok.size() != 2 )
	    Helper::halt( "expecting n/m format ID specification (found: " + term + "): use id= if the ID contains '/'" );
	  
	  int n = 0 , m = 0;
	  if ( ! Helper::str2int( tok[0] , &n ) )
	    Helper::halt( "expecting integer n/m format for sample specification, but found: " + term );
	  if ( ! Helper::str2int( tok[1] , &m ) )
	    Helper::halt( "expecting integer n/m format for sample specification, but found: " + term );
	  if ( n < 1 || m < 1 || n > m )
	    Helper::halt( "expecting integer n/m format for sample specification, n & m >= 1 and n <= m, but found: " + term );
	  
	  int s1 = 0, s2 = 0;
	  bool okay = Helper::sl_slicer( cmd_t::input , n , m , &s1, &s2 );
	  if ( ! okay ) Helper::halt( "problem setting n/m sample slice" );
	  globals::sample_list_min = s1;
	  globals::sample_list_max = s2;
	  
	  // we're now done selecting
	  specified = 2;
	  
	  continue;
	}
      

      // at this point, should only be left w/ a numeric (int) value
      // we'll test nonetheless

      if ( is_number ) 
	{
	  
	  // first or second value?
	  if ( specified == 0 )
	    {
	      globals::sample_list_min = globals::sample_list_max = x;
	      ++specified;
	    }
	  else if ( specified == 1 )
	    {
	      globals::sample_list_max = x;
	      ++specified;
	    }
	  else
	    Helper::halt( "cannot parse command line: more than two sample lines specified" );	  
	}

      
    } // process next arg

  
  //
  // check any final sample list selections
  //

  if ( globals::sample_list_max < globals::sample_list_min )
    {
      int x = globals::sample_list_max;
      globals::sample_list_max = globals::sample_list_min;
      globals::sample_list_min = x;
    }
  
  if ( globals::sample_list_min < 0 )
    globals::sample_list_min = -1;
  
  if ( globals::sample_list_max < 0 )
    globals::sample_list_max = -1;

  // let caller know if we're expecting a special command-line call
  
  return cmdline;
      
}


//
// include a @param file
//

void include_param_file( const std::string & paramfile )
{

  // parse as a normal line: i.e. two tab-delim cols
  // alternatively, allow space/equals delimiters
  std::string delim = "\t";
  if ( globals::allow_space_param ) delim += " ";
  if ( globals::allow_equals_param ) delim += "=";
  
  bool parse_line = true;

  std::string last_grp = "";
  
  // allow missing parameter file "." i.e. to make scripting 
  // easier for LSF submission script that need to pass this 
  
  if ( paramfile.size() > 1 && paramfile != "@." ) 
    {
		  
      // expand() expands out any ~/ notation to full path
      const std::string filename = Helper::expand( paramfile.substr(1).c_str() );
      if ( ! Helper::fileExists( filename ) ) Helper::halt( "could not open " + filename );
		  
      std::ifstream INC = LunaIO::open_ifstream( filename , std::ios::in );
      if ( INC.bad() ) Helper::halt("could not open file: " + filename );
      while ( ! INC.eof() )
	{
	  
	  std::string line;
	  
	  Helper::safe_getline( INC , line );	  
	  if ( INC.eof() || line == "" ) continue;
		      
	  // skip % comments
	  if ( line[0] == '%' ) continue;
	  
	  // is this an include/exclude section
	  // +group  include only if matches group, otherwise skip
	  // -group  exclude if matches group, otherwise parse
	  
	  if ( line[0] == '+' || line[0] == '-' )
	    {
	      const std::string grp = line.substr(1);
	      
	      if ( grp == "" ) continue;
	      
	      if ( last_grp == "" ) last_grp = line;
	      else if ( last_grp != line )
		Helper::halt( "cannot nest +group/-group lines: found " + line + " while still inside " + last_grp );
	      else last_grp = "";
	      
	      bool has_grp =
		cmd_t::vars.find( grp ) != cmd_t::vars.end() ?
		Helper::yesno( cmd_t::vars[ grp ] ) : false ;
	      
	      if ( line[0] == '-' &&   has_grp ) parse_line = ! parse_line;
	      if ( line[0] == '+' && ! has_grp ) parse_line = ! parse_line;
	      
	      // skip to next line now
	      continue;
	    }
	  else
	    {
	      // if not a control line +grp or -grp, and if we are not parsing, then skip
	      if ( ! parse_line ) continue;
	    }
	  
		      
	  
	  std::vector<std::string> tok = Helper::quoted_parse( line , delim );

	  if ( tok.size() != 2 )
	    Helper::halt("badly formatted line parameter file line ( # cols != 2 ) in " + filename
			 + "\n" + line
			 + "\n - see param-spaces and param-equals option possibly, which are set to T by default" 
			 );
	  
	  cmd_t::parse_special( Helper::iequals(tok[0], "workers") ? "workers" : tok[0], tok[1], false );
	  
	}
      
      INC.close();
    }
  
}


//
// execute special command line functions, then quit
//


void exec_cmdline_procs( cmdline_proc_t & cmdline , int argc , char ** argv, int param_from_command_line )
{

  if ( cmdline == NOPROC ) return;

  // HDSTATS-PC level 2: fit a reference PCA from concatenated, level-1
  // HDSTATS feature lines. Projection itself is performed by HDSTATS pc-proj.
  if ( cmdline == PROC_HDSTATS_PC )
    {
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();
      writer.id( ".", "." );
      writer.cmd( "HDSTATS-PC", 1, "" );
      writer.level( "HDSTATS-PC", "_HDSTATS-PC" );
      hdstats_pc::fit( param );
      writer.unlevel( "_HDSTATS-PC" );
      writer.commit();
      return;
    }

  if ( cmdline == PROC_HDSTATS_PC_DESC )
    {
      param_t param;
      if ( param_from_command_line == -3 )
        {
          // parse_cmdline() has already handled Luna-global options.  Keep
          // only direct parameters for this stdout-only utility.
          for ( int i = 2; i < argc; ++i )
            {
              const std::string arg = argv[i];
              if ( is_output_option(arg) )
                { ++i; continue; }
              if ( !arg.empty() && ( arg[0] == '@' ||
                                     ( arg.size() > 1 && arg[0] == '-' && arg[1] == '-' ) ) )
                continue;
              param.parse( arg );
            }
        }
      else
        build_param( &param, argc, argv, param_from_command_line );
      const std::string model = param.requires( "model" );
      const double min_loading = param.has( "min-loading" ) ? param.requires_dbl( "min-loading" ) : 0.10;
      hdstats_pc::describe( model, std::cout, min_loading );
      return;
    }

  if ( cmdline == PROC_HDSTATS_DESC )
    {
      param_t param;
      if ( param_from_command_line == -3 )
        {
          for ( int i = 2; i < argc; ++i )
            {
              const std::string arg = argv[i];
              if ( is_output_option(arg) ) { ++i; continue; }
              if ( !arg.empty() && ( arg[0] == '@' || ( arg.size() > 1 && arg[0] == '-' && arg[1] == '-' ) ) ) continue;
              param.parse( arg );
            }
        }
      else build_param( &param, argc, argv, param_from_command_line );
      const std::string model = param.requires( "model" );
      const std::string descriptor = param.has( "desc" ) ? Helper::expand( param.value( "desc" ) ) : "";
      const double min_loading = param.has( "min-loading" ) ? param.requires_dbl( "min-loading" ) : 0.10;
      hdstats_pc::describe( Helper::expand(model), std::cout, min_loading, descriptor );
      return;
    }

  // HYPNO-PC level 2: fit a reference PCA from conventional HYPNO feature
  // lines.  Its format and output namespace are intentionally independent
  // of HDSTATS-PC.
  if ( cmdline == PROC_HYPNO_PC )
    {
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();
      writer.id( ".", "." );
      writer.cmd( "HYPNO-PC", 1, "" );
      // The underscore-prefixed factor is internal and suppressed by the
      // writer; the user-facing command/table label remains HYPNO-PC.
      writer.level( "HYPNO-PC", "_HYPNO-PC" );
      hypno_pc::fit( param );
      writer.unlevel( "_HYPNO-PC" );
      writer.commit();
      return;
    }
  
  //
  // PSC (or NMF)
  //
  
  if ( cmdline == PROC_PSC || cmdline == PROC_NMF )
    {
      if ( cmdline == PROC_PSC && cmdline == PROC_NMF )
	Helper::halt( "cannot specify both --psc and --nmf" );
      
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );            
      writer.begin();      
      // writer.id( "." , "." );
      const std::string clab = cmdline == PROC_PSC ? "PSC" : "NMF" ;       
      writer.cmd( clab , 1 , "" );
      writer.level( clab, "_" + clab );

      // PSC , or NMF mode:
      psc_t psc;
      psc.construct( param , cmdline == PROC_NMF );
    
      writer.unlevel( "_" + clab );
      writer.commit();
      return;
    }


  //
  // GPA
  //

  if ( cmdline == PROC_GPA_PREP || cmdline == PROC_GPA_RUN )
    {
      if ( cmdline == PROC_GPA_PREP && cmdline == PROC_GPA_RUN )
	Helper::halt( "cannot specify both --prep-gpa and --gpa" );
      
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );            
      writer.begin();
      writer.id( "." , "." );
      writer.cmd( "GPA" , 1 , "" );
      writer.level( "GPA", "_GPA" );
      
      // run GPA (prep or run)
      gpa_t gpa( param , cmdline == PROC_GPA_PREP ); 
      
      writer.unlevel( "_GPA" );
      writer.commit();
      return;
    }

  //
  // GED group (standalone: no EDF loop needed)
  //

  if ( cmdline == PROC_GED_GROUP )
    {
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();
      writer.id( "." , "." );
      writer.cmd( "GED" , 1 , "" );
      writer.level( "GED" , "_GED" );
      ged_group_t::run_group( param );
      writer.unlevel( "_GED" );
      writer.commit();
      return;
    }

  //
  // POPS
  //

  if ( cmdline == PROC_POPS )
    {
#ifdef HAS_LGBM
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();
      writer.id( "." , "." );
      writer.cmd( "POPS" , 1 , "" );
      writer.level( "POPS", "_POPS" );

      pops_t pops( param );
      pops.make_level2_library( param );      

      writer.unlevel( "_POPS" );
      writer.commit();
#else
      Helper::halt( "LGBM support not compiled in" );
#endif
      return;
    }

  //
  // POPS EVAL STAGES
  //

  if ( cmdline == PROC_EVAL_STAGES ) 
    {
#ifdef HAS_LGBM
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();
      writer.id( "." , "." );
      writer.cmd( "EVAL-STAGES" , 1 , "" );
      writer.level( "EVAL-STAGES", "_EVAL-STAGES" );

      pops_indiv_t indiv( param , param.requires( "file" ) , param.value( "file2" ) );
      
      writer.unlevel( "_EVAL-STAGES" );
      writer.commit();
#else
      Helper::halt( "LGBM support not compiled in" );
#endif

      return;
    }


  //
  // Make es-priors (as a standalone function)
  //
  
  if ( cmdline == PROC_POPS_ESPRIORS )
    {
#ifdef HAS_LGBM
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();
      writer.id( "." , "." );
      writer.cmd( "POPS" , 1 , "" );
      writer.level( "POPS", "_POPS" );

      pops_t pops( param );
      pops.make_espriors( param );

      writer.unlevel( "_POPS" );
      writer.commit();
#else
      Helper::halt( "LGBM support not compiled in" );
#endif
      return;
    }

  //
  // POPS posterior calibration (destrat +POPS -r E export)
  //

  if ( cmdline == PROC_POPS_CALIBRATION )
    {
      param_t param;
      if ( param_from_command_line == -2 )
        {
          // The normal parse_cmdline() pass has already handled Luna-global
          // options.  Pass only calibration arguments to this utility.
          for (int i = 2; i < argc; ++i)
            {
              const std::string arg = argv[i];
              if ( is_output_option(arg) )
                { ++i; continue; }
              if ( !arg.empty() && ( arg[0] == '@' ||
                                     ( arg.size() > 1 && arg[0] == '-' && arg[1] == '-' ) ) )
                continue;
              param.parse( arg );
            }
        }
      else
        build_param( &param, argc, argv, param_from_command_line );
      writer.begin();
      writer.id( ".", "." );
      writer.cmd( "CALIBRATION", 1, "" );
      writer.level( "CALIBRATION", "_CALIBRATION" );
      pops_calibration::run( param );
      writer.unlevel( "_CALIBRATION" );
      writer.commit();
      return;
    }

  //
  // DPP model training (--dpp-fit)
  //

  if ( cmdline == PROC_DPP_FIT )
    {
#ifdef HAS_LGBM
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();
      writer.id( "." , "." );
      writer.cmd( "DPP-FIT" , 1 , "" );
      writer.level( "DPP-FIT", "_DPP-FIT" );

      dpp_fit_t fit( param );
      fit.fit();

      writer.unlevel( "_DPP-FIT" );
      writer.commit();
#else
      Helper::halt( "LGBM support not compiled in" );
#endif
      return;
    }

  
  //
  // Simple LGBM wrapper
  //

  if ( cmdline == PROC_LGBM )
    {
#ifdef HAS_LGBM
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();
      writer.id( "." , "." );
      writer.cmd( "LGBM" , 1 , "" );
      writer.level( "LGBM", "_LGBM" );

      lgbm_cli_wrapper( param );      

      writer.unlevel( "_LGBM" );
      writer.commit();
#else
      Helper::halt( "LGBM support not compiled in" );
#endif
      return;
    }
  

  //
  // LGBM-based ASSOC
  //

  if ( cmdline == PROC_ASSOC )
    {
#ifdef HAS_LGBM
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
            
      writer.begin();
      writer.id( "." , "." );
      writer.cmd( "ASSOC" , 1 , "" );
      writer.level( "ASSOC", "_ASSOC" );

      assoc_t assoc( param );

      writer.unlevel( "_ASSOC" );
      writer.commit();
#else
      Helper::halt( "LGBM support not compiled in" );
#endif
      return;
    }


  //
  // LGBM-based MASSOC (i.e. TLOCK-based)
  //
  
  if ( cmdline == PROC_MASSOC )
    {
#ifdef HAS_LGBM
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();
      writer.id( "." , "." );
      writer.cmd( "MASSOC" , 1 , "" );
      writer.level( "MASSOC", "_MASSOC" );

      massoc_t massoc( param );

      writer.unlevel( "_MASSOC" );
      writer.commit();
#else
      Helper::halt( "LGBM support not compiled in" );
#endif
      return;
    }

  //
  // Basic FFT on stdin signal
  //

  if ( cmdline == PROC_FFT )
    {
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();      
      writer.id( "." , "." );
      writer.cmd( "FFT" , 1 , "" );
      writer.level( "FFT", "_FFT" );      

      dsptools::cmdline_fft( param );

      writer.unlevel( "_FFT" );
      writer.commit();
      return;
    }


  //
  // --validate sample list
  //

  if ( cmdline == PROC_VALIDATE )
    {
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );      
      writer.begin();
      writer.id( "." , "." );
      writer.cmd( "VALIDATE" , 1 , "" );
      writer.level( "VALIDATE", "_VALIDATE" );

      Helper::validate_slist( param );

      writer.unlevel( "_VALIDATE" );
      writer.commit();
      return;
    }


  //
  // --waveforms
  //

  if ( cmdline == PROC_WAVEFORM_SUMMARY )
    {
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();
      writer.id( "." , "." );
      writer.cmd( "WAVEFORMS" , 1 , "" );
      writer.level( "WAVEFORMS", "_WAVEFORMS" );

      dsptools::waveform_summary( param );

      writer.unlevel( "_WAVEFORMS" );
      writer.commit();
      return;
    }

  
  //
  // OVERLAP enrichment (multi-sample case)
  //

  if ( cmdline == PROC_OVERLAP )
    {
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );      
      writer.begin();      
      writer.id( "." , "." );
      writer.cmd( "OVERLAP" , 1 , "" );
      writer.level( "OVERLAP", "_OVERLAP" );      

      annotate_t annotate( param );

      writer.unlevel( "_OVERLAP" );
      writer.commit();
      return;
    }

  //
  // Otsu thresholding
  //

  if ( cmdline == PROC_OTSU )
    {
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );      
      writer.begin();      
      writer.id( "." , "." );
      writer.cmd( "OTSU" , 1 , "" );
      writer.level( "OTSU", "_OTSU" );      

      dsptools::cmdline_otsu( param );

      writer.unlevel( "_OTSU" );
      writer.commit();
      return;
    }

  //
  // Cluster permitation test (CPT)
  //

  if ( cmdline == PROC_CPERM_TEST )
    {      
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();      
      writer.id( "." , "." );
      writer.cmd( "CPT" , 1 , "" );
      writer.level( "CPT", "_CPT" );      

      cpt_wrapper( param );

      writer.unlevel( "_CPT" );
      writer.commit();
      return;
    }



  //
  // KMER analysis
  //

  if ( cmdline == PROC_MS_KMER )
    {
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );            
      writer.begin();     
      writer.id( "." , "." );      
      writer.cmd( "KMER" , 1 , "" );
      writer.level( "KMER", "_KMER" );

      dsptools::ms_kmer_wrapper( param );
      
      writer.unlevel( "_KMER" );
      writer.commit();
      return;
    }
  

  //
  // MS map label
  //
  
  if ( cmdline == PROC_MS_LABEL_MAPS )
    {
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );
      writer.begin();      
      writer.id( "." , "." );      
      writer.cmd( "LABEL-MAPS" , 1 , "" );
      writer.level( "LABEL-MAPS", "_LABEL-MAPS" );

      dsptools::ms_label_maps( param );
      
      writer.unlevel( "_LABEL-MAPS" );
      writer.commit();
      return;
    }



  //
  // MS correl maps
  //

  if ( cmdline == PROC_MS_CORR_MAPS )
    {
      param_t param;      
      build_param( &param, argc, argv, param_from_command_line );      
      writer.begin();      
      writer.id( "." , "." );      
      writer.cmd( "CORREL-MAPS" , 1 , "" );
      writer.level( "CORREL-MAPS", "_CORREL-MAPS" );

      dsptools::ms_correl_maps( param );
                  
      writer.unlevel( "_CORREL-MAPS" );
      writer.commit();
      return;
    }


  //
  // MS compare maps
  //

  if ( cmdline == PROC_MS_CMP_MAPS )
    {
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );      
      writer.begin();      
      writer.id( "." , "." );      
      writer.cmd( "CMP-MAPS" , 1 , "" );
      writer.level( "CMP-MAPS", "_CMP-MAPS" );

      dsptools::ms_cmp_maps( param );
	      
      writer.unlevel( "_CMP-MAPS" );
      writer.commit();
      return;
    }



  //
  // FIR design
  //

  if ( cmdline == PROC_FIR_DESIGN || cmdline == PROC_FILTER_DESIGN )
    {

      const std::string design_label = cmdline == PROC_FILTER_DESIGN ? "FILTER-DESIGN" : "FIR-DESIGN";

      writer.begin();      
      writer.id( "." , "." );      
      writer.cmd( design_label , 1 , "" );
      writer.level( design_label , "_" + design_label );
      
      // expects input from std::cin
      proc_filter_design_cmdline();
      
      writer.unlevel( "_" + design_label );
      writer.commit();
      return;
    }


  if ( cmdline == PROC_CWT_DESIGN )
    {
      writer.begin();      
      writer.id( "." , "." );
      writer.cmd( "CWT-DESIGN" , 1 , "" );
      writer.level( "CWT-DESIGN", "_CWT-DESIGN" );

      // expects input from std::cin
      proc_cwt_design_cmdline();

      writer.commit();
      return;

    }

  


  
  
  // --eval
  
  if ( cmdline == PROC_EVAL )
    {
      global.api();
      proc_eval_tester( false ); 
      return;
    }
  

  // --eval-verbose
  
  if ( cmdline == PROC_EVAL_VERBOSE )
    {
      // as above, but w/ verbose output
      global.api();
      proc_eval_tester( true ); 
      return;
    }


  // --pdc (PDC helper)
  
  if ( cmdline == PROC_PDC )
    {
      param_t param;      
      build_param_from_stdin( &param );      
      writer.nodb();
      writer.begin();      
      writer.id( "." , "." );
      pdc_t pdc;
      pdc.external( param );
      writer.commit();
      return;
    }
    

  // --xml / --xml2 (dump an XML file)
  
  if ( argc == 3 && ( cmdline == PROC_XML1 || cmdline == PROC_XML2 ) )
    {
      global.api();
      annot_t::dumpxml( argv[2] , cmdline == PROC_XML2 );
      return;
    }

  
  // --build: construct a project list
  
  if ( argc >=2 && cmdline == PROC_BUILD )
    {
      global.api();
      std::vector<std::string> tok;
      for (int i=2;i<argc;i++)
	tok.push_back( argv[i] );
      Helper::build_sample_list( tok );
      return;
    }

   
  // --repath: change paths for a sample list
  
  if ( argc >=2 && cmdline == PROC_REPATH )
    {
      global.api();
      std::vector<std::string> tok;
      for (int i=2;i<argc;i++)
	tok.push_back( argv[i] );
      Helper::repath_SL( tok );
      return;
    }


  // --merge: merge EDFs (rbind) 

  if ( argc >=2 && cmdline == PROC_MERGE )
    {      
      std::vector<std::string> tok;
      for (int i=2;i<argc;i++)
	tok.push_back( argv[i] );
      Helper::merge_EDFs( tok );
      return;
    }

  
  //
  // --bind: merge EDFs (cbind)
  //

  if ( argc >=2 && cmdline == PROC_BIND )
    {      
      std::vector<std::string> tok;
      for (int i=2;i<argc;i++)
	tok.push_back( argv[i] );
      Helper::bind_EDFs( tok );
      return;
    }

  // --pdlib

  if ( argc == 2 && cmdline == PROC_PDLIB )
    {
      param_t param;
      build_param( &param, argc, argv, param_from_command_line );      
      writer.nodb();
      writer.begin();      
      writer.id( "." , "." );
      pdc_t::construct_pdlib( param );
      writer.commit();
      return;
    }

  
}


namespace {

std::string lc( const std::string & s )
{
  std::string r = s;
  std::transform( r.begin() , r.end() , r.begin() ,
		  []( unsigned char c ) { return std::tolower( c ); } );
  return r;
}

bool contains_ci( const std::string & s , const std::string & q )
{
  return lc( s ).find( lc( q ) ) != std::string::npos;
}

void show_options()
{
  const std::string title = "options : Global options (special variables)";
  std::cout << "\n" << title << "\n" << std::string( title.size() , '-' ) << "\n\n"
	    << "Set as option=value on the command line (before -s) or in an @parameter-file.\n"
	    << "A value is always needed, e.g. loc-path=T : a word by itself is taken as an ID.\n"
	    << "For true/false options, use T, Y or 1 versus F, N or 0 (or true/false, yes/no; any case).\n"
	    << "Lists are comma-delimited.\n\n"
	    << globals::optdefs().help();
}

int gcd_int( int a , int b )
{
  a = std::abs( a );
  b = std::abs( b );
  while ( b != 0 )
    {
      const int t = a % b;
      a = b;
      b = t;
    }
  return a == 0 ? 1 : a;
}

int parse_ascii_fs_arg( const std::string & raw )
{
  int fs = 0;
  if ( raw.find( '/' ) == std::string::npos )
    {
      if ( Helper::str2int( raw , &fs ) ) return fs;
      Helper::halt( "--fs requires an integer or rational value (e.g. 200, -15, 1/15, 4/60), but found: " + raw );
    }

  std::vector<std::string> tok = Helper::quoted_parse( raw , "/" );
  if ( tok.size() != 2 )
    Helper::halt( "--fs requires an integer or rational value (e.g. 200, -15, 1/15, 4/60), but found: " + raw );

  int num = 0;
  int den = 0;

  if ( ! Helper::str2int( tok[0] , &num ) || ! Helper::str2int( tok[1] , &den ) )
    Helper::halt( "--fs requires an integer or rational value (e.g. 200, -15, 1/15, 4/60), but found: " + raw );

  if ( num <= 0 || den <= 0 )
    Helper::halt( "--fs rational values must have positive numerator and denominator" );

  const int g = gcd_int( num , den );
  num /= g;
  den /= g;

  if ( num >= den )
    {
      if ( num % den != 0 )
	Helper::halt( "--fs=" + raw + " implies a non-integer sampling rate > 1 Hz, which is not supported by this loader" );
      return num / den;
    }

  if ( den % num != 0 )
    Helper::halt( "--fs=" + raw + " implies a sub-1 Hz rate that is not an exact 1/N Hz interval, which is not supported by this loader" );

  return -( den / num );
}

}


  
//
// misc helper: EVAL expresions
//

void proc_eval_tester( const bool verbose )
{

  // read a single line
  std::string expr;
  Helper::safe_getline( std::cin , expr );

  std::map<std::string,annot_map_t> inputs;

  instance_t out;
  
  Eval tok( expr );

  tok.bind( inputs , &out );
  
  const bool is_valid = tok.evaluate( verbose );

  // bool-castability is reported for information only; it no longer gates
  // validity, so float/decimal results (e.g. 1/2 -> 0.5) still count valid
  bool retval = false;
  const bool has_bool = tok.value( retval );

  std::cout << "parsed as a valid expression : " << ( is_valid ? "yes" : "no" ) << "\n";
  if ( tok.errmsg() != "" )
    std::cout << "error detail                : " << Helper::rtrim( tok.errmsg() ) << "\n";
  std::cout << "return value                 : " << tok.result() << "\n";
  std::cout << "return value (as T/F)        : " << ( has_bool ? ( retval ? "true" : "false" ) : "n/a (non-boolean)" ) << "\n";
  std::cout << "assigned meta-data           : " << out.print() << "\n";  
  std::exit(1);

}
