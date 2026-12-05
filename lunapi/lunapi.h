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

#ifndef __LUNAPI_H__
#define __LUNAPI_H__

#include "luna.h"
#include "lunapi/rtables.h"
#include "lunapi/waveforms.h"
#include "stats/Eigen/Dense"
#include <variant>
#include <optional>
#include <memory>

// if providing pybind11 headers, allow for ctrl-C to be
// handled when looping over eval/proc() commands
#ifdef HAS_LUNAPI
#include "pybind11/pybind11.h"
namespace py = pybind11;
#endif

struct segsrv_t;

typedef std::tuple<std::vector<std::string>,Eigen::MatrixXd> ldat_t;
typedef std::tuple<std::vector<std::string>,std::vector<Eigen::MatrixXd> > ldats_t;

typedef std::vector<std::tuple<uint64_t,uint64_t> > lint_t;
typedef std::vector<std::tuple<std::string,double,double> > lannot_t;
typedef std::vector<std::tuple<std::string,std::string,std::string,std::string,double,double> > lannot_full_t;

typedef std::variant<std::monostate, double , int , std::string, std::vector<double>, std::vector<int>, std::vector<std::string> > datum_t;
typedef std::vector<std::tuple<std::string,std::string,std::set<std::string> > > slist_t;

struct lunapi_inst_t;
typedef std::shared_ptr<lunapi_inst_t> lunapi_inst_ptr;

struct lunapi_t {

public:
  
  lunapi_t( const lunapi_t & obs ) = delete ;
  
  static lunapi_t * inaugurate()
  {
    if ( p_instance == NULL )
      {
	p_instance = new lunapi_t();
	p_instance->init();
	//std::cout << "initiated a new lunapi_t engine (" << globals::version << " " << globals::date << ")\n";	
      }	
    return p_instance;
  }

  static void retire()
  {
    if ( p_instance != NULL )
      {
	//std::cout << "retiring lunapi_t\n";
	delete p_instance;
	p_instance = NULL;
      }
  }

  static std::string version()
  {
    return globals::version + " (" + globals::date + ")";
  }
  
  
private:

  static lunapi_t * p_instance;
  
  lunapi_t() { } 

  // set up Luna library
  void init();
  
  // after importing a db
  rtables_t rtables;

public:

  //
  // Access store (e.g. after eval() or import_db()
  //

  std::vector<std::string> commands() const
  { return rtables.commands(); } 
    
  std::vector<std::pair<std::string,std::string> > strata() const
  { return rtables.list(); } 

  rtable_t table( const std::string & cmd , const std::string & faclvl ) const;

  std::vector<std::string> variables( const std::string & cmd , const std::string & faclvl ) const;
  
  rtable_return_t results( const std::string & cmd , const std::string & faclvl ) const;

  rtables_return_t results() const;

  void inject_table( const std::string & cmd , const std::string & strata , const rtable_t & t )
  { rtables.tables[cmd][strata] = t; }

  void output_attach( const std::string & path );
  // Explicit format; original entry points retain their SQLite behavior.
  void output_attach_format( const std::string & path, const std::string & format );
  static bool has_duckdb();
  static std::string duckdb_version();

  // One selected native result table (BL or sorted underscore-separated factors).
  // T intervals use the existing API's T1/T2 columns, in native time-points.
  // No column pivots; variables/IDs empty means all (variables with no values
  // in the selection are then left out). Numeric precision is retained. Rows
  // are in stored order unless sort (by ID, then factors).
  void export_parquet( const std::string & database, const std::string & path,
                       const std::string & command, const std::string & strata,
                       const std::set<std::string> & variables = {},
                       const std::set<std::string> & ids = {},
                       bool sort = false );
  void output_plaintext( const std::string & path );
  void output_close();

  // Write a set of return tables using the native Luna database writer.
  void write_db( const std::string & path,
                 const std::string & id,
                 const std::string & file,
                 const rtables_return_t & tables );
  void write_db_format( const std::string & path, const std::string & id,
                        const std::string & file, const rtables_return_t & tables,
                        const std::string & format );

  //
  // Import/read helper functions
  //

  static std::string cmdfile( const std::string & );

  int includefile( const std::string & );
  
  std::vector<std::string> import_db( const std::string & filename );

  std::vector<std::string> import_db( const std::string & filename , const std::set<std::string> & ids );

  std::vector<std::vector<std::string> > aliases() const;
  
  //
  // Sample list functions
  //
  
  int read_sample_list( const std::string & file );

  int set_sample_list( const std::vector<std::vector<std::string> > & );
  
  int build_sample_list( const std::vector<std::string> & toks );

  std::vector<std::tuple<std::string,std::string,bool> > validate_sample_list();
  
  slist_t sample_list() const;
  
  void insert_inst( const std::string & id ,
		    const std::string & edf ,
		    const std::set<std::string> & annots );
  
  int nobs() const;
  
  void clear();

  // generators for new instance types: will always return something (even if no attached EDF/annots)
  lunapi_inst_ptr inst( const std::string & id = "id1" ) const;
  lunapi_inst_ptr inst( const std::string & id , const int nr , const int ,
			const std::string & startdate = "01.01.00" ,
			const std::string & starttime = "00.00.00" ) const;
  lunapi_inst_ptr inst( const std::string & id , const std::string & edf ) const;
  lunapi_inst_ptr inst( const std::string & id , const std::string & edf , const std::string & annot ) const;
  lunapi_inst_ptr inst( const std::string & id , const std::string & edf , const std::set<std::string> & annots ) const;
  
  // from sample list - may return an empty type 
  std::optional<lunapi_inst_ptr> inst( const int i ) const;

  // working w/ the sample list
  std::optional<int> get_n( const std::string & ) const;
  std::optional<std::string> get_id( const int i ) const;
  std::string get_edf( const int i ) const;
  std::set<std::string> get_annot( const int i ) const;
  
  //
  // Environment variables
  //

  void silence( const bool b);

  bool is_silenced() const;
  
  // set 
  void var( const std::string & key , const std::string & value );
  
  // get
  std::variant<std::monostate,std::string> var( const std::string & key ) const;
  std::map<std::string,std::variant<std::monostate,std::string> > vars( const std::vector<std::string> & keys ) const;
  std::map<std::string,std::string> vars( ) const;
  
  // drop
  void dropvar( const std::string & key );
  void dropvars( const std::vector<std::string> & keys );
  void dropallvars();
  
  // includes resetting all prior attributes
  void re_init();
  
  void clear_ivars(); // clear all ivars for all indivs

  // reset (global) problem/empty flags
  void reset() const;

  // flush any log bufer
  void flush();

  // desc table
  std::vector<std::vector<std::string> > desc();


  
  //
  // Command evaluation
  //

  rtables_return_t eval( const std::string & );

  // Run --gpa-prep (prep_mode=true) or --gpa (prep_mode=false) without an EDF.
  // opts maps Luna parameter names to values; use "" as value for flag-only params.
  // Returns { rtables_return_t, stdout_capture } where stdout_capture holds any
  // tab-delimited manifest / dump output written to std::cout by the GPA code.
  std::pair<rtables_return_t, std::string>
    run_gpa( const std::map<std::string,std::string> & opts, bool prep_mode );

  // GPA matrix cache — populated after each non-prep run_gpa(); released on clear.
  // Returns (ids, x_vals, y_vals) for rows where both variables are non-NaN.
  bool gpa_has_cache() const { return _gpa_cache_valid; }
  void gpa_clear_cache();

  // Raw values for a pair of variables (rows where both are non-NaN).
  std::tuple<std::vector<std::string>,
             std::vector<double>,
             std::vector<double>>
    gpa_get_xy( const std::string & xvar, const std::string & yvar ) const;

  // Partial residuals: regress Z out of X and Y, return residuals.
  // Mirrors the Freedman-Lane Rz projection in linmod_t::run().
  std::tuple<std::vector<std::string>,
             std::vector<double>,
             std::vector<double>>
    gpa_get_xy_partial( const std::string & xvar,
                        const std::string & yvar,
                        const std::vector<std::string> & zvars ) const;

  // Read HDSTATS-PC model artifacts through Luna's native validated reader.
  // Both return normalized JSON; descriptor reads include the reviewed
  // semantics overlaid on the matching fitted model.
  std::string read_hdstats_pc_model( const std::string & model_file ) const;
  std::string read_hdstats_pc_descriptor( const std::string & model_file,
                                           const std::string & descriptor_file ) const;

  //
  // Command descriptions/helpers
  //

  static std::vector<std::string> fetch_doms( const bool all = true );
  static std::vector<std::string> fetch_cmds( const std::string & dom , const bool all = true );
  static std::vector<std::string> fetch_params( const std::string & cmd, const bool all = true );
  static std::vector<std::string> fetch_tbls( const std::string & cmd, const bool all = true );
  static std::vector<std::string> fetch_vars( const std::string & cmd, const std::string & tbl, const bool all = true );

  static std::string fetch_desc_dom( const std::string & dom );
  static std::string fetch_desc_cmd( const std::string & cmd );
  static std::string fetch_desc_param( const std::string & cmd, const std::string & param );
  static std::string fetch_desc_tbl( const std::string & cmd, const std::string & tbl );
  static std::string fetch_desc_var( const std::string & cmd, const std::string & tbl, const std::string & var );

  
private:

  std::map<std::string,std::string> edfs;
  std::map<std::string,std::set<std::string> > annots;
  std::map<int,std::string> n2id;
  std::map<std::string,int> id2n;

  // File-output mode state — persists across re_init() calls within a slice
  std::string _file_output_path;
  bool        _file_output_plaintext = false;

  // GPA matrix cache (populated after each non-prep run_gpa)
  bool                     _gpa_cache_valid = false;
  std::vector<std::string> _gpa_ids;
  std::vector<std::string> _gpa_vars;
  Eigen::MatrixXd          _gpa_X;

};


struct lunapi_inst_t {
    
  lunapi_inst_t( const lunapi_inst_t &) = delete;

  ~lunapi_inst_t() { }

  
  //
  // new instance (i.e. only from lunapi_t) w/ private ctor
  //

private:
  
lunapi_inst_t( const std::string & id ) : id(id) , edf( &annotations )
  {
    state = 0;
  }
  
public:

  friend lunapi_t;

  friend segsrv_t;
  friend struct luna_web_session_t;

  //
  // attach data 
  //

  bool attach_edf( const std::string & filename ,
		   const std::set<std::string>& annots = {} );
  
  bool attach_annot( const std::string & filename );

  bool attach_empty_edf( const std::set<std::string>& afiles );

  bool empty_edf( const std::string & id,
		  const int nr, const int rs,
		  const std::string & startdate ,
		  const std::string & starttime );

  
  //
  // drop/reset 
  //
  
  // reload an EDF
  void refresh();

  // re-populate channel-type variables (e.g. ${eeg}) without re-reading from disk
  void refresh_channel_vars();

  // drop an EDF, all annotations, etc
  void drop();
  
  void ivar( const std::string & key , const std::string & value ); 
  
  std::variant<std::monostate,std::string> ivar( const std::string & key ) const;

  std::map<std::string,std::variant<std::monostate,std::string> > ivars() const;

  // clear for this indiv
  void clear_ivar(); 

  // selected vars for this indiv
  void clear_selected_ivar( const std::set<std::string> & keys ); 
  
    
  //
  // insert signals, annotations
  //

  bool insert_signal( const std::string & label , const std::vector<double> & x , const int sr );

  bool update_signal( const std::string & label , const std::vector<double> & x );
  
  bool insert_annotation( const std::string & label , const std::vector<std::tuple<double,double> > & x , const bool durcol2 = false );
    

  //
  // basic reports
  //

  std::map<std::string,datum_t> status() const; 

  std::vector<std::string> channels();

  std::vector<bool> has_channels( const std::vector<std::string> & );
  
  std::vector<std::string> annots() const;

  std::vector<bool> has_annots( const std::vector<std::string> & );

  bool has_staging();
  
  std::vector<std::string> desc();
  
  //
  // data slices
  //
  
  lint_t epochs2intervals( const std::vector<int> & e );
  
  lint_t seconds2intervals( const std::vector<std::tuple<double,double> > & s );

  ldat_t  data( const std::vector<std::string> & chs , 
		const std::vector<std::string> & anns ,
		const bool time_track );
  
  ldat_t  slice( const lint_t & intervals , 
		 const std::vector<std::string> & chs ,
		 const std::vector<std::string> & anns ,
		 const bool time_track );
  
  ldats_t  slices( const lint_t & intervals , 
		   const std::vector<std::string> & chs ,
		   const std::vector<std::string> & anns ,
		   const bool time_track );
  
  //
  // pull annotations
  //

  lannot_t fetch_annots( const std::vector<std::string> & anns , const double interp = -1 ) const;

  lannot_full_t fetch_full_annots( const std::vector<std::string> & anns ,
                                   const bool add_keys = false ) const;

  waveform_extract_result_t extract_event_waveforms(
    const std::vector<std::string> & annots ,
    const std::vector<std::string> & chs ,
    const double pre_secs ,
    const double post_secs ,
    const std::string & align = "mid" ,
    const std::string & require = "full" ) const;

  waveform_extract_result_t compute_waveform_features(
    const waveform_extract_result_t & input ,
    const bool catch24 = false ,
    const bool basic_stats = true ) const;

  waveform_extract_result_t extract_event_waveforms_with_features(
    const std::vector<std::string> & annots ,
    const std::vector<std::string> & chs ,
    const double pre_secs ,
    const double post_secs ,
    const std::string & align = "mid" ,
    const std::string & require = "full" ,
    const bool catch24 = false ,
    const bool basic_stats = true ) const;

  
  //
  // Luna commands
  //
  
  std::string eval_dummy( const std::string & ); // for debug only

  std::string eval( const std::string & );
  std::string eval_project( const std::string & , retval_t * accumulator );
  std::string eval1( const std::string & , retval_t * accumulator );
  std::string eval_file( const std::string & );
  
  std::tuple<std::string,rtables_return_t > eval_return_data( const std::string & );
  

  //
  // last output
  //

  rtables_t rtables;

  std::vector<std::string> commands() const
  { return rtables.commands(); } 
    

  std::vector<std::pair<std::string,std::string> > strata() const
  { return rtables.list(); } 

  rtable_t table( const std::string & cmd , const std::string & faclvl ) const;

  std::vector<std::string> variables( const std::string & cmd , const std::string & faclvl ) const;
  
  rtable_return_t results( const std::string & cmd , const std::string & faclvl ) const; 

  rtables_return_t results() const;
  
  //
  // helpers
  //
    
  std::string get_id() const;

  std::string get_edf_file() const;

  std::string get_annot_files() const;

  annot_t * find_annot( const std::string & cls ) const;

  int get_state() const;

  double last_sec() const;

  double last_sec_original() const;
  
private:

  // 0 empty; +1 attached okay, -1 problem 
  int state;
  
  // store so we can perform a refresh() if requested
  std::string id;
  
  std::string edf_filename;

  std::set<std::string> annot_filenames;
  
  // actual data store
  annotation_set_t annotations;

  edf_t edf;
  
  // helper functions
  Eigen::MatrixXd matrix_internal( const lint_t & intervals ,				   
				   const signal_list_t & signals ,
				   const std::map<std::string,int> & atype ,
				   const bool time_track );

  bool proc_channots( const std::string & chstr ,
		      const std::string & anstr ,
		      std::vector<std::string> * channels ,
		      signal_list_t * signals , 
		      std::map<std::string,int> * atype );

  
  
};

#endif
