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

#include "edf.h"
#include "dense_sample_store.h"
#include "param.h"
#include "defs/defs.h"
#include "helper/helper.h"
#include "helper/logger.h"
#include "miscmath/miscmath.h"
#include "db/db.h"
#include "edfz/edfz.h"
#include "dsp/resample.h"
#include "dynamics/qdynam.h"

#include "slice.h"
#include "tal.h"
#include "clocs/clocs.h"
#include "timeline/timeline.h"

//#include <ftw.h>

#include <iostream>
#include <fstream>
#include <cstdlib>
#include <sstream>

extern writer_t writer;
extern logger_t logger;

// DEBUG-REPRO-BEGIN
static bool luna_re_debug_enabled()
{
  static int state = -1;
  if ( state == -1 )
    {
      const char * e = std::getenv( "LUNA_RE_DEBUG" );
      state = ( e != NULL && *e != '\0' && *e != '0' ) ? 1 : 0;
    }
  return state == 1;
}
// DEBUG-REPRO-END


edf_t::edf_t( annotation_set_t * a ) : timeline( this )
{    
  //std::cout << " in edf_t::edft_(), making a new one: " << this << "\n";    
  annotations = a;
  timeline.annotations = a;
  endian = determine_endian();    
  file = NULL;  // uncompressed
  edfz = NULL;  // indexed EDFZ
  edfz2 = NULL; // unindexed gzstream
  init();
} 

edf_t::~edf_t() 
{
  //std::cout <<" out ~edf_t::edft_()... " << id << "\t" << this << "\n";
  closeout_inputs();
}


void edf_t::enable_dense_sample_store( bool quantize_updates )
{
  if ( globals::read_digital_values )
    Helper::halt( "sample-store=dense currently requires physical samples" );
  if ( dense_samples ) return;
  if ( lsf_input )
    Helper::halt( "select sample-store=dense before attaching LSF input" );
  if ( ! file || edfz || edfz2 )
    Helper::halt( "sample-store=dense currently supports uncompressed EDF and LSF inputs" );
  dense_samples.reset( new dense_sample_store_t( *this ) );
  dense_quantize_updates = quantize_updates;
}

void edf_t::closeout_inputs()
{
  dense_samples.reset();
  //    std::cerr << " closing out\n";
  if ( file != NULL )
    fclose(file);
  file = NULL;
  
  if ( edfz != NULL )
    {
      edfz->close();
      delete edfz;
    }
  edfz = NULL;   

  if ( edfz2 != NULL )
    {
      edfz2->close();
      delete edfz2;
    }
  edfz2 = NULL;

  
  cached_EDF_timepoints.clear();
 
}
  
void edf_t::init()
{
  dense_samples.reset();
  if ( file != NULL ) 
    fclose(file);
  file = NULL;
  
  if ( edfz != NULL ) 
    {
      edfz->close();
      delete edfz;
    }
  edfz = NULL;
  
  if ( edfz2 != NULL ) 
    {
      edfz2->close();
      delete edfz2;
    }
  edfz2 = NULL;
  
  header.init();  
  lsf_input = false;

  // clear timeline (but reattach annot pointer)
  timeline = timeline_t( this );
  timeline.annotations = annotations;
  
  records.clear();    
  inp_signals_n.clear();
  has_edf_annots = false;
  cached_EDF_timepoints.clear();
}


void writestring( const std::string & s , int n , FILE * file )
{
  std::string c = s;
  c.resize(n,' ');
  fwrite( c.data() , 1 , n , file );
}

void writestring( const int & s , int n , FILE * file )
{
  std::string c = Helper::int2str(s);
  c.resize(n,' ');
  fwrite( c.data() , 1 , n , file );
}

void writestring( const double & s , int n , FILE * file )
{
  std::string c = Helper::dbl2str_fixed(s,n);
  c.resize(n,' ');
  fwrite( c.data() , 1 , n , file );
}

edf_t::endian_t edf_t::endian = edf_t::MACHINE_LITTLE_ENDIAN;

uint64_t edf_t::get_filesize(FILE *file)
{  
#ifdef __EMSCRIPTEN__
  const off_t current = ftello(file);
  if (current < 0 || fseeko(file, 0, SEEK_END) != 0)
    Helper::halt("could not seek to the end of the EDF");
  const off_t end = ftello(file);
  if (end < 0 || fseeko(file, current, SEEK_SET) != 0)
    Helper::halt("could not determine EDF size");
  return end;
#else
  uint64_t lCurPos, lEndPos;
  lCurPos = ftell(file);
  fseek(file, 0, 2);
  lEndPos = ftell(file);
  fseek(file, lCurPos, 0);
  return lEndPos;
#endif
}

int edf_t::get_int( byte_t ** p , int sz )
{
  std::string s = edf_t::get_string( p , sz );
  int t = 0;
  if ( ! Helper::str2int( s , &t ) ) 
    Helper::vmode_halt( "problem converting to an integer value: [" + s + "]"  );
  return t;
}

double edf_t::get_double( byte_t ** p , int sz )
{
  std::string s = edf_t::get_string( p , sz );

  double t = 0;
  if ( s == "" ) return -1;
  
  if ( ! Helper::from_string<double>( t , s , std::dec ) ) 
    {
      Helper::vmode_halt( "problem converting to a float:" + s );
      //      logger << "returning -1: [" << s << "] is not a valid real number\n";
      return -1;
    }
  return t;
}

bool edf_t::parse_physical_minmax( const std::string & s , double * d )
{
  // as get_double(), but does not halt: returns F for empty, non-numeric
  // or non-finite values (e.g. nan, -nan, inf); nb. some C++ libraries
  // (libc++) parse 'nan' from a stream, others (libstdc++) do not, so we
  // explicitly check finiteness to give the same behavior on all platforms
  *d = 0;
  if ( s == "" ) return false;
  double t = 0;
  if ( ! Helper::from_string<double>( t , s , std::dec ) ) return false;
  if ( ! std::isfinite( t ) ) return false;
  *d = t;
  return true;
}

std::string edf_t::get_string( byte_t ** p , int sz )
{
  // only US-ASCII printable characters allowed: 32 .. 126
  // other characters mapped to '?', except NUL (0x00), which some
  // non-conformant devices use in place of (or in addition to) the
  // space-padding that the EDF spec requires for fixed-width header
  // fields (e.g. a channel label like "C3 A2\x00     "); treat NUL as
  // equivalent to a space so that trailing instances are trimmed below,
  // rather than showing up as a literal '?' in the label
  std::vector<char> buf(sz+1);
  for (int i=0;i<sz;i++)
    {
      buf[i] = **p;
      if ( buf[i] == 0 ) buf[i] = 32; // NUL -> space
      else if ( buf[i] < 32 || buf[i] > 126 ) buf[i] = 63; // '?'
      ++(*p);
    }
  buf[sz] = '\0';
  std::string str = &buf[0];
  // trim trailing whitespace
  // (when writing header back out, we expand whitespace to desired length)
  Helper::rtrim(str);
  return str;
}

void edf_t::skip( byte_t ** p , int sz ) 
{
  (*p) += sz;
}

std::vector<char> edf_t::get_bytes( byte_t ** p , int sz )
{
  std::vector<char> buf(sz);
  for (int i=0;i<sz;i++)
    {
      buf[i] = **p;
      ++(*p);
    }
  return buf;
}



inline int16_t edf_record_t::tc2dec( char a , char b )
{        
  union 
  {
    int16_t       one[1];    
    unsigned char two[2];      
  } buffer;    
  
  if ( edf_t::endian == edf_t::MACHINE_LITTLE_ENDIAN )
    {
      buffer.two[0] = a;
      buffer.two[1] = b;
    }
  else
    {
      buffer.two[0] = b;
      buffer.two[1] = a;
    }
  return buffer.one[0];   
}


inline void edf_record_t::dec2tc( int16_t x , char * a , char * b )
{
  union 
  {
    int16_t       one[1];    
    unsigned char two[2];      
  } buffer;    
  
  buffer.one[0] = x;
  
  if ( edf_t::endian == edf_t::MACHINE_LITTLE_ENDIAN )
    {
      *a = buffer.two[0];
      *b = buffer.two[1];
    }
  else
    {
      *b = buffer.two[0];
      *a = buffer.two[1];
    }
  
}


std::string edf_header_t::summary() const
{

  std::stringstream ss;

  // Reserved fields are EDF ASCII fields.  Keep SUMMARY output on one
  // printable line even if an in-memory header contains non-ASCII bytes.
  std::string ascii_reserved( reserved.begin() , reserved.end() );
  Helper::ascii7( &ascii_reserved , ' ' );

  ss << "Patient ID     : " << patient_id << "\n"
     << "Recording info : " << recording_info << "\n"
     << "Start date     : " << startdate << "\n"
     << "Start time     : " << starttime << "\n"
     << "Reserved       : [" << ascii_reserved << "]\n"
     << "\n"
     << "# signals      : " << ns << "\n"
     << "# records      : " << nr << "\n"
     << "Rec. dur. (s)  : " << record_duration << "\n\n";
  
  for (int s=0;s<ns;s++)
    {
      
      ss << "Signal " << (s+1) << " : [" << label[s] << "]\n";

      std::string ascii_signal_reserved;
      if ( s < signal_reserved.size() )
	{
	  ascii_signal_reserved = signal_reserved[s];
	  Helper::ascii7( &ascii_signal_reserved , ' ' );
	}
      ss << "\treserved             : [" << ascii_signal_reserved << "]\n";
      
      std::string primary = label[s];
      
      // is alias? ( will have been mapped already )
      if ( cmd_t::primary_alias.find( primary ) != cmd_t::primary_alias.end() )
	{
	  std::string aliases = Helper::stringize( cmd_t::primary_alias[ primary ] , " | " );
	  ss << "\taliased from         : " << aliases << "\n"; 
	}
      
      if ( is_annotation_channel( s ) ) 
	ss << "\tannotation channel\n";
      else
	ss << "\tsampling rate        : " << n_samples[s] / (double)record_duration << " Hz\n"
	   << "\t# samples per record : " << n_samples[s] << "\n"	
	   << "\ttransducer type      : " << transducer_type[s] << "\n"
	   << "\tphysical dimension   : " << phys_dimension[s] << "\n"
	   << "\tmin/max (phys)       : " << physical_min[s] << "/" << physical_max[s] << "\n"
	   << "\tEDF min/max (phys)   : " << orig_physical_min[s] << "/" << orig_physical_max[s] << "\n"
	   << "\tmin/max (digital)    : " << digital_min[s] << "/" << digital_max[s] << "\n"
	   << "\tEDF min/max (digital): " << orig_digital_min[s] << "/" << orig_digital_max[s] << "\n"
	   << "\tpre-filtering        : " << prefiltering[s] << "\n\n";
      
    }

  return ss.str();
}

void edf_t::description( const param_t & param , std::vector<std::string> * r )
{
  
  signal_list_t signals = header.signal_list( param.requires( "sig" ) );

  //
  // special case of simple channel-list 
  //

  bool channel_list = param.has( "channels" );
  
  if ( channel_list )
    {
      for (int s=0;s<signals.size();s++) 
	{
	  if ( header.is_data_channel( signals(s) ) )
	    std::cout << signals.label(s) << "\n";
	}
      return;
    }

  //
  // special case of 'table' mode: write CH and ANNOT tables via writer
  //

  if ( param.has( "table" ) )
    {
      // baseline: core header info
      std::string edf_type = "EDF";
      if ( header.edfplus ) edf_type = header.continuous ? "EDF+C" : "EDF+D" ;
      writer.value( "EDF_TYPE" , edf_type );

      clocktime_t st( header.starttime );
      writer.value( "START_TIME" , st.valid ? st.as_string( ':' ) : "." );

      const uint64_t dur_tp = globals::tp_1sec * (uint64_t)header.nr * header.record_duration ;
      writer.value( "REC_DUR_HMS" , Helper::timestring( dur_tp , ':' , false ) );

      int ns_sel = 0;
      for (int s1=0;s1<signals.size();s1++)
	if ( header.is_data_channel( signals(s1) ) ) ++ns_sel;
      writer.value( "NS" , ns_sel );
      writer.value( "NA" , (int)annotations->names().size() );
      writer.value( "NSEGS" , (int)timeline.segments().size() );

      // channels: label, SR, units
      for (int s1=0;s1<signals.size();s1++)
	{
	  const int s = signals(s1);
	  if ( ! header.is_data_channel( s ) ) continue;
	  writer.level( header.label[s] , globals::signal_strat );
	  writer.value( "SR" , header.sampling_freq( s ) );
	  std::string pdim = Helper::trim( header.phys_dimension[s] );
	  writer.value( "PDIM" , pdim != "" ? pdim : "." );
	}
      writer.unlevel( globals::signal_strat );

      // annotations: # instances, total coverage (union of intervals, secs)
      std::vector<std::string> anames = annotations->names();
      for (int a=0;a<anames.size();a++)
	{
	  annot_t * annot = annotations->find( anames[a] );
	  if ( annot == NULL ) continue;

	  std::vector<interval_t> ints;
	  ints.reserve( annot->interval_events.size() );
	  annot_map_t::const_iterator ii = annot->interval_events.begin();
	  while ( ii != annot->interval_events.end() )
	    {
	      ints.push_back( ii->first.interval );
	      ++ii;
	    }
	  std::sort( ints.begin() , ints.end() );

	  // merge overlapping intervals --> coverage
	  uint64_t cov_tp = 0;
	  if ( ints.size() > 0 )
	    {
	      uint64_t cur_start = ints[0].start , cur_stop = ints[0].stop;
	      for (size_t i=1;i<ints.size();i++)
		{
		  if ( ints[i].start <= cur_stop )
		    {
		      if ( ints[i].stop > cur_stop ) cur_stop = ints[i].stop;
		    }
		  else
		    {
		      cov_tp += cur_stop - cur_start;
		      cur_start = ints[i].start;
		      cur_stop = ints[i].stop;
		    }
		}
	      cov_tp += cur_stop - cur_start;
	    }

	  writer.level( anames[a] , globals::annot_strat );
	  writer.value( "N" , (int)ints.size() );
	  writer.value( "DUR" , cov_tp / (double)globals::tp_1sec );
	}
      writer.unlevel( globals::annot_strat );

      return;
    }

  //
  // if 'r' is non-NULL, then instead of writing to std::cout, return a map
  // (used in lunapi)
  //
  
  uint64_t duration_tp = globals::tp_1sec * (uint64_t)header.nr * header.record_duration ;

  int n_data_channels = 0 , n_annot_channels = 0;
  int n_data_channels_sel = 0 , n_annot_channels_sel = 0;
  
  for (int s=0;s<header.ns;s++) 
    {
      if ( header.is_data_channel(s) )
	++n_data_channels;
      else 
	++n_annot_channels;
    }

  for (int s=0;s<signals.size(); s++) 
    {
      if ( header.is_data_channel( signals(s) ) )
	++n_data_channels_sel;
      else 
	++n_annot_channels_sel;
    }

  clocktime_t et( header.startdate, header.starttime );
  if ( et.valid )
    {
      // go to next time point /after/ end
      double time_sec = ( timeline.last_time_point_tp+1LLU ) * globals::tp_duration ; 
      et.advance_seconds( time_sec );
    }

  //
  // write to stdout
  //

  if ( r == NULL )
    {
      
      std::cout << "EDF filename      : " << filename << "\n"
		<< "ID                : " << id << "\n";
      
      if ( header.edfplus ) 
	std::cout << "Header start time : " << header.starttime << "\n"
		  << "Last observed time: " << et.as_string() << "\n";
      else 
	std::cout << "Clock time        : " << header.starttime << " - " << et.as_string() << "\n";
      
      std::cout << "Duration          : "
		<< Helper::timestring( duration_tp , ':' , false )
		<< "  " 
		<< header.nr * header.record_duration << " sec" 
	    << "\n"; // not fractional 
      
      if ( header.edfplus && ! header.continuous )
	{
	  clocktime_t st( header.startdate , header.starttime ); // include dates
	  double diff_secs = clocktime_t::ordered_difference_seconds( st , et );
	  clocktime_t ot( "00.00.00" );
	  ot.advance_seconds( diff_secs );
	  std::cout << "Duration (w/ gaps): "
		    << ot.as_string() << "  " << diff_secs << " sec\n";
	}
      
      if ( n_data_channels_sel < n_data_channels )
	std::cout << "# signals         : " << n_data_channels_sel << " selected (of " << n_data_channels << ")\n";
      else
	std::cout << "# signals         : " << n_data_channels << "\n";
      
      if ( n_annot_channels > 0 )
	{
	  if ( n_annot_channels_sel < n_annot_channels )
	    std::cout << "# EDF annotations : " << n_annot_channels_sel << " selected (of " << n_annot_channels << ")\n";
	  else
	    std::cout << "# EDF annotations : " << n_annot_channels << "\n";
	}
      
      std::cout << "Signals           :";
      
      int cnt=0;
      for (int s=0;s<signals.size();s++) 
	{
	  if ( header.is_data_channel( signals(s) ) )
	    std::cout << " " 
		      << signals.label(s) 
		      << "[" << header.sampling_freq( signals(s) ) << "]";
	  if ( ++cnt >= 6 ) { cnt=0; std::cout << "\n                   "; } 
	}
      std::cout << "\nAnnotations       :";
      cnt = 0;
      for (const auto &name : annotations->names())
        {
          if (cnt && cnt % 6 == 0) std::cout << "\n                   ";
          std::cout << " " << name << "[" << annotations->find(name)->interval_events.size() << "]";
          ++cnt;
        }
      std::cout << "\n\n";
      
      return;
    }
  
  
  //
  // else, populate map
  //

  // ID GAP DATE START STOP DUR_HMS DUR_SEC NS_SEL/NS NA_SEL/NA  CHS
  
  r->clear();
  r->push_back( id );
  r->push_back( header.edfplus && ! header.continuous ? "Y" : "N" );

  // DATE START STOP
  r->push_back( header.startdate );
  r->push_back( header.starttime );
  r->push_back( et.as_string() );

  // DUR_HMS DUR_SEC
  if ( header.edfplus && ! header.continuous )
    {
      clocktime_t st( header.startdate , header.starttime ); // include dates
      double diff_secs = clocktime_t::ordered_difference_seconds( st , et );
      clocktime_t ot( "00.00.00" );
      ot.advance_seconds( diff_secs );
      
      r->push_back( Helper::timestring( duration_tp , ':' , false ) + " (" + ot.as_string() + ")" );
      r->push_back( Helper::dbl2str( header.nr * header.record_duration ) + " (" + Helper::dbl2str( diff_secs ) + ")" );

    }
  else
    {
      r->push_back( Helper::timestring( duration_tp , ':' , false ) );
      r->push_back( Helper::dbl2str( header.nr * header.record_duration ) );
    }

  // NS_SEL/NS
  r->push_back( Helper::int2str( n_data_channels_sel ) + "/" + Helper::int2str( n_data_channels ) );

  // NA_SEL/NA
  int na = annotations->names().size();
  r->push_back( Helper::int2str( na ) );

  // SIGS
  std::stringstream ss;
  int cnt=0;
  for (int s=0;s<signals.size();s++) 
    {
      if ( header.is_data_channel( signals(s) ) )
	ss << (cnt ? " " : "" ) << signals.label(s) << "[" << header.sampling_freq( signals(s) ) << "]";      
      ++cnt;
      //if ( ++cnt >= 10 ) { cnt=0; ss << "\n"; }
    }

  r->push_back( ss.str() );

  // all done
  
}



void edf_t::report_aliases() const
{
  // annotations
  std::map<std::string,std::string>::const_iterator aa = annotations->aliasing.begin();
  while ( aa != annotations->aliasing.end() )
    {
      writer.level( aa->first , globals::annot_strat );
      writer.value( "ORIG" , aa->second );
      ++aa;
    }
  writer.unlevel( globals::annot_strat );
  
  // channels
  std::map<std::string,std::string>::const_iterator cc = header.aliasing.begin();
  while ( cc != header.aliasing.end() )
    {
      writer.level( cc->first , globals::signal_strat );
      writer.value( "ORIG" , cc->second );
      ++cc;
    }
  writer.unlevel( globals::signal_strat );

}

void edf_t::terse_summary( param_t & param )
{

  // only non-annot signals here
  const bool NO_ANNOTS = true; 

  signal_list_t signals = header.signal_list( param.value( "sig" ) , NO_ANNOTS );
  
  const int ns1 = signals.size();

  const bool write_signals = param.has( "signals" );

  // write EDF type
  std::string edf_type = "EDF";
  if ( header.edfplus ) edf_type = header.continuous ? "EDF+C" : "EDF+D" ; 
  writer.value( "EDF_TYPE" , edf_type ); 

  // write output
  writer.value( "NS_ALL" , header.ns );
  writer.value( "NS" , ns1 );

  writer.value( "NR" , header.nr );
  writer.value( "REC_DUR" , header.record_duration );

  // duration in TP units
  const uint64_t duration_tp = globals::tp_1sec * (uint64_t)header.nr * header.record_duration ;
  const std::string total_duration_hms = Helper::timestring( duration_tp , ':' , false );
  writer.value( "REC_DUR_SEC" , header.nr * header.record_duration );
  writer.value( "REC_DUR_HMS" , total_duration_hms );

  // if EDF+ w/ gaps, the 'total'
  const double full_span_sec = ( timeline.last_time_point_tp+1LLU ) * globals::tp_duration ;
  writer.value( "TOT_DUR_SEC" , full_span_sec );
  const std::string full_span_hms = Helper::timestring( timeline.last_time_point_tp+1LLU , ':' , false );
  //clocktime_t ot( "00.00.00" );
  //ot.advance_seconds( full_span_sec );
  writer.value( "TOT_DUR_HMS" , full_span_hms );
  
  const std::string pat_id = Helper::trim( header.patient_id ) ;
  writer.value( "EDF_ID" , pat_id == "" ? "." : pat_id );
  writer.value( "START_TIME" , Helper::trim( header.starttime ) );
  writer.value( "START_DATE" , Helper::trim( header.startdate ) );

  // stop time
  clocktime_t et( header.startdate , header.starttime );
  if ( et.valid )
    {
      double time_sec = ( timeline.last_time_point_tp+1LLU) * globals::tp_duration ;
      et.advance_seconds( time_sec );
      writer.value( "STOP_TIME" , et.as_string() );
      writer.value( "STOP_DATE" , et.as_date_string('.',2) );
    }
  
  if ( write_signals ) 
    {
      std::vector<std::string> chs;
      for (int s=0;s<ns1;s++) chs.push_back( signals.label(s) );
      writer.value( "SIGNALS" , Helper::stringize<std::vector<std::string> >( chs ) ); 
      //writer.value( "SIGNALS" , Helper::stringize<std::vector<std::string> >( header.label ) ); 
    }
  

  //for (int s=0;s<header.ns;s++)
  for (int s1=0;s1<ns1;s1++)
    {

      const int s = signals(s1);
     
      // channel name
      writer.level( header.label[s] , globals::signal_strat );

      // channel type
      writer.value( "TYPE" , globals::map_channel_label(  header.label[s]  )  );
      
      // number of samples
      writer.value( "SR" , header.n_samples[s] / (double)header.record_duration );
      
      // physical dimension
      std::string pdim = Helper::trim( header.phys_dimension[s]  );
      writer.value( "PDIM" , pdim != "" ? pdim : "." );

      // transducer type
      std::string transtype = Helper::trim( header.transducer_type[s] );
      writer.value( "TRANS" , transtype != "" ? transtype : "." );

      // physical min/max
      writer.value( "PMIN" , header.physical_min[s] );
      writer.value( "PMAX" , header.physical_max[s] );
      
      // digital min/max
      writer.value( "DMIN" , header.digital_min[s] );
      writer.value( "DMAX" , header.digital_max[s] );

      // sensitivity (unit per bit)
      writer.value( "SENS" , ( header.physical_max[s] - header.physical_min[s] ) / (double)(  header.digital_max[s] -  header.digital_min[s] ) ); 

      // position in (in-memory) EDF
      writer.value( "POS" , s+1 );
            
    }
  
  writer.unlevel( globals::signal_strat );

}




std::set<int> edf_header_t::read( FILE * file , edfz_t * edfz , edfz2_t * edfz2,
				  const std::set<std::string> * inp_signals ,
				  const std::set<std::string> * inp_signals_drop )
{

  // file  --> implies uncompressed EDF
  // edfz2 --> implies gzipped EDF (gzstream interface)
  // edfz  --> implies indexed Luna EDFZ
  
  // only one of these must be set
  
  if ( (int)(file != NULL) + (int)(edfz != NULL) + (int)(edfz2 != NULL ) != 1 )
    Helper::halt( "internal error in edf_header_t::read(), unclear whether EDF or which EDFZ type" );
  
  // Fixed buffer size for header
  // Total header = 256 + ns * 256
 
  const int hdrSz = 256; 
  
  // Allocate space in the buffer for the header only
  byte_t * q = new byte_t[ hdrSz ];
  byte_t * q0 = q;

  //
  // Read start of header into the buffer
  //
  
  size_t rdsz;

  if ( file ) {
    rdsz = fread( q , 1, hdrSz , file);
  } else if ( edfz2 ) {
    rdsz = edfz2->read( q , hdrSz );        
  } else {
    rdsz = edfz->read( q , hdrSz );
  }

  //
  // okay, now read initial header section
  //
  
  std::set<int> channels;
  
  version        = edf_t::get_string( &q , 8 );
  patient_id     = edf_t::get_string( &q , 80 );
  recording_info = edf_t::get_string( &q , 80 );
  startdate      = edf_t::get_string( &q , 8 );
  starttime      = edf_t::get_string( &q , 8 );
  nbytes_header  = edf_t::get_int( &q , 8 );  
  reserved       = edf_t::get_bytes( &q , 44 );

  
  //
  // check/put default start times/dates if needed
  //

  clocktime_t st( starttime );
  if ( globals::use_default_starttime && ! st.valid )
    {
      starttime = globals::default_starttime;
      clocktime_t st2( starttime );
      if ( ! st2.valid ) 
	{
	  starttime = "00.00.00";
	}
      logger << "  *** setting invalid starttime to " << starttime << "\n";
    }
  

  // allow US mm-dd-yy EDF field?  if so, change immediately (i.e. internally, it always dd-mm-yy)
  if ( globals::read_edf_date_format == MDY )
    {
      // 0  3  6
      // 01.31.07 --> 31.01.07
      startdate = startdate.substr(3,2) + "." + startdate.substr(0,2) + "." + startdate.substr(6,2);
    }
  else if (  globals::read_edf_date_format == YMD ) // unlikely, but incase YY.MM.DD?? 
    {
      // 0  3  6
      // 07.01.31 --> 31.01.07
      startdate = startdate.substr(6,2) + "." + startdate.substr(3,2) + "." + startdate.substr(0,2);
    }

  // check date 

  if ( globals::use_default_startdate && ! date_t::is_valid( startdate , DMY ) )
    {
      logger << "  *** setting invalid startdate to " << globals::default_startdate << "\n";
      startdate = globals::default_startdate;
    }


  // Keep reserved bytes as read.  The EDF+ marker is recognized below, but
  // arbitrary reserved content is preserved unless clear-reserved=T was set.
  const bool edfplus_marker = reserved.size() >= 5
    && reserved[0] == 'E' && reserved[1] == 'D' && reserved[2] == 'F'
    && reserved[3] == '+' && ( reserved[4] == 'C' || reserved[4] == 'D' );
  bool nonstandard_header_reserved = false;
  if ( reserved.size() >= 44 )
    {
      for (int i=edfplus_marker ? 5 : 0; i<44; i++)
	if ( reserved[i] != ' ' ) nonstandard_header_reserved = true;
    }

  if ( globals::clear_reserved )
    {
      const char marker = edfplus_marker ? reserved[4] : ' ';
      reserved.assign( 44 , ' ' );
      if ( edfplus_marker )
	{
	  reserved[0] = 'E'; reserved[1] = 'D'; reserved[2] = 'F';
	  reserved[3] = '+'; reserved[4] = marker;
	}
    }
  
  //
  // ensure starttime is in the PM, i.e. 07:00 --> 19:00
  // unless we've otherwise been instructed to respect
  // AM start-times (assume-pm-start=0);  but going to bed at midnight or 
  // 1am should be fine... so 

  //    6am ....  12pm   .... 6pm .... 12am .... 6am 
  //                    |4pm     
  
  //
  // assumes typical sleep onset 
  //
  
  if ( globals::assume_pm_starttime )
    {
      clocktime_t st( starttime );
      if ( st.valid ) 
	{
	  if      ( st.h >= globals::assume_pm_starttime_hour && st.h < 12 ) st.h += 12;
	  else if ( st.h == 12 ) st.h = 0; 
	  starttime = st.as_string();	  
	}
    }

  
  // EDF+C  continuous EDF 
  // EDF+D  discontinuous EDF+
  
  if (    reserved[0] == 'E' 
       && reserved[1] == 'D' 
       && reserved[2] == 'F'
       && reserved[3] == '+' )
    {
      
      if ( reserved[4] == 'C' )
	{
	  edfplus = true;
	  continuous = true;
	}
      else if ( reserved[4] == 'D' )
	{
	  edfplus = true;
	  continuous = false;
	}
    }
  else
    {
      edfplus = false;
      continuous = true;
    }

  
  // check whether we are forcing EDF format
  if ( globals::force_edf )
    {
      logger << "  forcing read as EDF [else remove force-edf=1]\n";

      edfplus = false;
      continuous = true;  
      reserved[0] = ' '; 
      reserved[1] = ' ';
      reserved[2] = ' ';
      reserved[3] = ' ';
      reserved[4] = ' ';
    }


  // current limitation
  if ( edfplus && ( inp_signals != NULL || inp_signals_drop != NULL ) )
    Helper::halt( "currently, cannot specify attach-time channel filters ('sig'/'drop') with EDF+ (or using force-edf=T)" );
  
  // Number and direction of records/signals  

  nr                   = edf_t::get_int( &q , 8 );
  
  // store copy as 'original file' (i.e. if the edf_t is restructured, then
  // nr will be smaller, but we need the same nr_all for remaining file access

  nr_all               = nr; 

  record_duration      = edf_t::get_double( &q , 8 );

  record_duration_tp   = record_duration * globals::tp_1sec;

  ns_all               = edf_t::get_int( &q , 4 );


  // Free buffer
  delete [] q0;


  //
  // at this point, we now know the number of signals: check that the file is
  // large enough to contain the full (expected) header: 256 + ns * 256 
  //

  uint64_t expected_header_size = 256 + ns_all * 256;

  // not implemented for EDFZ
  if ( file && expected_header_size > edf_t::get_filesize( file ) )
    {
      Helper::vmode_halt( "corrupt EDF header" );
      return channels;
    }
  
  
  //
  // Per-signal header information
  //
  
  // read next 256 bytes per signal, i.e. overwriting existing buffer
  byte_t * p = new byte_t[ hdrSz * ns_all ]; 
  byte_t * p0 = p;

  if ( file ) 
    rdsz = fread( p , 1, hdrSz * ns_all , file);      
  else if ( edfz2 )
    rdsz = edfz2->read( p , hdrSz * ns_all );
  else
    rdsz = edfz->read( p , hdrSz * ns_all );

  // for each of 'ns_all' signals
  
  ns = 0; // actual number of important signals

  std::vector<std::string> tlabels;
  std::set<std::string> slabels;
  
  for (int s=0;s<ns_all;s++)
    {
      // signal label, trim leading/trailing spaces
      std::string l = Helper::trim( edf_t::get_string( &p , 16 ) );

      // A comma is a signal-list delimiter everywhere in Luna.  Repair it at
      // the external-file boundary, before duplicate detection and aliases.
      if ( l.find( ',' ) != std::string::npos )
	{
	  const std::string original_label = l;
	  l = Helper::repair_label_commas( l );
	  logger << "  replacing comma(s) in EDF channel label [" << original_label
		 << "] with [" << l << "]\n";
	}

      // swap internal spaces? (not for special EDF Annotations channel)
      bool annotation = Helper::imatch( l , "EDF Annotation" , 14 ) ;
      if ( globals::replace_channel_spaces && ! annotation )
	l = Helper::search_replace( l , ' ' , globals::space_replacement );

      // global sanitization of channel labels?
      // but, if allowing spaces, then make these exempt
      // if either 'sanitize_everything' then retrim w/ underscore
      if ( globals::sanitize_everything && ! annotation )
	{
	  if ( globals::replace_channel_spaces )
	    l = Helper::trim( Helper::sanitize( l ) , '_' ) ;
	  else // allow spaces in a sanitized version still
	    l = Helper::trim( Helper::sanitize( l , ' ' ) , '_' ) ;
	}

      // make all data-channels upper case?
      if ( globals::uppercase_channels && ! annotation )
	l = Helper::toupper( l );

      // key on UC version
      std::string uc_l = Helper::toupper( l );
      
      // does this exist already? if so, uniqify 
      if ( slabels.find( uc_l ) != slabels.end() )
	{
	  int inc = 1;
	  while ( 1 ) 
	    {
	      // new unique label?
	      if ( slabels.find( uc_l + "." + Helper::int2str( inc )  ) == slabels.end() )
		{
		  if ( ! globals::validation_mode )
		    logger << " uniquifying " << l ;
		  
		  l = l + "." + Helper::int2str( inc );
		  uc_l = uc_l + "." + Helper::int2str( inc );

                  if ( ! globals::validation_mode )		    
		    logger << " to " << l << "\n";

		  break;
		}
	      else // keep trying
		++inc;
	    }
	}
      
      // store temporary
      tlabels.push_back( l );
      slabels.insert( uc_l );

      // track original LABEL position
      label_all[ uc_l ] = s ;
      
    }

  
  // for each signal, does it match?
  // (and if so, change this to "standard" form)

  // by default, if matches primary alias then retain case of query
  // if special variable retain-case=F  ( --> globals::retrain_alias_case ) 
  // then swap in the case-specific primary 
  
  for (int s=0;s<ns_all;s++)
    {
      
      // retrieve temp label
      std::string l = tlabels[s];
      
      // this match function will change 'l' to match any primary aliase
      // it does a case-insensitive match, but returns the correct (preferred-case)
      // version (unless retain-case=F is set)
      // if inp_signals is defined, it will always include the annotation channel label

      bool include = inp_signals == NULL || signal_list_t::match( inp_signals , &l , slabels );

      if ( include && inp_signals_drop != NULL )
	{
	  std::string drop_label = tlabels[s];
	  if ( signal_list_t::match( inp_signals_drop , &drop_label , slabels ) )
	    include = false;
	}
	    
      // imatch allows for case-insensitive match of 'edf annotation*'  (i.e. 14 chars)
      bool annotation = Helper::imatch( l , "EDF Annotation" , 14 ) ;

      // optionally, skip all EDF annotation channels?
      // if this is EDF+C, we can just skip altogether;  otherwise,
      // we need to read the EDF+D time-track (but not other annots)
      
      if ( annotation )
	{
	  // ... unless explicitly told not too
	  if ( globals::force_edf ) 
	    include = false;

	  // for EDF+D, will read time-tracks only
	  // for EDF+C, can skip the whole thing
	  if ( globals::skip_edf_annots && continuous )
	    include = false;

	  //std::cout << " include = " << include << "\n";
	  
	}
    
      //
      // add this channel in 
      //

      
      if ( include ) 
	{

	  channels.insert(s);
	  
	  annotation_channel.push_back( annotation );
	  
	  if ( annotation && ! edfplus ) 
	    {
	      //Helper::halt( "file must be EDF+ to support annotations" );
	      logger << " detected an annotation channel in EDF: will treat as EDF+\n";
	      edfplus = true;
	    }
	  
	  // first annotation channel is time-track
	  if ( annotation && t_track == -1 ) 
	    t_track = label.size();


	  // label mapping only to non-annotation channels
	  if ( ! annotation ) 
	    label2header[ Helper::toupper( l ) ] = label.size(); 
	  
	  label.push_back( l );	  
	  
	  ++ns;

	}
    }

  // transducer type
  for (int s=0;s<ns_all;s++)
    {
      if ( channels.find(s) != channels.end() ) 
	transducer_type.push_back( Helper::trim( edf_t::get_string( &p , 80 ) ) );
      else 
	edf_t::skip( &p , 80 );
    }

  // physical dimension
  for (int s=0;s<ns_all;s++)
    {
      if ( channels.find(s) != channels.end() ) 
	phys_dimension.push_back( Helper::trim( edf_t::get_string( &p , 8 ) ) );
      else
	edf_t::skip( &p , 8 );
    }

  // physical min/max: read as text, as non-numeric or non-finite
  // (nan, inf, etc) values are not fatal here, but are repaired below
  // (along with zero-range signals), after all header fields are read

  std::vector<std::string> physical_min_str, physical_max_str;
  std::vector<bool> physical_min_ok, physical_max_ok;

  // physical min
  for (int s=0;s<ns_all;s++)
    {
      if ( channels.find(s) != channels.end() )
	{
	  double x = 0;
	  physical_min_str.push_back( Helper::trim( edf_t::get_string( &p , 8 ) ) );
	  physical_min_ok.push_back( edf_t::parse_physical_minmax( physical_min_str.back() , &x ) );
	  physical_min.push_back( x );
	}
      else
	edf_t::skip( &p , 8 );
    }

  // physical max
  for (int s=0;s<ns_all;s++)
    {
      if ( channels.find(s) != channels.end() )
	{
	  double x = 0;
	  physical_max_str.push_back( Helper::trim( edf_t::get_string( &p , 8 ) ) );
	  physical_max_ok.push_back( edf_t::parse_physical_minmax( physical_max_str.back() , &x ) );
	  physical_max.push_back( x );
	}
      else
	edf_t::skip( &p , 8 );
    }

  // digital min  
  for (int s=0;s<ns_all;s++)
    {
      if ( channels.find(s) != channels.end() )       
	digital_min.push_back( edf_t::get_int( &p , 8 ) );
      else
	edf_t::skip( &p , 8 );      
    }
  
  // digital max
  for (int s=0;s<ns_all;s++)
    {
      if ( channels.find(s) != channels.end() )
	digital_max.push_back( edf_t::get_int( &p , 8 ) );
      else
	edf_t::skip( &p , 8 );      
    }


  // prefiltering information
  for (int s=0;s<ns_all;s++)
    {
      if ( channels.find(s) != channels.end() )
	prefiltering.push_back( edf_t::get_string( &p , 80 ) );
      else
	edf_t::skip( &p , 80 );
    }
  
  // number of samples per record
  for (int s=0;s<ns_all;s++)
    {
      int x = edf_t::get_int( &p , 8 );

      // SR == 0 Hz ? 
      if ( x == 0 )
	logger << "  *** warning, " << s << " has SR of 0 and should be dropped\n";
      
      // non-integer SR (only show for SRs > 1 Hz) ? 
      const bool annotation = Helper::imatch( tlabels[s] , "EDF Annotation" , 14 ) ;
      if ( ! annotation )
	{

	  double sr = x / record_duration;

	  if ( sr > 1 )
	    {
	      
	      const bool non_integer = std::fabs(sr - std::round(sr)) > 1e-6;
	      
	      if ( non_integer && sr >= 1 )
		{
		  logger << "  *** warning, signal " << s << " ( " << tlabels[s] << " ) has a non-integer SR\n"
			 << "  *** you may wish to use RECORD-SIZE if due to a fractional EDF record size\n"
			 << "  *** (it will resample signals to fit in a new regular, e.g. dur=1, record size)\n"
			 << "    - record size        = " << record_duration << " seconds\n"
			 << "    - samples per record = " << x << "\n"
			 << "    - implied SR         = " << x << " / " << record_duration << " = " << sr << "\n";
		}
	    }
	}
      if ( channels.find(s) != channels.end() )
	n_samples.push_back( x );      
      n_samples_all.push_back( x );
    }
  
  // reserved fields
  int n_nonstandard_signal_reserved = 0;
  for (int s=0;s<ns_all;s++)
    {
      const std::vector<char> signal_reserved_bytes = edf_t::get_bytes( &p , 32 );
      std::string signal_reserved_field( signal_reserved_bytes.begin() , signal_reserved_bytes.end() );
      bool nonstandard = false;
      for (int i=0;i<signal_reserved_bytes.size();i++)
	if ( signal_reserved_bytes[i] != ' ' ) nonstandard = true;
      if ( nonstandard ) ++n_nonstandard_signal_reserved;

      if ( channels.find(s) != channels.end() )
	{
	  signal_reserved.push_back( signal_reserved_field );
	  if ( globals::clear_reserved ) signal_reserved.back().assign( 32 , ' ' );
	}
    }

  if ( ! globals::clear_reserved
       && ( nonstandard_header_reserved || n_nonstandard_signal_reserved > 0 ) )
    logger << "  *** warning: non-standard text detected in EDF reserved field(s)\n"
           << "  *** set clear-reserved=T to clear reserved fields\n";

  if ( globals::clear_reserved )
    logger << "  clearing EDF reserved header and signal fields on input"
           << ( edfplus ? " (preserving EDF+C/EDF+D)" : "" ) << "\n";

  //
  // time-track absolute offset in record (we only care about this 
  //  when reading from disk)
  //

  if ( t_track != -1 )
    {
      t_track_edf_offset = 0;
      for (int ss=0;ss<t_track;ss++)
	t_track_edf_offset += 2 * n_samples_all[ss];	
    }

  //
  // check/enforce digital min/max
  //

  int idx = -1;  // i.e. as may have subset
  // need to be careful in section below... either using full or restricted
  //   restricted: idx ->  label idx digital_m*
  //   full:       s   ->  channel tlabels

  for (int s=0; s<ns_all; s++)
    {
      if ( channels.find(s) != channels.end() )
	{
	  // add one , as this was selected
	  ++idx; 

	  const bool annotation = Helper::imatch( tlabels[s] , "EDF Annotation" , 14 ) ;
	  if ( ! annotation )
	    {
	      if ( digital_min[idx] >= digital_max[idx] )
		{
		  logger << "  *** invalid digital min/max for " << tlabels[s]
			 << " : " << digital_min[idx] << " / " << digital_max[idx] << "\n";
		  if ( globals::force_digital_minmax )
		    {
		      logger << "  ---> forcing digital min/max for " << tlabels[s] << " to "
			     << globals::force_digital_min << " / " << globals::force_digital_max << "\n";
		      digital_min[idx] = globals::force_digital_min;
		      digital_max[idx] = globals::force_digital_max;	      
		    }
		}
	    }
	}
    }

      
  //
  // derived values: note, here 'ns' not 'ns_all'
  //

  //
  // repair invalid physical / digital ranges: i.e. physical min == max
  // (e.g. a small range that the exporting software rounded to '-0' / '0'),
  // or non-numeric / non-finite physical min/max fields, or digital min == max;
  // otherwise, bitvalue/offset are undefined and all samples become NaN (which
  // can then be propagated into the headers of any derived/written EDFs)
  //
  // the true physical scale is not recoverable, so set an arbitrary -1 / +1
  // physical range (keeping the stored digital values, i.e. the signal shape)
  //
  // nb. reversed ranges (min > max, i.e. inverted polarity) are valid and left as is
  //

  for (int s=0;s<ns;s++)
    {

      const bool bad_phys = ! physical_min_ok[s] || ! physical_max_ok[s]
	|| physical_min[s] == physical_max[s];

      const bool bad_dig = digital_min[s] == digital_max[s];

      if ( ! ( bad_phys || bad_dig ) ) continue;

      if ( ! annotation_channel[s] )
	logger << "  *** warning: signal " << label[s] << " has an invalid "
	       << ( bad_phys ? "physical" : "" )
	       << ( bad_phys && bad_dig ? "/" : "" )
	       << ( bad_dig ? "digital" : "" ) << " range in the EDF header"
	       << " (physical min/max = [" << physical_min_str[s] << "]/[" << physical_max_str[s] << "]"
	       << ", digital min/max = " << digital_min[s] << "/" << digital_max[s] << ")\n"
	       << "      setting to an arbitrary scale: "
	       << "physical min/max = -1/+1"
	       << ( bad_dig ? ", digital min/max = -32768/32767" : "" )
	       << " (physical units are not meaningful)\n";

      physical_min[s] = -1;
      physical_max[s] = 1;

      if ( bad_dig )
	{
	  digital_min[s] = -32768;
	  digital_max[s] = 32767;
	}
    }

  orig_physical_min = physical_min;
  orig_physical_max = physical_max;

  orig_digital_min = digital_min;
  orig_digital_max = digital_max;
  
  for (int s=0;s<ns;s++)
    {
      double bv = ( physical_max[s] - physical_min[s] ) / (double)( digital_max[s] - digital_min[s] ) ;
      bitvalue.push_back( bv );
      offset.push_back( ( physical_max[s] / bv ) - digital_max[s] ) ;
    }  
  
  
  // clean up buffer
  delete [] p0 ;


  // return mapping of imported channel numbers
  return channels;
  
}




bool edf_record_t::read( int r )
{
  
  // bound checking on 'r' already done, via edf_t::read_record();
  
  // skip if already loaded?
  if ( edf->loaded( r ) ) return false;

  if ( edf->lsf_input )
    return Helper::vmode_halt( "LSF record missing from eager record store: " + Helper::int2str(r) );

  // The gzip-backed edfz2 path is preloaded; indexed EDFZ is read lazily.
  if ( edf->edfz2 != NULL ) Helper::halt( "internal error: EDFZ should have preloaded" );
  
  // allocate space in the buffer for a single record, and read from file
  
  byte_t * p = new byte_t[ edf->record_size ];
  
  byte_t * p0 = p;

  // EDF?
  if ( edf->file ) 
    {
      
      // determine offset into EDF
      uint64_t offset = edf->header_size + (uint64_t)(edf->record_size) * r;
      
      // find the appropriate record
#ifdef __EMSCRIPTEN__
      if (fseeko(edf->file, offset, SEEK_SET) != 0
          || fread(p, 1, edf->record_size, edf->file) != edf->record_size)
        {
          delete[] p0;
          return Helper::vmode_halt("could not read EDF record " + Helper::int2str(r));
        }
#else
      fseek( edf->file , offset , SEEK_SET );

      // and read it
      size_t rdsz = fread( p , 1, edf->record_size , edf->file );
#endif
    }
  else // indexed EDFZ
    {
      if ( ! edf->edfz->read_record( r , p , edf->record_size ) ) 
	return Helper::vmode_halt( "corrupt .edfz chunk or index, on record " + Helper::int2str( r ) );
    }

  // which signals/channels do we actually want to read?
  // header : 0..(ns-1)
  // from record data : 0..(ns_all-1), from which we pick the 'ns' entries is 'channels'
  // data[] is already created for 'ns' signals
  
  // for convenience, use name 'channels' below
  std::set<int> & channels = edf->inp_signals_n;
    
  int s = 0;

  for (int s0=0; s0<edf->header.ns_all; s0++)
    {

      // need to EDF-based header, i.e. if skipped signal still need size to skip
      const int nsamples = edf->header.n_samples_all[s0];
      
      //
      // skip this signal?
      //
      
      if ( channels.find( s0 ) == channels.end() )
	{	  
	  p += 2 * nsamples;
	  continue;
	}
      

      //
      // Data or annotation channel? (note: lookup is based on 's' not
      // 's0', i.w. loaded channels, not all EDF channels
      //
      
      bool annotation = edf->header.is_annotation_channel( s );

      //
      // s0 : actual signal in EDF
      // s  : where this signal will land in edf_t
      //
      
      if ( ! annotation ) 
	{
	  
	  for (int j=0; j < nsamples ; j++)
	    {

	      //int d = tc2dec( **p ,  *((*p)+1)  ); 
	      int16_t d = tc2dec( *p ,  *(p+1)  ); 
	      
	      // advance pointer
	      p += 2;

	      // store digital data-point
	      data[s][j] = d;
	      
	    }
	}
      else // read as a ANNOTATION
	{
	  
	  // because for a normal signal, each sample takes 2 bytes,
	  // here we read twice the number of datapoints
	  
	  for (int j=0; j < 2 * nsamples; j++)
	    {
	      
	      // store digital data-point
	      data[s][j] = *p;
	      
	      // advance pointer
	      p++;
	      
	    }	  
	  
	}
      
      // next signal
      ++s;

    }


  //
  // Clean up
  //

  delete [] p0;
  
  return true;

}



bool edf_t::read_records( int r1 , int r2 )
{
  if ( dense_samples ) Helper::halt( "record loading is unavailable with sample-store=dense" );

  // This only tries to load records that are 'retained' and 
  // not already in memory

  if ( r1 < 0 ) r1 = 0;
  if ( r1 >= header.nr_all ) r1 = header.nr_all - 1;

  if ( r2 < r1 ) r2 = r1;
  if ( r2 >= header.nr_all ) r2 = header.nr_all - 1;
  
  //  std::cerr << "edf_t::read_records :: scanning ... r1, r2 " << r1 << "\t" << r2 << "\n";
  
  for (int r=r1;r<=r2;r++)
    {

      // if ( ! timeline.retained(r) ) 
      // 	std::cerr << "NOT retained " << r << " " << timeline.retained(r) << "\n";
      
      if ( timeline.retained(r) )
	{
	  if ( ! loaded( r ) ) 
	    {
	      edf_record_t record( this ); 
	      if ( ! record.read( r ) ) return false;
	      records.insert( std::map<int,edf_record_t>::value_type( r , record ) );	      
	    }
	}
    }
  return true;
}


bool edf_t::init_empty( const std::string & i ,
			const int nr ,
			const int rs ,
			const std::string & startdate ,
			const std::string & starttime ,
			const bool silent )
{

  if ( nr == 0 || rs == 0 ) return false;

  id = i;
  
  //
  // Set header
  //

  header.version = "0";
  header.patient_id = id;
  header.recording_info = "";
  header.startdate = startdate;
  header.starttime = starttime;
  header.nbytes_header = 256 + 0 * 256;  // i.e. no signals
  header.ns = 0; // these will be added by add_signal()
  header.ns_all = 0; // check this... should only matter for EDF access, so okay... 
  header.nr = header.nr_all = nr;  // likewise, value of nr_all should not matter, but set anyway
  header.record_duration = rs;
  header.record_duration_tp = header.record_duration * globals::tp_1sec;
  
  //
  // create a timeline
  //

  set_edf();

  set_continuous();

  timeline.init_timeline();
  
  //
  // Store original last point
  //
 
  header.last_time_point_tp_orig = timeline.last_time_point_tp;

  //
  // if and only if running in --validation mode, we can quit now
  // (this is just being used to load/check annots)
  //

  if ( globals::validation_mode ) return true;

  
  //
  // resize data[][], by adding empty records
  //

  for (int r=0;r<nr;r++)
    {
      edf_record_t record( this ); 
      records.insert( std::map<int,edf_record_t>::value_type( r , record ) );
    }

  if ( ! silent ) 
    logger << "  created an empty EDF with start time "
	   << starttime << ", date " << startdate << " ("
	   << rs * nr << " seconds)\n";
  
  return true;

}


bool edf_t::read_from_ascii( const std::string & f , // filename
			     const std::string & i , // id
			     const int Fs_ ,         // fixed Fs for all signals
			     const std::vector<std::string> & labels0 ,  // if null, look for header
			     const std::string & startdate , 
			     const std::string & starttime 
			     ) 
{
  
  filename = Helper::expand( f );
  
  id = i;
  
  bool has_arg_labels = labels0.size() > 0;

  bool has_header_labels = false;

  std::vector<std::string> labels;

  const bool sub1 = Fs_ < 0 ;

  if ( Fs_ == 0 ) Helper::halt( "sample rate cannot be 0" );

  const int Fs = abs( Fs_ );
  
  if ( has_arg_labels ) labels = labels0;

  if ( ! Helper::fileExists( filename ) ) 
    Helper::vmode_halt( "could not read " + filename );
  
  bool compressed = Helper::file_extension( filename , "gz" );

  std::ifstream IN1 = LunaIO::open_ifstream( filename , std::ios::in );

  gzifstream ZIN1;
  
  if ( compressed  ) 
    ZIN1.open( filename );
  else
    IN1.open( filename , std::ios::in );    
  
  std::string line;

  if ( compressed ) 
    {
      Helper::zsafe_getline( ZIN1 , line );
      if ( ZIN1.eof() || line == "" ) Helper::halt( "problem reading from " + filename + ", empty?" );
    }
  else
    {
      Helper::safe_getline( IN1 , line );
      if ( IN1.eof() || line == "" ) Helper::halt( "problem reading from " + filename + ", empty?" );
    }
  
      
  // detect header row:
  // 1) explicit '#' prefix, or
  // 2) implicit non-numeric first row (unless channel labels provided via --chs)

  std::string header_line = line;

  if ( line[0] == '#' )
    {
      has_header_labels = true;
      header_line = line.substr(1);
    }
  else if ( ! has_arg_labels )
    {
      std::vector<std::string> tok = Helper::parse( line , "\t ," );
      bool all_numeric = tok.size() > 0;
      for (int t=0; t<tok.size(); t++)
	{
	  double x = 0;
	  if ( ! Helper::str2dbl( tok[t] , &x ) )
	    {
	      all_numeric = false;
	      break;
	    }
	}
      has_header_labels = ! all_numeric;
    }

  if ( has_header_labels )
    {
      if ( has_arg_labels )
	logger << "  ignoring header row in " << filename << " as channel labels specified with --chs\n" ;
      else
	labels = Helper::parse( header_line , "\t ," );
    }
  else if ( ! has_arg_labels )
    {
      std::vector<std::string> tok = Helper::parse( line , "\t ," );
      labels.resize( tok.size() );
      for (int l=0;l<labels.size();l++) labels[l] = "S" + Helper::int2str(l+1) ;
    }

  // and rewind file to start from the beginning, if needed
  
  if ( ! has_header_labels ) 
    {
      if ( compressed )
	{
	  ZIN1.clear();
	  ZIN1.seekg(0, std::ios::beg);
	}
      else
	{
	  IN1.clear();
	  IN1.seekg(0, std::ios::beg);
	}
    }


  const int ns = labels.size();

  struct ascii_tail_info_t {
    int nonempty_lines;
    int total_tokens;
    int first_extra_line;
    int first_extra_token_index;
    std::string first_extra_token;
    std::string first_extra_line_text;
    bool extra_starts_on_new_line;
  };

  auto scan_ascii_tail = [&]( const int expected_tokens ) -> ascii_tail_info_t
    {
      ascii_tail_info_t info;
      info.nonempty_lines = 0;
      info.total_tokens = 0;
      info.first_extra_line = 0;
      info.first_extra_token_index = 0;
      info.extra_starts_on_new_line = false;

      std::ifstream in3;
      gzifstream zin3;

      if ( compressed )
	zin3.open( filename );
      else
	in3.open( filename , std::ios::in );

      if ( has_header_labels )
	{
	  std::string dummy;
	  if ( compressed )
	    Helper::zsafe_getline( zin3 , dummy );
	  else
	    Helper::safe_getline( in3 , dummy );
	}

      int tokens_seen = 0;

      while ( true )
	{
	  std::string raw;

	  if ( compressed )
	    {
	      Helper::zsafe_getline( zin3 , raw );
	      if ( zin3.eof() ) break;
	    }
	  else
	    {
	      Helper::safe_getline( in3 , raw );
	      if ( in3.eof() ) break;
	    }

	  if ( Helper::trim( raw ) == "" ) continue;

	  ++info.nonempty_lines;

	  std::istringstream iss( raw );
	  std::vector<std::string> tokens;
	  std::string token;
	  while ( iss >> token ) tokens.push_back( token );

	  info.total_tokens += tokens.size();

	  if ( info.first_extra_line == 0 )
	    {
	      if ( tokens_seen >= expected_tokens )
		{
		  info.first_extra_line = info.nonempty_lines;
		  info.first_extra_line_text = raw;
		  info.extra_starts_on_new_line = true;
		  if ( tokens.size() )
		    {
		      info.first_extra_token_index = 1;
		      info.first_extra_token = tokens[0];
		    }
		}
	      else if ( tokens_seen + tokens.size() > expected_tokens )
		{
		  const int idx = expected_tokens - tokens_seen;
		  info.first_extra_line = info.nonempty_lines;
		  info.first_extra_line_text = raw;
		  info.first_extra_token_index = idx + 1;
		  info.first_extra_token = tokens[idx];
		  info.extra_starts_on_new_line = false;
		}
	    }

	  tokens_seen += tokens.size();
	}

      if ( compressed )
	zin3.close();
      else
	in3.close();

      return info;
    };

  //
  // Scan file to get number of records
  //
  
  int np = 0;
  while ( !IN1.eof() ) 
    {
      std::string line;

      if ( compressed )
	{	  
	  Helper::zsafe_getline( ZIN1 , line );	  
	  if ( ZIN1.eof() ) break;
	}
      else
	{
	  Helper::safe_getline( IN1 , line );
	  if ( IN1.eof() ) break;
	}
      
	  
      if ( line == "" ) continue;
      ++np;
    }

  // will ignore any partial records at the end of the file

  const int np_observed = np;

  int nr;

  if ( sub1 ) // special case for < 1 Hz signals
    {
      nr = np;
    }
  else
    {
      nr = sub1 ? np : np / Fs;
      np = nr * Fs;
    }
  
  if ( compressed ) 
    IN1.close();
  else
    IN1.close();

  // re-read
  std::ifstream IN2;
  gzifstream ZIN2;
  
  if ( compressed ) 
    ZIN2.open( filename );
  else
    IN2.open( filename , std::ios::in );

  // skip header?
  if ( has_header_labels ) 
    {
      std::string dummy;
      
      if ( compressed )	
	std::getline( ZIN2 , dummy );
      else
	Helper::safe_getline( IN2 , dummy );	
    }
  

  //
  // Set header
  //

  header.version = "0";
  header.patient_id = id;
  header.recording_info = "";
  header.startdate = startdate;
  header.starttime = starttime;
  header.nbytes_header = 256 + ns * 256;
  header.ns = 0; // these will be added by add_signal()
  header.ns_all = ns; // check this... should only matter for EDF access, so okay... 
  header.nr = header.nr_all = nr;  // likewise, value of nr_all should not matter, but set anyway
  header.record_duration = sub1 ? Fs : 1; // if SR < 1 Hz, make record size == Fs, so one sample per second;
  header.record_duration_tp = header.record_duration * globals::tp_1sec;

  

  //
  // create a timeline
  //

  set_edf();

  set_continuous();

  timeline.init_timeline();

  //
  // read data
  //

  logger << "  reading " << ns << " signals, " 
	 << Helper::dbl2str( header.nr * header.record_duration ) << " seconds (";
  if ( Fs_ > 0 )
    logger << np << " rows, " << np << " samples " << Fs << " Hz) from " << filename << "\n";
  else
    logger << np << " rows, " << np << " samples 1/" << Fs << " Hz) from " << filename << "\n";

  logger << "  EDF record size set to " << header.record_duration << " second(s)";
  if ( Fs_ > 0 )
    logger << " for >=1 Hz ASCII import (" << Fs << " samples/record)\n";
  else
    logger << " for sub-1 Hz ASCII import (1 sample every " << Fs << " second(s))\n";

  Data::Matrix<double> data( np , ns );

  auto strict_str2dbl = [&]( const std::string & tok , double * x ) -> bool
    {
      std::istringstream iss( tok );
      char c = 0;
      return ( iss >> *x ) && ! ( iss >> c );
    };

  int file_line = has_header_labels ? 1 : 0;

  for (int p=0; p<np; p++)
    {
      std::string raw;
      bool got_row = false;

      while ( true )
	{
	  if ( compressed )
	    {
	      Helper::zsafe_getline( ZIN2 , raw );
	      if ( ZIN2.eof() ) break;
	    }
	  else
	    {
	      Helper::safe_getline( IN2 , raw );
	      if ( IN2.eof() ) break;
	    }

	  ++file_line;
	  if ( Helper::trim( raw ) == "" ) continue;
	  got_row = true;
	  break;
	}

      if ( ! got_row )
	Helper::halt( filename + " does not contain enough non-empty data rows given parameters\n" );

      std::istringstream iss( raw );

      for (int s=0; s<ns; s++)
	{
	  std::string tok;
	  if ( ! ( iss >> tok ) )
	    Helper::halt( "ASCII import expected " + Helper::int2str( ns )
			  + " numeric columns but row " + Helper::int2str( p + 1 )
			  + " (file line " + Helper::int2str( file_line ) + ") ended at column "
			  + Helper::int2str( s + 1 ) + ":\n" + raw );

	  double x = 0;
	  if ( ! strict_str2dbl( tok , &x ) )
	    Helper::halt( "ASCII import encountered non-numeric data at row "
			  + Helper::int2str( p + 1 )
			  + " (file line " + Helper::int2str( file_line ) + "), column "
			  + Helper::int2str( s + 1 ) + ": [" + tok + "]\n" + raw );

	  data(p,s) = x;
	}
    }
  
  bool has_extra_data = false;

  if ( compressed )
    {
      std::string extra_token;
      ZIN2 >> extra_token;
      has_extra_data = ! ZIN2.fail();
    }
  else
    {
      std::string extra_token;
      IN2 >> extra_token;
      has_extra_data = ! IN2.fail();
    }

  if ( has_extra_data )
    {
      const int expected_tokens = np * ns;
      const ascii_tail_info_t tail = scan_ascii_tail( expected_tokens );

      logger << " ** warning, trailing unread data remain after ASCII import\n"
	     << "    expected non-empty data rows : " << np << "\n"
	     << "    observed non-empty data rows : " << np_observed << "\n"
	     << "    expected numeric values      : " << expected_tokens << " (" << np << " rows x " << ns << " channels)\n"
	     << "    observed numeric values      : " << tail.total_tokens << "\n";

      if ( tail.first_extra_line )
	{
	  logger << "    first unread data row        : " << tail.first_extra_line << "\n"
		 << "    extra data begin             : "
		 << ( tail.extra_starts_on_new_line ? "at start of that row" : "within that row" ) << "\n";
	  if ( tail.first_extra_token != "" )
	    logger << "    first unread token           : column " << tail.first_extra_token_index
		   << " = " << tail.first_extra_token << "\n";
	  logger << "    unread row text              : " << tail.first_extra_line_text << "\n";
	}
      else
	logger << "    unable to localise first unread row on rescan\n";
    }
  
  // should now be end of file...

  if ( compressed )
    ZIN2.close();
  else
    IN2.close();


  //
  // resize data[][], by adding empty records
  //

  for (int r=0;r<nr;r++)
    {
      edf_record_t record( this ); 
      records.insert( std::map<int,edf_record_t>::value_type( r , record ) );
    }

  //
  // add signals (this populates channel-specific 
  //
  
  for (int s=0;s<ns;s++)
    add_signal( labels[s] , sub1 ? -1 : Fs , *data.col(s).data_pointer() );

  return true;
}



bool edf_t::attach( const std::string & f , 
		    const std::string & i , 
		    const std::set<std::string> * inp_signals ,
		    const bool silent )
{
  return attach( f , i , inp_signals , NULL , silent );
}

bool edf_t::attach( const std::string & f ,
		    const std::string & i ,
		    const std::set<std::string> * inp_signals ,
		    const std::set<std::string> * inp_signals_drop ,
		    const bool silent )
{

  if ( has_lsf() && Helper::file_extension( f , "lsf" ) )
    return attach_lsf( f , i , inp_signals , inp_signals_drop , silent );

  //
  // Store filename and ID
  //
  
  // expand() expands out any ~/ notation to full path
  filename = Helper::expand( f ) ;

  id = i; 

  //
  // EDF or EDFZ or EDFZ2 (un-indexed)?
  //
  
  file = NULL; 
  
  edfz = NULL;
  
  edfz2 = NULL;
  
  const bool edfz_mode = Helper::file_extension( filename , "edfz" );
  const bool edfz2_mode = Helper::file_extension( filename , "edf.gz" );
  
  //
  // Attach the file
  //
  
  if ( ! edfz_mode && ! edfz2_mode )
    {
      if ( ( file = LunaIO::fopen_utf8( filename , "rb" ) ) == NULL )
	{
	  file = NULL;
	  return Helper::vmode_halt( "could not open specified EDF: " + filename );
	}
    }
  else
    {

      if ( edfz2_mode )
	{
	  
	  edfz2 = new edfz2_t;
	  
	  if ( ! edfz2->open_for_reading( filename ) )
	    {
	      delete edfz2;
	      edfz2 = NULL;
	      return Helper::vmode_halt( "could not open specified EDFZ: " + filename );	  
	    }
	}
      else // legacy
	{
	  
	  edfz = new edfz_t;
	  
      // This validates the embedded index and obtains the record metadata.
	  if ( ! edfz->open_for_reading( filename ) ) 
	    {
	      delete edfz;
	      edfz = NULL;
	      return Helper::vmode_halt( "could not open specified EDFZ: " + filename );
	    }
	}
    }

  
  //
  // Does this look like a valid EDF (i.e. at least contains a header?)
  //
  
  uint64_t fileSize = 0 ; 

  // for EDF
  if ( file ) 
    {

      fileSize = edf_t::get_filesize( file );
      
      if ( fileSize < 256 ) 
	return Helper::vmode_halt( "corrupt EDF, file < header size (256 bytes): " + filename );
    }
  else
    {
      // Indexed EDFZ validates its preamble, embedded index and chunks while
      // opening.  The gzip path remains a sequential stream.
    }


  //
  // Read and parse the EDF header (from either EDF or EDFZ) extract
  // signal codes store so we know how to read records
  //

  inp_signals_n = header.read( file , edfz , edfz2, inp_signals , inp_signals_drop );


  //
  // check that a problem was not detected when reading header (i.e. if truncated)
  //
  
  if ( globals::problem ) return false; 
  
  //
  // anon header info?
  //

  if ( globals::anon )
    {
      // ID, recording info and startdate --> NULL 
      header.patient_id = header.edfplus ? "X X X X" : ".";
      header.recording_info = header.edfplus ? "Startdate X X X X" : ".";
      header.startdate = "01.01.85";
    }

  //
  // force EDF start times/dates
  //

  if ( globals::force_starttime != "" )
    {
      header.starttime = globals::force_starttime;
      logger << "  forced start-time to " << header.starttime << "\n";
    }
  
  if ( globals::force_startdate != "" )
    {
      header.startdate = globals::force_startdate;
      logger << "  forced start-date to " << header.startdate << "\n";
    }


  //
  // Swap out any signal label aliases at this point
  //
  
  swap_in_aliases();

  //
  // EDF+ requires a time-track
  //
  
  if ( header.edfplus && header.time_track() == -1 ) 
    {
      if ( !header.continuous ) 
	return Helper::vmode_halt( "EDF+D with no time track" );
      
      logger << " EDF+C [" << filename << "] did not contain any time-track: adding...\n";
      
      add_time_track();

    }

  //
  // Record details about byte-size of header/records
  //
  
  header_size = 256 + header.ns_all * 256;
  
  record_size = 0;
  
  for (int s=0;s<header.ns_all;s++)
    record_size += 2 * header.n_samples_all[s] ; // 2 bytes each

  if ( edfz && ! edfz2_mode ) 
    {
      if ( record_size != edfz->record_size )
	{
	  logger << "  EDFZ idx record size = " << edfz->record_size << "\n"
		 << "  EDF record size = " << record_size << "\n";

	  return Helper::vmode_halt( "internal error, different record size in EDFZ header versus index" );
	}
    }
  


  //
  // Check remaining file size, based on header information
  //    
  
  if ( file ) 
    {

      uint64_t implied = (uint64_t)header_size + (uint64_t)header.nr_all * record_size;

      if ( fileSize != implied ) 
	{
	  
	  std::stringstream msg;

	  if ( globals::validation_mode )
	    return Helper::vmode_halt( "corrupt EDF: expecting " + Helper::int2str( implied ) 
				       + " but observed " + Helper::int2str( fileSize )
				       + " bytes: " + filename  );

	  // else give more verbose output (and a chance to fix) 

	  msg << "\ndetails:\n"
	      << "  header size ( = 256 + # signals * 256 ) = " << header_size << "\n"
	      << "  num signals = " << header.ns_all << "\n"	      
	      << "  record size = " << record_size << "\n"
	      << "  number of records = " << header.nr_all << "\n"
	      << "  implied EDF size from header = "
	      << header_size << " + " << record_size << " * " << header.nr_all << " = " << implied << "\n\n"	      
	      << "  assuming header correct, implies the file has "
	      <<  (double)(fileSize-header_size)/(double)record_size - (double)(implied-header_size)/(double)record_size 
	      << " records too many\n"
	      << "  (where one record is " << header.record_duration << " seconds)\n";
	  
	  if ( ! globals::autofix_edf )
	    {
	      msg << "\nIF you're confident about the remaining data you can add the option:\n\n"
		  << "    luna s.lst fix-edf=T ... \n\n"
		  << "  to attempt to fix this.  This may be appropriate under some circumstances, e.g.\n"
		  << "  if just the last one or two records were clipped.  However, if other EDF header\n"
		  << "  information is incorrect (e.g. number of signals, sample rates), then you'll be\n"
		  << "  dealing with GIGO... so be sure to carefully check all signals for expected properties;\n"
		  << "  really you should try to determine why the EDF was invalid in the first instance, though\n";
	      
	      Helper::halt( "corrupt EDF: expecting " + Helper::int2str(implied) 
			    + " but observed " + Helper::int2str( fileSize) + " bytes: " + filename +  msg.str() );
	    }
	  else
	    {
	      logger << "  warning: EDF has incorrect file size given header information:\n"
		     << msg.str() << "\n";
	      
	      int nr_from_data = floor( (fileSize-header_size)/(double)record_size );
	      
	      logger << "  attempting to fix this, changing the header number of records from " << header.nr_all
		     << " to " << nr_from_data << " ... good luck!\n";
	      
	      // update EDF header internally.
	      header.nr_all = header.nr = nr_from_data;
	      	      
	    }

	  
	}
    }



  //
  // Preload gzip and honor the explicit stream-read option for ordinary EDF.
  // Indexed EDFZ keeps timestamps/annotations in its embedded index and can
  // therefore read records lazily.
  //
  
  if ( edfz2_mode || globals::edf_stream_read )
    {
      stream_read();
    }
  
  
  //
  // Create timeline (relates time-points to records and vice-versa)
  // Here we assume a continuous EDF, but timeline is set up so that 
  // this need not be the case
  //

  timeline.init_timeline();

  //
  // Store original last point
  //

  header.last_time_point_tp_orig = timeline.last_time_point_tp;
  
  
  //
  // Output some basic information
  //

  if ( ! silent ) 
    {
    
      // if printing this info in API mode, we will not have shown the ID and a nice separator, so add here
      
      if ( globals::api_mode )
	logger << "___________________________________________________________________\n"
	       << "Processing: " << id << " | " << filename << "\n";
	  
      logger << " duration " << Helper::timestring( timeline.total_duration_tp , '.' , false )  // not fractional
	     << ", " << timeline.total_duration_tp * globals::tp_duration << "s";
      
      clocktime_t et( header.starttime );
      
      if ( et.valid )
	{
	  // nb. going to one past end:
	  double time_sec = ( (timeline.last_time_point_tp+1LLU) * globals::tp_duration ) ;
	  et.advance_seconds( time_sec );
	  logger << " | time " << header.starttime << " - " << et.as_string() ;
	}

      logger << " | date " << header.startdate;
      logger << "\n";
      
      //	 << " hms, last time-point " << Helper::timestring( ++timeline.last_time_point_tp ) << " hms after start\n";
      
      if ( globals::verbose )
	logger << "  " << header.nr_all  << " records, each of " << header.record_duration << " second(s)\n";
      
      logger << "\n signals: " << header.ns << " (of " << header.ns_all << ") selected ";
      
      if ( header.edfplus & header.continuous ) 
	logger << "in an EDF+C file" ;
      else if ( header.edfplus & ! header.continuous ) 
	logger << "in an EDF+D file" ;
      else
	logger << "in a standard EDF file" ;

      for (int s=0;s<header.ns;s++) 
	logger << ( s % 8 == 0 ? "\n  " : " | " ) << header.label[s]; 
      logger << "\n";
    }
  
  return true;
  
}



void edf_t::swap_in_aliases()
{

  // simply get a wildcard-ed signal_list_t
  // as this process of searching for all signals also 
  // swaps in the alias and updates the EDF header
  
  signal_list_t dummy = header.signal_list( "*" );
  
}


static bool resolve_sample_interval( const edf_t & edf , int signal , uint64_t start , uint64_t stop ,
                                     int & start_record , int & start_sample ,
                                     int & stop_record , int & stop_sample )
{
  //
  // Ensure we are within bounds
  //

  const uint64_t tail_tp1 = edf.timeline.last_time_point_tp + 1LLU;

  if ( start >= tail_tp1 )
    {
      if ( luna_re_debug_enabled() )
        std::cerr << "[LUNA_RE_DEBUG] fixedrate_signal(): start beyond tail"
                  << " sig=" << edf.header.label[ signal ]
                  << " start=" << start
                  << " stop=" << stop
                  << " tail_tp1=" << tail_tp1
                  << " continuous=" << edf.header.continuous
                  << "\n";
      return false;
    }

  if ( stop > tail_tp1 )
    stop = tail_tp1;

  if ( start >= stop )
    {
      if ( luna_re_debug_enabled() )
        std::cerr << "[LUNA_RE_DEBUG] fixedrate_signal(): empty after tail clamp"
                  << " sig=" << edf.header.label[ signal ]
                  << " start=" << start
                  << " stop=" << stop
                  << " tail_tp1=" << tail_tp1
                  << " continuous=" << edf.header.continuous
                  << "\n";
      return false;
    }

  //
  // First, determine which records are being requested
  //

  const uint64_t n_samples_per_record = edf.header.n_samples[signal];


  bool okay = edf.timeline.interval2records( interval_t( start , stop ) ,
					 n_samples_per_record ,
					 &start_record, &start_sample ,
					 &stop_record, &stop_sample );

  // std::cout << " PULL " << start << " " << stop << "\n";
  // std::cout << " okay = start " << okay << " " << start_record << " " << start_sample << "\n";
  // std::cout << " okay = stop  " << okay << " " << stop_record << " " << stop_sample << "\n";

  //
  // If the interval is too small (or is applied to a signal with a low sampling rate)
  // we might not find any sample-points in this region.   Not an error per se, but flag
  // (we have to check that all downstream functons will play nicely with an empty set being returned)
  //

  if ( ! okay )
    {
      if ( ! globals::api_mode )
	{
	  // give a more specific hint for sub-1 Hz signals: the epoch must span at least one sample
	  const double sr = edf.header.record_duration_tp > 0
	    ? (double)n_samples_per_record * globals::tp_1sec / (double)edf.header.record_duration_tp
	    : 0.0;
	  if ( sr > 0 && sr < 1.0 )
	    {
	      const double interval_sec = (double)(stop - start) / (double)globals::tp_1sec;
	      logger << " ** warning ... empty interval for low-SR signal ("
		     << sr << " Hz; sample period = " << (1.0/sr) << "s): "
		     << "sampling rate must be >= 1/epoch_length"
		     << ( interval_sec > 0 ? " (i.e. >= " + Helper::dbl2str( 1.0/interval_sec ) + " Hz for a "
			  + Helper::dbl2str( interval_sec ) + "s epoch)" : "" )
		     << "\n";
	    }
	  else
	    logger << " ** warning ... empty intervals returned (check intervals/sampling rates)\n";
	}
      return false; // i.e. empty
    }


  return true;
}

std::vector<double> edf_t::fixedrate_signal( uint64_t start ,
					     uint64_t stop ,
					     const int signal ,
					     const int downsample ,
					     std::vector<uint64_t> * tp ,
					     std::vector<int> * rec ,
					     std::vector<int> * smp ,
					     std::vector<int16_t> * ddata )
{

  std::vector<double> ret;

  if ( tp != NULL )
    tp->clear();

  if ( rec != NULL )
    rec->clear();

  if ( smp != NULL )
    smp->clear();

  if ( ddata != NULL )
    ddata->clear();

  int start_record, stop_record, start_sample, stop_sample;
  if ( ! resolve_sample_interval( *this , signal , start , stop ,
                                  start_record , start_sample , stop_record , stop_sample ) )
    return ret;
  const uint64_t n_samples_per_record = header.n_samples[signal];

  if ( dense_samples )
    {
      if ( downsample != 1 || ddata || globals::read_digital_values ||
           header.is_annotation_channel( signal ) )
        Helper::halt( "sample-store=dense does not support this slice request" );
      size_t count = 0;
      const double * values = dense_samples->slice( signal , start_record , start_sample , stop_record , stop_sample , ret , count );
      if ( count && values != ret.data() ) ret.assign( values , values + count );
      if ( tp || rec || smp )
        for ( int r = start_record; r != -1 && r <= stop_record; r = timeline.next_record( r ) )
          {
            const int first = r == start_record ? start_sample : 0;
            const int last = r == stop_record ? stop_sample : n_samples_per_record - 1;
            for ( int i = first; i <= last; ++i )
              {
                if ( tp ) tp->push_back( timeline.timepoint( r , i , n_samples_per_record ) );
                if ( rec ) rec->push_back( r );
                if ( smp ) smp->push_back( r * n_samples_per_record + i );
              }
          }
      return ret;
    }

  //
  // Ensure that these records are loaded into memory
  // (if they are already, they will not be re-read)
  //
  
  bool successful_read = read_records( start_record , stop_record );

  // sets problem flag
  if ( ! successful_read )
    {
      bool retval = Helper::vmode_halt( "problem reading EDF records" );
      return ret; // empty
    }
  
  //
  // Copy data into a single vector
  //
 
  double bitvalue = header.bitvalue[ signal ];
  double offset   = header.offset[ signal ];

  int r = start_record;

  while ( r <= stop_record )
    {

      //std::cout << " r = " << r << " " << stop_record << " " << n_samples_per_record << "\n";
      
      const edf_record_t * record = &(records.find( r )->second);
      
      const int start = r == start_record ? start_sample : 0 ;
      // std::cout << " n_samples_per_record = " << n_samples_per_record << "\n";
      // std::cout << " n_samples_per_record = " << n_samples_per_record -1 << "\n";
      // std::cout << " stop_sample = " << stop_sample << "\n";
      const int stop  = r == stop_record  ? stop_sample  : n_samples_per_record - 1;

      //      std::cout << " st/st " << start << " " << stop << "\n";
      
      for (int s=start;s<=stop;s+=downsample)
	{
	  
	  if ( tp != NULL ) 
	    tp->push_back( timeline.timepoint( r , s , n_samples_per_record ) );
	  if ( rec != NULL ) 
	    rec->push_back( r );
	  if ( smp != NULL )
	    smp->push_back( r * n_samples_per_record + s );
	  
	  // just return digital values separately...
	  if ( ddata != NULL )
	    ddata->push_back( record->data[ signal ][ s ] );
	  else if ( globals::read_digital_values ) // return digital to standard vector
	    ret.push_back( record->data[ signal ][ s ] );
	  else // ... or convert from digital to physical on-the-fly
	    ret.push_back( edf_record_t::dig2phys( record->data[ signal ][ s ] , bitvalue , offset ) );	  
	}
      
      r = timeline.next_record(r);
      if ( r == -1 ) break;
    }
  
  // will be length==0 if digital == T 
  return ret;  
}



//
// Functions to write an EDF
//


bool edf_header_t::write( FILE * file , const std::vector<int> & ch2slot )
{

  // new number of channels (might be less than original)

  const int ns2 = ch2slot.size();

  // regarding the nbytes_header variable, although we don't really
  // use it, still ensure that it is properly set (i.e. we may have
  // added/removed signals, so we need to update before making the EDF)
  
  const int nbytes_header2 = 256 + ns2 * 256;
  
  writestring( version , 8 , file );
  writestring( patient_id , 80 , file );
  writestring( recording_info , 80 , file );
  writestring( startdate , 8 , file );
  writestring( starttime , 8 , file );
  writestring( nbytes_header2 , 8 , file );
  fwrite( reserved.data() , 1 , 44 , file );
  writestring( nr , 8 , file );
  writestring( record_duration , 8 , file );
  writestring( ns2 , 4 , file );

  // for each of 'ns2' signals
  
  for (int s=0;s<ns2;s++)
    writestring( label[ ch2slot[s] ], 16, file );
  
  for (int s=0;s<ns2;s++)
    writestring( transducer_type[ch2slot[s]], 80, file );

  for (int s=0;s<ns2;s++)
    writestring( phys_dimension[ch2slot[s]], 8, file );

  for (int s=0;s<ns2;s++)
    writestring( physical_min[ch2slot[s]], 8, file );

  for (int s=0;s<ns2;s++)
    writestring( physical_max[ch2slot[s]], 8, file );

  for (int s=0;s<ns2;s++)
    writestring( digital_min[ch2slot[s]], 8, file );

  for (int s=0;s<ns2;s++)
    writestring( digital_max[ch2slot[s]], 8, file );

  for (int s=0;s<ns2;s++)
    writestring( prefiltering[ch2slot[s]], 80, file );

  for (int s=0;s<ns2;s++)
    writestring( n_samples[ch2slot[s]], 8, file );
  
  for (int s=0;s<ns2;s++)
    writestring( signal_reserved[ch2slot[s]], 32, file );
  
  return true;
}

bool edf_header_t::write( edfz_t * edfz , const std::vector<int> & ch2slot )
{
  const int ns2 = ch2slot.size();
  const int nbytes_header2 = 256 + ns2 * 256;

  edfz->writestring( version , 8 );
  edfz->writestring( patient_id , 80 );
  edfz->writestring( recording_info , 80 );
  edfz->writestring( startdate , 8 );
  edfz->writestring( starttime , 8 );
  edfz->writestring( nbytes_header2 , 8 );
  edfz->write( (byte_t*)reserved.data() , 44 );
  edfz->writestring( nr , 8 );
  edfz->writestring( record_duration , 8 );
  edfz->writestring( ns2 , 4 );

  for (int s=0;s<ns2;s++) edfz->writestring( label[ch2slot[s]], 16 );
  for (int s=0;s<ns2;s++) edfz->writestring( transducer_type[ch2slot[s]], 80 );
  for (int s=0;s<ns2;s++) edfz->writestring( phys_dimension[ch2slot[s]], 8 );
  for (int s=0;s<ns2;s++) edfz->writestring( physical_min[ch2slot[s]], 8 );
  for (int s=0;s<ns2;s++) edfz->writestring( physical_max[ch2slot[s]], 8 );
  for (int s=0;s<ns2;s++) edfz->writestring( digital_min[ch2slot[s]], 8 );
  for (int s=0;s<ns2;s++) edfz->writestring( digital_max[ch2slot[s]], 8 );
  for (int s=0;s<ns2;s++) edfz->writestring( prefiltering[ch2slot[s]], 80 );
  for (int s=0;s<ns2;s++) edfz->writestring( n_samples[ch2slot[s]], 8 );
  for (int s=0;s<ns2;s++) edfz->writestring( signal_reserved[ch2slot[s]], 32 );

  return true;
}

bool edf_header_t::write( edfz2_t * edfz , const std::vector<int> & ch2slot )
{
  
  // new number of channels (might be less than original)

  const int ns2 = ch2slot.size();
  
  // regarding the nbytes_header variable, although we don't really
  // use it, still ensure that it is properly set (i.e. we may have
  // added/removed signals, so we need to update before making the EDF
  const int nbytes_header2 = 256 + ns2 * 256;
  
  edfz->writestring( version , 8 );
  edfz->writestring( patient_id , 80 );
  edfz->writestring( recording_info , 80 );
  edfz->writestring( startdate , 8 );
  edfz->writestring( starttime , 8 );
  edfz->writestring( nbytes_header2 , 8 );
  edfz->write( (byte_t*)reserved.data() , 44 );
  edfz->writestring( nr , 8 );
  edfz->writestring( record_duration , 8 );
  edfz->writestring( ns2 , 4 ); // ns2

  // for each of 'ns2' signals
  
  for (int s=0;s<ns2;s++)
    edfz->writestring( label[ch2slot[s]], 16 );
  
  for (int s=0;s<ns2;s++)
    edfz->writestring( transducer_type[ch2slot[s]], 80 );

  for (int s=0;s<ns2;s++)
    edfz->writestring( phys_dimension[ch2slot[s]], 8 );

  for (int s=0;s<ns2;s++)
    edfz->writestring( physical_min[ch2slot[s]], 8 );

  for (int s=0;s<ns2;s++)
    edfz->writestring( physical_max[ch2slot[s]], 8 );

  for (int s=0;s<ns2;s++)
    edfz->writestring( digital_min[ch2slot[s]], 8  );

  for (int s=0;s<ns2;s++)
    edfz->writestring( digital_max[ch2slot[s]], 8 );

  for (int s=0;s<ns2;s++)
    edfz->writestring( prefiltering[ch2slot[s]], 80 );

  for (int s=0;s<ns2;s++)
    edfz->writestring( n_samples[ch2slot[s]], 8 );
  
  for (int s=0;s<ns2;s++)
    edfz->writestring( signal_reserved[ch2slot[s]], 32 );
  
  return true;
}





bool edf_record_t::write( FILE * file , const std::vector<int> & ch2slot )
{

  const int ns2 = ch2slot.size();

  for (int s2=0; s2 < ns2; s2++)
    {
      // get actual from-slot 
      const int s = ch2slot[s2];

      const int nsamples = edf->header.n_samples[s];

      //
      // Normal data channel
      //

      if ( edf->header.is_data_channel(s) )
	{
	  for (int j=0;j<nsamples;j++)
	    {	  
	      char a , b;
	      dec2tc( data[s][j] , &a, &b );	  
	      fputc( a , file );
	      fputc( b , file );
	    }
	}
      
      //
      // EDF Annotations channel
      //
      
      if ( edf->header.is_annotation_channel(s) )
	{
	  for (int j=0;j< 2*nsamples;j++)
	    {	  	      
	      char a = j >= data[s].size() ? '\x00' : data[s][j];	      
	      fputc( a , file );
	    }
	}
    
    }

  return true;
}


bool edf_record_t::write( edfz_t * edfz , const std::vector<int> & ch2slot )
{
  
  const int ns2 = ch2slot.size();
  
  for (int s2=0; s2 < ns2; s2++)
    {
      
      const int s = ch2slot[s2];

      const int nsamples = edf->header.n_samples[s];

      //
      // Normal data channel
      //

      if ( edf->header.is_data_channel(s) )
	{  
	  std::vector<char> d( 2 * nsamples );
	  
	  for (int j=0;j<nsamples;j++)
	    dec2tc( data[s][j] , &(d)[2*j], &(d)[2*j+1] );	  

	  edfz->write( (byte_t*)&(d)[0] , 2 * nsamples );
	  
	}
      
      //
      // EDF Annotations channel
      //
      
      if ( edf->header.is_annotation_channel(s) )
	{      	  	  

	  std::vector<char> d( 2 * nsamples );

	  for (int j=0;j< 2*nsamples;j++)
	    {	  	      
	      char a = j >= data[s].size() ? '\x00' : data[s][j];	      
	      d[j] = a;
	    }
	  
	  edfz->write( (byte_t*)&(d)[0] , 2 * nsamples ); 
	  
	}
    
    }

  return true;
}

bool edf_record_t::write( edfz2_t * edfz2 , const std::vector<int> & ch2slot )
{
  
  const int ns2 = ch2slot.size();
  
  for (int s2=0; s2 < ns2; s2++)
    {
      
      const int s = ch2slot[s2];

      const int nsamples = edf->header.n_samples[s];

      //
      // Normal data channel
      //

      if ( edf->header.is_data_channel(s) )
	{  
	  std::vector<char> d( 2 * nsamples );
	  
	  for (int j=0;j<nsamples;j++)
	    dec2tc( data[s][j] , &(d)[2*j], &(d)[2*j+1] );	  

	  edfz2->write( (byte_t*)&(d)[0] , 2 * nsamples );
	  
	}
      
      //
      // EDF Annotations channel
      //
      
      if ( edf->header.is_annotation_channel(s) )
	{      	  	  

	  std::vector<char> d( 2 * nsamples );

	  for (int j=0;j< 2*nsamples;j++)
	    {	  	      
	      char a = j >= data[s].size() ? '\x00' : data[s][j];	      
	      d[j] = a;
	    }
	  
	  edfz2->write( (byte_t*)&(d)[0] , 2 * nsamples ); 
	  
	}
    
    }

  return true;
}


bool  edf_t::is_actually_standard_edf()
{
  if ( ! header.edfplus ) return true;
  
  // EDF Annotations (other than time track)?
  if ( has_edf_annots ) return false;

  // discontinuous?
  if ( is_actually_discontinuous() ) return false;
  
  return true;
}


bool edf_t::is_actually_discontinuous() 
{

  // definitely continuous
  if ( header.continuous ) return false;
  
  // otherwise, check whether any gaps actually present 
  // (i.e. versus start/end missing, which Luna will still treat
  // as 'discontinuous' for internal reasons
  
  int num_segments = 0;

  int r = timeline.first_record();
  
  uint64_t tp0 = timeline.rec2tp[r];

  uint64_t tp_start = tp0;  

  while ( r != -1 )
    {
      
      // next record
      r = timeline.next_record( r );
      
      // start of this next record
      uint64_t tp;

      bool segend = false;
      
      // end?
      if ( r == -1 )
	{
	  // make this the 'previous'
	  tp0 = tp;
	  segend = true;
	}
      else
	{
	  tp = timeline.rec2tp[r] ;
	  // discontinuity / end of segment?
	  // allow for minor round, must be within
	  // 1/10,000th of a second
	  // 0.0001 * 1e9 =  1e+05 tps
	  uint64_t len = tp - tp0;
	  uint64_t dif = len > header.record_duration_tp ? len - header.record_duration_tp : header.record_duration_tp - len ; 
	  segend = dif > 10000LLU;
	}
      
      // record this segment 
	   
      if ( segend )
	{
	  ++num_segments ;	  
	  // current point becomes start of the next segment
	  tp_start = tp;	  
	}      
      // current point becomes the last one, for next lookup
      tp0 = tp;
    }
  
  // is this discontinuous?
  return num_segments > 1;
      
}


bool edf_t::write( const std::string & f , bool as_edfz , int write_as_edf , bool always_edfd , const std::vector<int> * p_ch2slot )
{

  // write_as_edf 0   -- no, do not force as EDF
  //              1   -- yes, force as EDF but reset start time (and perhaps date)
  //              2   -- yes, force as EDF and set starttime to NULL (00.00.00) w/ message
  
  //
  // Is this EDF+ truly discontinuous?  i.e. a discontinuous flag is
  // set after any RESTRUCTURE We'll keep this as is here, but for the
  // purpose of WRITE-ing an EDF+ (only), we'll first check whether it
  // is truly discontinuous (i.e. versus only the start/end was
  // removed).
  //
  //  If always_edfd == T, do not make this change from EDF+D -->
  //  EDF+C when writing however.  i.e. this may be desirable if we
  //  want offset times always from the EDF+D start
  //

  bool actually_EDFD = is_actually_discontinuous();
  
  bool make_EDFC = (!always_edfd) && (!header.continuous) && (! actually_EDFD ); 

  bool actually_EDF = is_actually_standard_edf();

  if ( actually_EDF && actually_EDFD )
    Helper::halt( "internal error in write() when determining EDF type" );

  if ( actually_EDFD )
    logger << "  data are truly discontinuous\n";
  else
    logger << "  data are not truly discontinuous\n";
  
  //
  // Reset start-time to NULL (i.e. to writing as standard EDF but is
  // actually discontinuous, then) clocktimes will not make sense
  //
  
  bool null_starttime = write_as_edf == 2 && actually_EDFD; 


  //
  // Force as standard EDF? 
  //

  if ( ( write_as_edf || actually_EDF ) && ! always_edfd ) 
    {
      logger << "  writing as a standard EDF\n";
      set_edf();
    }

  //
  // Deal with start time?  If writing as a truly discontinuous EDF+D, then
  // keep start-time as is (i.e. first epoch might not be 0 seconds).  But if
  // writing as a EDF+C, then make start time == first record (or even if EDF
  // unless we are told otherwise) 
  //
    
  if ( null_starttime ) 
    {
      logger << "  setting EDF starttime to null (00.00.00)\n";
      header.starttime = "00.00.00";
    }
  else if ( write_as_edf == 1 || make_EDFC )  // no changes for EDF+D
    {      
      reset_start_time();
    }
  
  
  //
  // By default, ch2slot will be 0,1,2,...,ns-1   i.e. a straight mapping/ordering of all channels
  //   when writing header and records, we iterate over ch2slot rather than 0..ns-1 however, 
  //   i.e. to allow scenario where we want a reduced set, or a different ordering
  //   this is passed in via the `channels` option of WRITE
  //    where proc_write() will first have checked that all channels actually existed
  //    and will have mapped to the slot numbers.  Therefore, at this point we can
  //    always assume that this will be valid
  //

  
  std::vector<int> ch2slot;

  // a pre-specified channel list?
  if ( p_ch2slot != NULL ) 
    ch2slot = *p_ch2slot;
  else
    {
      // if channels not explicitly specified
      // just take all, in the order they are already in
      for (int s=0; s<header.ns; s++)
	ch2slot.push_back(s);

    }
  
  const int ns2 = ch2slot.size();
  
  if ( ns2 == 0 )
    {
      logger << "  *** no channels to write to a new EDF... bailing\n";
      return false;
    }
  else
    logger << "  writing " << ns2 << " channels\n";
  
  
  //
  // Write to file
  //

  if ( f == filename )
    Helper::halt( "cannot overwrite an existing file: " + filename );

  filename = f;

  if ( ! as_edfz ) 
    {

      FILE * outfile = NULL;
      
      if ( ( outfile = LunaIO::fopen_utf8( filename , "wb" ) ) == NULL )
	{
	  logger << " ** could not open " << filename << " for writing **\n";
	  return false;
	}

      // temporarily change, just for benefit of written header 
      if ( make_EDFC ) set_continuous();

      // write header
      header.write( outfile , ch2slot );

      // change back if needed, as subsequent commands after will be happier
      if ( make_EDFC ) set_discontinuous();

      int r = timeline.first_record();
      while ( r != -1 ) 
	{
	  // we may need to load this record, before we can write it
	  if ( ! loaded( r ) )
	    {
	      edf_record_t record( this ); 
	      record.read( r );
	      records.insert( std::map<int,edf_record_t>::value_type( r , record ) );	      
	    }
	  
	  records.find(r)->second.write( outfile , ch2slot );
	  
	  r = timeline.next_record(r);
	}
      
      fclose(outfile);
    }

  //
  // Self-contained, indexed .edfz
  //

  else 
    {

      edfz_t edfz;

      if ( ! edfz.open_for_writing( filename ) )
	{
	  logger << " ** could not open " << filename << " for writing **\n";
	  return false;
	}

      
      if ( make_EDFC ) set_continuous();

      // Write the EDF header verbatim; the embedded index is finalized after
      // all compressed record chunks have been written.
      header.write( &edfz , ch2slot );

      if ( make_EDFC ) set_discontinuous();

      
      int r = timeline.first_record();
      int output_record = 0;
      while ( r != -1 ) 
	{
	  
	  // we may need to load this record, before we can write it
	  if ( ! loaded( r ) )
	    {
	      edf_record_t record( this ); 
	      record.read( r );
	      records.insert( std::map<int,edf_record_t>::value_type( r , record ) );	      
	    }
	  

      std::vector<std::string> raw_annots;
	  for ( int s2 = 0; s2 < ch2slot.size(); ++s2 )
	    {
	      const int s = ch2slot[s2];
	      if ( ! header.is_annotation_channel( s ) ) continue;

	      const std::vector<int16_t> & a = records.find(r)->second.data[s];
      std::string raw_annot( 2 * header.n_samples[s] , '\0' );
      for ( int j = 0; j < raw_annot.size() && j < a.size(); ++j )
		raw_annot[j] = (char)a[j];
      raw_annots.push_back( raw_annot );
	    }
	  // Records may retain their original record IDs after RE, but EDFZ
	  // stores them contiguously in output order.  For EDF+D, use the
	  // timestamp encoded in the source EDF time-track.  This is the
	  // authoritative post-RE timestamp and preserves fractional starts
	  // (e.g. 0.431641 s); timeline.timepoint(r) can be normalized after
	  // restructuring and must not be used for the serialized EDFZ index.
	  uint64_t output_tp = timeline.timepoint( r );
	  if ( header.edfplus && ! header.continuous && file != NULL )
	    output_tp = timepoint_from_EDF( r );
	  edfz.add_index( output_record, 0, output_tp, raw_annots );

	  // now write to the .edfz
	  records.find(r)->second.write( &edfz , ch2slot );
	  
	  // next record
	  ++output_record;
	  r = timeline.next_record(r);
	}
      

      //
      // All done
      //

      edfz.close();


    }
  
  logger << "  saved new EDF" 
	 << ( header.edfplus ? ( make_EDFC ? "+C" : "+D" ) : "" )        
	 << ", " << filename << "\n";
    
  return true;
}




void edf_t::drop_signal( const int s )
{

  if ( s < 0 || s >= header.ns ) return;  
  --header.ns;

  // need to track whether this signal was in the list of signals to be read from the original file
  //  -- it needn't be, i.e. if a new channel has been created
  //  -- but if it is, we need to know this when we subsequently read in
  //     new data from disk

  // i.e. it is not whether it was on disk per se, it is whether it would have been included
  //      via an initial sig= specification, i.e. inp_signals for edf_t::attach()
  //      so then we can remove it from edf.inp_signals_n[]
  

  // get original signal slot number (-1 if not present)
  int os = header.original_signal( header.label[ s ] ) ;

  // alter header
  header.label.erase( header.label.begin() + s );
  header.annotation_channel.erase( header.annotation_channel.begin() + s );
  header.transducer_type.erase( header.transducer_type.begin() + s );
  header.phys_dimension.erase( header.phys_dimension.begin() + s );
  header.physical_min.erase( header.physical_min.begin() + s );
  header.physical_max.erase( header.physical_max.begin() + s );
  header.digital_min.erase( header.digital_min.begin() + s );
  header.digital_max.erase( header.digital_max.begin() + s );
  header.orig_physical_min.erase( header.orig_physical_min.begin() + s );
  header.orig_physical_max.erase( header.orig_physical_max.begin() + s );
  header.orig_digital_min.erase( header.orig_digital_min.begin() + s );
  header.orig_digital_max.erase( header.orig_digital_max.begin() + s );
  header.prefiltering.erase( header.prefiltering.begin() + s );
  header.n_samples.erase( header.n_samples.begin() + s );
  header.signal_reserved.erase( header.signal_reserved.begin() + s );
  header.bitvalue.erase( header.bitvalue.begin() + s );
  header.offset.erase( header.offset.begin() + s );
  
  // remove from 'primary input' list (i.e. which is used
  // when reading a new record;  these signal numbers
  // are in the original (EDF-based) counting scheme
  
  if ( os != -1 ) // i.e. present in original signal list
    {
      // use key-based erase (safe if already absent, e.g. channel was dropped
      // then re-created under the same name and dropped again)
      inp_signals_n.erase( os );
    }
  
  // need to remake label2header
  header.label2header.clear();
  for (int l=0;l<header.label.size();l++)     
    if ( header.is_data_channel(l) ) 
      header.label2header[ Helper::toupper( header.label[l] ) ] = l;      
  
  if ( dense_samples ) dense_samples->drop( s );

  // records
  int r = timeline.first_record();
  while ( r != -1 )
    {
      if ( records.find(r) != records.end() ) 
	records.find(r)->second.drop(s);
      r = timeline.next_record(r);
    }

  // reset/clear time-track?
  // do not touch t_track_edf_offset, as that should be fixed
  // w.r.t actual file
  if ( header.t_track != -1 ) 
    {
      header.t_track = -1;
      for (int i=0; i<header.annotation_channel.size() ;i++)
	if ( header.annotation_channel[i] )
	  {
	    header.t_track = i;
	    break;
	  }
    }
    
}

void edf_record_t::drop( const int s )
{
  data[ s ].clear();
  data.erase( data.begin() + s );
}


bool edf_t::init_signal( const std::string & label, const double Fs, int samples_per_record )
{

  Helper::require_label_without_commas( label , "signal" );

  if ( header.has_signal( label ) ) return false;
  
  const int n_samples = samples_per_record > 0 ? samples_per_record : Fs * header.record_duration ;
  const int64_t dmax = 32767;
  const int16_t dmin = -32768;
  const double  pmax = 1.0;
  const double  pmin = -1.0;
  const double bv = ( pmax - pmin ) / (double)( dmax - dmin );
  const double os = ( pmax / bv ) - dmax;

  // add space in each record  
  int r = timeline.first_record();
  // empty vector
  std::vector<int16_t> t(n_samples,0);
  
  while ( r != -1 ) 
    {
      ensure_loaded( r );
      records.find(r)->second.add_data(t);
      r = timeline.next_record(r);
    }
      
  // add to header
  ++header.ns;
  header.bitvalue.push_back( bv );
  header.offset.push_back( os );  
  header.label.push_back( label );
  
  if ( ! Helper::imatch( label , "EDF Annotation" , 14 ) )
    header.label2header[ Helper::toupper( label ) ] = header.label.size()-1;     
  
  header.annotation_channel.push_back( ( header.edfplus ? 
					 Helper::imatch( label , "EDF Annotation" , 14 ) :
					 false ) ) ;

  header.transducer_type.push_back( "n/a" );
  header.phys_dimension.push_back( "n/a" );
  header.physical_min.push_back( pmin );
  header.physical_max.push_back( pmax );
  header.digital_min.push_back( dmin );
  header.digital_max.push_back( dmax );
  header.orig_physical_min.push_back( pmin );
  header.orig_physical_max.push_back( pmax );
  header.orig_digital_min.push_back( dmin );
  header.orig_digital_max.push_back( dmax );
  header.prefiltering.push_back( "n/a" );
  header.n_samples.push_back( n_samples );  
  header.signal_reserved.push_back( "" );  

  // add to TYPES, by recalling this
  cmd_t::define_channel_type_variables( *this );

  return true;
}


static void quantize_physical_values( std::vector<double> & values , double pmin , double pmax ,
                                      double scale , double offset )
{
  for ( double & value : values )
    {
      if ( value < pmin ) value = pmin;
      if ( value > pmax ) value = pmax;
      value = edf_record_t::dig2phys( edf_record_t::phys2dig( value , scale , offset ), scale , offset );
    }
}

void edf_t::add_signal( const std::string & label ,
			const double Fs ,
			const std::vector<double> & data ,
			double pmin , double pmax ,
			int16_t dmin , int16_t dmax )
{

  Helper::require_label_without_commas( label , "signal" );

  const int ndata = data.size();

  // normally, n_samples is Fs * record length.

  // *however*, as we are currently otherwise enforcing that sample rate must be an integer 
  //   we've also added a backdoor for sedf_t creation here, to allow for
  //   has sample rate < 1 Hz and very long records (e.g. 30 seconds): namely,
  //   if Fs is negative, assume this directly encode the n_samples (negative of)
  //   rather than the sample rate per say
   
  const int n_samples = std::lround( Fs < 0 ? -Fs : Fs * header.record_duration ) ; 

  if ( ndata == 0 ) 
    {
      logger << " **empty EDF, not going to add channel " << label << " **\n";
      return;
    }


  // sanity check -- ie. require that the data is an appropriate length
  if ( ndata != header.nr * n_samples ) 
    {
      logger << " observed n = " << ndata << " but expected = " << header.nr << " * " <<  n_samples << " = " << header.nr * n_samples << "\n";

      logger << " EDF record size = " << header.record_duration << "\n";
      
      logger << " Note: the EDF record size must be able to contain an\n"
	     << "       integer number of samples at the requested sampling rate\n"
	     << "       (if needed, use RECORD-SIZE dur=1 to change EDF record size\n"
	     << "       to allow an arbitrary integer sampling rate)\n\n"; 
      
      Helper::halt( "internal error: problem with length of input data" );  
    }

  //
  // if not othewise specified, get physical signal min/max to determine scaling
  //
  
  if ( pmin == pmax ) 
    {      
      pmin = data[0];
      pmax = data[0];
  
      for (int i=1;i<ndata;i++) 
	{
	  if      ( data[i] < pmin ) pmin = data[i];
	  else if ( data[i] > pmax ) pmax = data[i];
	}
    }

  //
  // if no variation set arbitrary pmin / pmax 
  //
  
  if ( fabs( pmin - pmax ) <= 1e-6 )
    {
      pmin -= 1.0;
      pmax += 1.0;
    }
  
  //
  // determine bitvalue and offset
  //
  
  // if not otherwise specified, set dmin/dmax 
  if ( dmax == dmin ) // i.e. 0 == 0 if not set 
    {
      dmax = 32767;
      dmin = -32768;
    }

  double bv = ( pmax - pmin ) / (double)( dmax - dmin );
  double os = ( pmax / bv ) - dmax;

  if ( dense_samples )
    {
      std::vector<double> values = data;
      if ( dense_quantize_updates ) quantize_physical_values( values , pmin , pmax , bv , os );
      dense_samples->append( std::move( values ) );
    }
  else
    {
      int c = 0;
      for ( int r = timeline.first_record(); r != -1; r = timeline.next_record( r ) )
        {
          ensure_loaded( r );
          std::vector<int16_t> digital( n_samples );
          for ( int i = 0; i < n_samples; ++i )
            digital[i] = edf_record_t::phys2dig( data[c++] , bv , os );
          records.find(r)->second.add_data( digital );
        }
    }

  // add to header
  ++header.ns;
    
  header.bitvalue.push_back( bv );
  header.offset.push_back( os );
  
  header.label.push_back( label );
  
  if ( ! Helper::imatch( label , "EDF Annotation" , 14 ) )
    header.label2header[ Helper::toupper( label ) ] = header.label.size()-1;     
  
  header.annotation_channel.push_back( ( header.edfplus ? 
					 Helper::imatch( label , "EDF Annotation" , 14 ) :
					 false ) ) ;

  header.transducer_type.push_back( "n/a" );
  header.phys_dimension.push_back( "n/a" );
  header.physical_min.push_back( pmin );
  header.physical_max.push_back( pmax );
  header.digital_min.push_back( dmin );
  header.digital_max.push_back( dmax );
  header.orig_physical_min.push_back( pmin );
  header.orig_physical_max.push_back( pmax );
  header.orig_digital_min.push_back( dmin );
  header.orig_digital_max.push_back( dmax );
  header.prefiltering.push_back( "n/a" );
  header.n_samples.push_back( n_samples );  
  header.signal_reserved.push_back( "" );  

  // add to TYPES, by recallig this
  cmd_t::define_channel_type_variables( *this );
  
}



void edf_t::add_signal_int16( const std::string & label ,
			      const double Fs ,
			      const std::vector<int16_t> & data ,
			      double pmin , double pmax ,
			      int16_t dmin , int16_t dmax )
{

  Helper::require_label_without_commas( label , "signal" );

  // this function, as add_signal() except takes vector of digitial int16_t values
  //  i.e. for use in EDF-MINUS when we don't need to look at the whole signal
  
  const int ndata = data.size();

  // normally, n_samples is Fs * record length.
  
  // *however*, as we are currently otherwise enforcing that sample rate must be an integer 
  //   we've also added a backdoor for sedf_t creation here, to allow for
  //   has sample rate < 1 Hz and very long records (e.g. 30 seconds): namely,
  //   if Fs is negative, assume this directly encode the n_samples (negative of)
  //   rather than the sample rate per say
  
  const int n_samples = std::lround( Fs < 0 ? -Fs : Fs * header.record_duration ) ;
    
  if ( ndata == 0 ) 
    {
      logger << " **empty EDF, not going to add channel " << label << " **\n";
      return;
    }


  // sanity check -- ie. require that the data is an appropriate length
  if ( ndata != header.nr * n_samples ) 
    {
      logger << " observed n = " << ndata << " but expected = " << header.nr << " * " <<  n_samples << " = " << header.nr * n_samples << "\n";

      logger << " EDF record size = " << header.record_duration << "\n";
      
      logger << " Note: the EDF record size must be able to contain an\n"
	     << "       integer number of samples at the requested sampling rate\n"
	     << "       (if needed, use RECORD-SIZE dur=1 to change EDF record size\n"
	     << "       to allow an arbitrary integer sampling rate)\n\n"; 

      Helper::halt( "internal error: problem with length of input data" );  
    }

  //
  // determine bitvalue and offset
  //
  
  // if not otherwise specified, set dmin/dmax 
  if ( dmax == dmin ) // i.e. 0 == 0 if not set 
    {
      dmax = 32767;
      dmin = -32768;
    }

  double bv = ( pmax - pmin ) / (double)( dmax - dmin );

  double os = ( pmax / bv ) - dmax;

  //
  // store (no need to convert from digital form)
  //
  
  int c = 0;

  int r = timeline.first_record();
  
  while ( r != -1 ) 
    {
      
      ensure_loaded( r );
      
      std::vector<int16_t> t(n_samples);
      
      for (int i=0;i<n_samples;i++) 
	t[i] = data[c++];
      
      records.find(r)->second.add_data(t);

      r = timeline.next_record(r);

    }

  // add to header
  ++header.ns;
    
  header.bitvalue.push_back( bv );
  header.offset.push_back( os );
  
  header.label.push_back( label );
  
  if ( ! Helper::imatch( label , "EDF Annotation" , 14 ) )
    header.label2header[ Helper::toupper( label ) ] = header.label.size()-1;     
  
  header.annotation_channel.push_back( ( header.edfplus ? 
					 Helper::imatch( label , "EDF Annotation" , 14 ) :
					 false ) ) ;

  header.transducer_type.push_back( "n/a" );
  header.phys_dimension.push_back( "n/a" );
  header.physical_min.push_back( pmin );
  header.physical_max.push_back( pmax );
  header.digital_min.push_back( dmin );
  header.digital_max.push_back( dmax );
  header.orig_physical_min.push_back( pmin );
  header.orig_physical_max.push_back( pmax );
  header.orig_digital_min.push_back( dmin );
  header.orig_digital_max.push_back( dmax );
  header.prefiltering.push_back( "n/a" );
  header.n_samples.push_back( n_samples );  
  header.signal_reserved.push_back( "" );  

  // add to TYPES, by recallig this
  cmd_t::define_channel_type_variables( *this );
  
}


std::vector<double> edf_record_t::get_pdata( const int s )
{
  const double & bv     = edf->header.bitvalue[s];
  const double & offset = edf->header.offset[s];
  const int n = data[s].size();
  std::vector<double> r( n );
  for ( int i = 0 ; i < n ; i++ ) r[i] = dig2phys( data[s][i] , bv , offset );
  return r;
}

void edf_record_t::add_data( const std::vector<int16_t> & d )
{
  // store
  data.push_back( d );
}

void edf_record_t::add_annot( const std::string & str )
{
  // create a new data slot
  std::vector<int16_t> dummy; data.push_back(dummy);
  //std::vector<double> pdummy;   pdata.push_back(pdummy);
  // add this to the end
  add_annot( str , data.size()-1 );
}

void edf_record_t::add_annot( const std::string & str , const int signal )
{
  
  if ( signal < 0 || signal >= data.size() ) 
    Helper::halt( "internal error in add_annot()" );

  // convert text to int16_t encoding
  data[ signal ].resize( str.size() );
  for (int s=0;s<str.size();s++) 
    data[signal][s] = (char)str[s];

}



void edf_t::reset_record_size( const double new_record_duration )
{

  if ( ! header.continuous )
    Helper::halt( "can only change record size for EDF, not EDF+, currently" );

  // this changes the in-memory representation;
  // naturally, new data cannot easily be loaded from disk, so 
  // this command should always write a new EDF and then quit

  // if needed, resamples signals to fit in new record size w/ integer number of samples

  // original record size (seconds) , and derived value in tp
  // double record_duration;
  // uint64_t record_duration_tp;

  // required : new_record_duration

  // nothing to do?
  if ( header.record_duration == new_record_duration ) return;
  
  std::vector<int> new_nsamples;

  int new_record_size = 0;

  // check that all signals can fit evenly into the new record size

  // if not: we'll resample as needed to achieve an integer number of samples
  // per record

  std::map<int,int> sig2resamples_per_record;
  
  for (int s=0;s<header.ns;s++)
    {
      
      if ( header.is_annotation_channel(s) )
	Helper::halt( "cannot change record size with an EDF Annotations channel present (" + header.label[s] + "): drop this signal first" );

      int    nsamples = header.n_samples[s];
      double fs = (double)nsamples / header.record_duration;
      
      // does new record size contain an integer number of sample points?
      
      double implied = new_record_duration * fs;
      
      //int   new_nsamples1 = implied;
      int   new_nsamples1 = static_cast<int>(std::round( implied ));
      
      if ( fabs( (double)new_nsamples1 - implied ) > 1e-6 )
	{
	  
	  sig2resamples_per_record[ s ] = new_nsamples1 ;
	  
	  logger << "  resampling " << header.label[s] << " from " << fs << " Hz to "
		 << new_nsamples1 / new_record_duration << " Hz"
		 << " (to keep an integer number of samples per record)\n";
	  
	  // logger << "  implied # samples = " << implied << "\n"
	  // 	 << "  fs = " << fs << "\n"
	  // 	 << "  new_record_duration = " << new_record_duration << "\n"
	  // 	 << "  nsamples (original) = " << nsamples << "\n";
	  
	  // Helper::halt( "signal " + header.label[s] + " has sample rate " + Helper::int2str( nsamples ) + " per record, "
	  // 		+ "\n which cannot be represented in a record of " + Helper::dbl2str( new_record_duration ) );
	}

      // track new implied SR
      new_nsamples.push_back( new_nsamples1 );
      
      // track for record size of the new EDF 
      new_record_size += 2 * new_nsamples1 ; 
      
    }
  
  // buffer for new records : allocates space for samples (based on on rec dur)...
  edf_record_t new_record( this );
  
  // ...so manually change size of the new buffer record
  for (int s = 0 ; s < header.ns ; s++)
    new_record.data[s].resize( new_nsamples[s] , 0 );
  
  // get implied number of new records (truncate if this goes over)
  int new_nr = floor( header.nr * header.record_duration ) / (double) new_record_duration ;

  logger << "  allocated " << new_nr << " new records\n";

  // build up collection of these new records
  std::map<int,edf_record_t> new_records;
    
  for (int r=0;r<new_nr;r++) 
    new_records.insert( std::map<int,edf_record_t>::value_type( r , new_record ) );
  
  
  // ensure all data are loaded
  
  int r = timeline.first_record();
  while ( r != -1 ) 
    {
      ensure_loaded( r );
      r = timeline.next_record(r);
    }

  // now iterate over signals
  for (int s = 0 ; s < header.ns ; s++ )
    {
      // samples per record (orig)
      const int n = header.n_samples[s];

      const int n1 = new_nsamples[s];
	
      // get original signal
      std::vector<double> xx;
      
      int r = timeline.first_record();
      while ( r != -1 )
	{
	  edf_record_t & record = records.find(r)->second;
	  
	  for (int i = 0 ; i < n ; i++ )
	    xx.push_back( record.data[ s ][ i ] );
	  
	  r = timeline.next_record(r);	  
	}
      
      // resample?
      const bool do_resampling = sig2resamples_per_record.find( s ) != sig2resamples_per_record.end();    
      
      
      if ( do_resampling )
	{
	  // original sampling rate
	  const double sr = n / header.record_duration ;
	  	  
	  // implies new SR sr1
	  const double sr1 = n1 / new_record_duration ;
	  
	  logger << "  resampling " << header.label[s] << " " << sr << " --> " << sr1 << "\n";
	  
	  const int nt = n * header.nr;

	  if ( xx.size() != n * header.nr ) Helper::halt( "internal error: xx.size() != n * header.nr" );
	  
	  //	  std::cout << " xx.size() " << xx.size() <<" " << nt << " " << n1 * new_nr << " " << ( n1 * new_nr ) - (int)xx.size() << "\n";
	  

	  xx = dsptools::resample( &xx, sr, sr1 );
	  
	  //	  std::cout << " xx.size() " << xx.size() <<" " << n1 * new_nr << " " << ( n1 * new_nr ) - (int)xx.size() << "\n";
	  
	}
      
      // ensure we match the new structure
      xx.resize( n1 * new_nr , 0 );
      
      // load up into new record structure

      int new_rec_cnt = 0;
      int new_smp_cnt = 0;
      
      for (int i = 0 ; i < xx.size() ; i++ )
	{
	  
	  // start a new record?
	  if ( new_smp_cnt == new_nsamples[s] )
	    {
	      ++new_rec_cnt;
	      new_smp_cnt = 0;
	    }
	  
	  if ( new_rec_cnt < new_nr )
	    {
	      std::map<int,edf_record_t>::iterator rr = new_records.find( new_rec_cnt );
	      if ( rr == new_records.end() ) Helper::halt( "internal error" );
	      edf_record_t & new_record = rr->second;
	      new_record.data[ s ][ new_smp_cnt ] = xx[ i ];
	      ++new_smp_cnt;
	    }
	  
	} // next sample point
      

    } // next signal
  
  
  //
  // copy over
  //
  
  records = new_records;
  new_records.clear();

  //
  // and update EDF header
  //

  header.nr = new_nr;
  header.n_samples = new_nsamples;
  header.record_duration = new_record_duration;
  header.record_duration_tp = header.record_duration * globals::tp_1sec;
  
  // also, update edf.record_size : we won't be reading anything else from the original 
  // EDF, but if we are writing an EDFZ, then edf_t needs the /new/ record size for the
  // index
  
  record_size = new_record_size ; 

  // records have been renumbered 0..new_nr-1; sync nr_all so that
  // nr_all-based bounds checks (e.g. update_records) remain correct
  header.nr_all = header.nr;

  // make a new timeline
  timeline.re_init_timeline();

  // clear any stale epoch structure (re_init_timeline rebuilds rec<->tp maps
  // but does not clear epochs, masks, or rec2epoch/epoch2rec)
  if ( timeline.epoched() )
    {
      logger << "  clearing epoch structure: re-run EPOCH if needed\n";
      timeline.unepoch();
    }

}


void edf_t::reference_and_scale( const int s , const int r , const double rescale )
{
  
  //
  // reference and/or rescale 
  //
  
  if ( s < 0 || s >= header.ns ) Helper::halt( "incorrectly specified signal" );
  
  bool hasref = r != -1;
  if ( r < -1 || r >= header.ns || r == s ) Helper::halt( "incorrectly specified reference" );
  
  //
  // check comparable sampling rate
  //
  
  if ( hasref && header.n_samples[ s ] != header.n_samples[ r ] ) 
    Helper::halt( "reference must have similar sampling rate" );
  
  const int ns = header.n_samples[ s ];
  
  
  //
  // for every record (masked or otherwise), 
  // subtract out the reference and rescale (e.g. mV -> uV)
  // 
  
  std::vector<double> d; 
  
  int rec = timeline.first_record();
  while ( rec != -1 )
    {

      ensure_loaded( rec );
      
      edf_record_t & record = records.find(rec)->second;
      
      if ( hasref )
	{
	  std::vector<double> pdata_sig = record.get_pdata(s);
	  std::vector<double> pdata_ref = record.get_pdata(r);
	  
	  for (int i=0;i<ns;i++) d.push_back( ( pdata_sig[i] - pdata_ref[i] ) * rescale );

	}
      else	
	{
	  std::vector<double> pdata_sig = record.get_pdata(s);
	  for (int i=0;i<ns;i++) 
	    {
	      d.push_back( pdata_sig[i] * rescale );
	      //std::cout << "rescale " << pdata_sig[i] << " " << pdata_sig[i] * rescale << "\n";
	    }
	}
      
      rec = timeline.next_record(rec);
      
    }
  
  // update signal
  update_signal( s , &d );
  
}


void edf_t::pairwise_reference( const signal_list_t & signals ,
				const signal_list_t & refs ,
				const bool make_new ,
				const std::vector<std::string> & new_channels ,
				const int new_sr ,
				bool dereference ,
				const bool verbose )
{
  const int ns = signals.size();
  const int nr = refs.size();
  const int nw = new_channels.size();
  
  if ( ns != nr ) Helper::halt( "sig and ref must be the same size with 'pairwise', but found " + Helper::int2str( (int)ns ) + " sig and " + Helper::int2str( (int)nr ) + " ref channels" );
  if ( make_new && nw != ns ) Helper::halt( "sig and new must be the same size with 'pairwise', but found " + Helper::int2str( (int)ns ) + " sig and " + Helper::int2str( (int)nw ) + " new channel labels" );
  for (int s=0; s<ns; s++)
    {
      signal_list_t s1 = header.signal_list( signals.label( s ) ) ;
      signal_list_t s2 = header.signal_list( refs.label( s ) ) ;
      
      reference( s1, s2, make_new, new_channels[s], new_sr, dereference, verbose );      
    }
}


void edf_t::reference( const signal_list_t & signals0 ,
		       const signal_list_t & refs ,
		       const bool make_new ,
		       const std::string & new_channel , 
		       const int new_sr ,
		       bool dereference ,
		       const bool verbose )
{
  
  // copy as we may modify this
  signal_list_t signals = signals0;
  
  const int ns = signals.size();
  const int nr = refs.size();

  // need at least one channel specified

  if ( ns == 0 ) 
    return; //Helper::halt( "must specify sig={ ... }" );
    
  //
  // Create a new channel?
  //

  if ( make_new && ns > 1 )
    Helper::halt( "can only re-reference a single channel if 'new' is specified" );

  std::string ch_label = "" ;
    
  if ( make_new )
    {
      // retain original label for output below
      ch_label = signals.label(0);
      
      // make copy
      copy_signal( header.label[ signals(0) ] , new_channel );
      
      // switch to re-reference this copy now
      signals = header.signal_list( new_channel );

      // do we need to resample? 
    
      const int sig_sr = (int)header.sampling_freq( signals(0) );
     
      // resample sig, if needed (only one)
      // this slot is the 'new' one, so original signal untouched
      if ( new_sr != 0 && sig_sr != new_sr )
	dsptools::resample_channel( *this , signals(0) , new_sr );

      
      // if the reference needs resampling, we need to copy a new
      // channel and do the re-sampling (i.e. to leave the original
      // untouched).   Do this downstream on the 'final' reference
      // (as this may involve multiple channels that have different 
      // SRs.
      
    }

  
  //
  // if nr size is 0, means leave as is
  // if we've requested a new channel, we need to make this still
  //
  
  if ( nr == 0 )
    {
      if ( ! make_new ) Helper::halt( "no valid ref channels specified" );

      // else...
      return;
    }

  //
  // Console logging 
  //

  if ( verbose && nr > 0 )
    {
      logger << ( dereference ? "  dereferencing" : "  referencing" );
      for (int s=0;s<ns;s++) logger << " " << ( make_new ? ch_label : header.label[ signals(s) ] ) ;
      logger << " with respect to";
      if ( nr > 1 ) logger << " the average of";      
      for (int r=0;r<nr;r++) logger << " " << header.label[ refs(r) ];      
      if ( make_new ) logger << " --> " << header.label[ signals(0) ];
      logger << "\n";
    }



  //
  // check SR for all channels  
  //
  
  int np_sig = header.n_samples[ signals(0) ];

  if ( (!make_new ) || ( make_new && new_sr == 0 ) ) 
    {      
      
      for (int s=0;s<ns;s++) 
	if ( header.n_samples[ signals(s) ] != np_sig ) 
	  Helper::halt( "all signals/references must have similar sampling rates" );
      
      for (int r=0;r<nr;r++) 		
	if ( header.n_samples[ refs(r) ] != np_sig ) 
	  Helper::halt( "all signals/references must have similar sampling rates" );
      
    }
  else
    {
      // here we are fixing SR, and we've already done this for the 
      // signal;  we'll do it later for REF, but need to check they
      // all (if >1 ref, i.e. average ref) match

      int np_ref = header.n_samples[ refs(0) ];
      
      for (int r=0;r<nr;r++) 		
	if ( header.n_samples[ refs(r) ] != np_ref ) 
	  Helper::halt( "all references must have similar sampling rates" );

    }


  //
  // Build reference once
  //
  
  std::vector<double> reference;

  // number of samples points per record for reference
  const int np_ref = header.n_samples[ refs(0) ];

  int rec = timeline.first_record();
  while ( rec != -1 )
    {
      ensure_loaded( rec );

      edf_record_t & record = records.find(rec)->second;
      
      std::vector<std::vector<double> > refdata;

      // get data
      for (int r=0;r<nr;r++) 		
	refdata.push_back( record.get_pdata( refs(r) ) );
      
      // average
      for (int i=0;i<np_ref;i++) 
	{
	  double avg = 0;
	  for (int r=0;r<nr;r++) avg += refdata[r][i];
	  if ( nr != 1 ) avg /= (double)nr;
	  reference.push_back( avg );
	}      

      // next record
      rec = timeline.next_record(rec);       
    }


  //
  // Need to resample reference?
  //

  if ( make_new && new_sr != 0 )
    {
      const int ref_sr = (int)header.sampling_freq( refs(0) );
      if ( ref_sr != new_sr )
	{
	  const int refsize = reference.size();
	  
	  reference = dsptools::resample( &reference , ref_sr , new_sr );
	  
	  // ensure exact length... pad if needed
	  if ( reference.size() != refsize )
	    reference.resize( refsize );
	}
    }
  
  //
  // transform signals one at a time, now we have reference in 'reference'
  //
  
  for (int s=0;s<signals.size();s++) 
    {
      
      // do not reference to self
      if ( nr == 1 && signals(s) == refs(0) ) 
	{
	  if ( verbose )
	    logger << " skipping " << refs.label(0) << " to not re-reference to self\n"; 
	  continue;
	}
      
      // transformed signal      
      std::vector<double> d;
      int cc = 0;

      //
      // iterate over records
      // 
      
      int rec = timeline.first_record();
      while ( rec != -1 )
	{
	  
	  ensure_loaded( rec );
	  
	  // now we can access
	  edf_record_t & record = records.find(rec)->second;
	  
	  std::vector<double> d0 = record.get_pdata( signals(s) );
	  
	  if ( dereference ) 
	    for (int i=0;i<np_sig;i++) d.push_back( d0[i] + reference[cc++] );
	  else	    
	    for (int i=0;i<np_sig;i++) d.push_back( d0[i] - reference[cc++] );
	  
	  // next record
	  rec = timeline.next_record(rec); 
	  
	}
      
      // update signal
      update_signal( signals(s) , &d );
      
      // next signal to re-reference
    }

}


void edf_t::make_reference( const signal_list_t & refs ,
			    const std::string & new_channel ,
			    const bool verbose )
{
  const int nr = refs.size();
  if ( nr == 0 ) Helper::halt( "no valid ref channels specified" );
  if ( header.has_signal( new_channel ) )
    Helper::halt( new_channel + " already exists in the EDF" );

  // A sample-wise average requires identical samples per EDF record.
  const int np_ref = header.n_samples[ refs(0) ];
  for (int r=1; r<nr; r++)
    if ( header.n_samples[ refs(r) ] != np_ref )
      Helper::halt( "all references must have similar sampling rates" );

  if ( verbose )
    {
      logger << "  making " << new_channel << " as the negative average of";
      for (int r=0; r<nr; r++) logger << " " << header.label[ refs(r) ];
      logger << "\n";
    }

  std::vector<double> data;
  int rec = timeline.first_record();
  while ( rec != -1 )
    {
      ensure_loaded( rec );
      edf_record_t & record = records.find(rec)->second;

      std::vector<std::vector<double> > refdata;
      for (int r=0; r<nr; r++) refdata.push_back( record.get_pdata( refs(r) ) );

      for (int i=0; i<np_ref; i++)
        {
          double avg = 0;
          for (int r=0; r<nr; r++) avg += refdata[r][i];
          data.push_back( -avg / (double)nr );
        }
      rec = timeline.next_record(rec);
    }

  const int source = refs(0);
  // Let add_signal derive a physical range from the newly calculated data:
  // the negative mean need not fit in any individual reference's range.
  add_signal( new_channel, header.sampling_freq(source), data );

  // Match the source signal's descriptive metadata, as copy_signal() does.
  const int created = header.signal( new_channel );
  header.transducer_type[created] = header.transducer_type[source];
  header.phys_dimension[created] = header.phys_dimension[source];
  header.prefiltering[created] = header.prefiltering[source];
}


bool edf_t::load_annotations( const std::string & f0 )
{

  if ( f0 == "." || f0 == "" ) return false;
  
  //
  // parse annotation filename
  //

  const std::string f = Helper::expand( f0 );

   
  // allow wildcards
    
  if ( ! Helper::fileExists( f ) ) 
    {
      Helper::vmode_halt( "annotation file " + f + " does not exist for EDF " + filename );
      // add for lunapi (i.e. if non-stopping halt() implemented) and also --validate
      return false;
    }

  //
  // store filename (if needed to be output in a WRITE to the sample-list)
  //
  
  annot_files.push_back( f );

  //
  // Type of input?
  //

  bool xml_mode = Helper::file_extension( f , "xml" );
  
  bool feature_list_mode = Helper::file_extension( f , "ftr" );
  
  //
  // XML files (NSRR, Profusion or Luna formats)
  //
  
  if ( xml_mode ) 
    {
      return annot_t::loadxml( f , this );
    }
  

  //
  // Feature lists
  //
  
  if ( feature_list_mode && globals::read_ftr )
    {
      
      std::vector<std::string> tok = Helper::parse( f , "/" );

      std::string file_name = tok[ tok.size()-1];	
    
      // filename should be id_<ID>_feature_<FEATURE>.ftr
      int pos = file_name.find( "_feature_" );
      
      if ( pos == std::string::npos || file_name.substr(0,3) != "id_" )  
	return Helper::vmode_halt( "bad format for feature list file name: id_<ID>_feature_<FEATURE>.ftr" );
      
      std::string id_name = file_name.substr(3,pos-3);
      
      if ( id_name != id )
	{
	  Helper::warn( ".ftr file id_{ID} does not match EDF ID : [" + id_name + "] vs [" + id + "]" );
	  return false;
	}
      
      std::string feature_name = file_name.substr( pos+9 , file_name.size() - 4 - pos - 9 );
  
      // are we checking whether to add this file or no? 
      
      if ( globals::specified_annots.size() > 0 && 
	   globals::specified_annots.find( feature_name ) == globals::specified_annots.end() ) return false;
      
      // create and load annotation
      
      annot_t * a = annotations->add_imported( feature_name );
      
      a->description = "feature-list";
      a->file = file_name;

      // load features, and track how many
      aoccur[ a->name ] = a->load_features( f  );
      
      return true;
    }


  //
  // Otherwise, process as an .annot or .eannot file
  //
  
  return annot_t::load( f , *this );
  
}


int  edf_header_t::signal( const std::string & s , bool silent )
{  
  signal_list_t slist = signal_list(s);
  if ( slist.size() != 1 ) 
    {
      if ( ! silent ) 
	logger << " ** could not find signal [" << s << "] of " << label2header.size() << " signals **\n";
      return -1;
    }  
  return slist(0);
}


bool  edf_header_t::has_signal( const std::string & s )
{
  std::vector<std::string> tok = Helper::parse( s , "|" );    
  for (int t=0;t<tok.size();t++)
    {
      // primary name (that might be an alias)?
      if ( label2header.find( Helper::toupper( tok[t] ) ) != label2header.end() )
	return true;
      
      // using aliased (i.e. original) name?
      if ( cmd_t::label_aliases.find( Helper::toupper( tok[t] ) ) != cmd_t::label_aliases.end() )
	return true;
    }
  return false;
}


int  edf_header_t::original_signal_no_aliasing( const std::string & s  )
{  
  std::map<std::string,int>::const_iterator ff = label_all.find( Helper::toupper( s ) );
  if ( ff != label_all.end() ) return ff->second;
  return -1;
}


int  edf_header_t::original_signal( const std::string & s  )
{  

  // look up, with aliases, in original
  // label_all[ ]

  const std::string uc_s = Helper::toupper( s );
  
  std::map<std::string,int>::const_iterator ff = label_all.find( uc_s );
  
  if ( ff != label_all.end() ) return ff->second;
  
  // otherwise, consider if we have aliases
  if ( cmd_t::label_aliases.find( uc_s ) != cmd_t::label_aliases.end() )
    {
      const std::string & s2 = cmd_t::label_aliases[ uc_s ];

      ff = label_all.find( Helper::toupper( s2 ) );

      if ( ff != label_all.end() ) return ff->second;
    }

  // otherwise, look to a primary term
  
  if ( cmd_t::primary_upper2orig.find( uc_s ) != cmd_t::primary_upper2orig.end() )
    {
      // swap PRIMARY -> Primary, and then pull all aliases
      // this returns ALIASES , so we can use w/ label_all[] directly
      std::vector<std::string> & a = cmd_t::primary_alias.find( cmd_t::primary_upper2orig[ uc_s ] )->second;
      for (int i=0;i<a.size();i++)
	{
	  ff = label_all.find( a[i] );
	  if ( ff != label_all.end() ) return ff->second;
	}
    }
  
  return -1;
  
}


signal_list_t edf_header_t::signal_list( const std::string & s , 
					 bool no_annotation_channels , 
					 bool show_warnings )
{

  signal_list_t r;
  
  // wildcard means all signals '*'
  // but XX* means match for XX prefix
  
  // special new feature: a value in [str] means that
  // all selected values must match [str] (case-insensitive)
  
  // a value [-str] means they must not include [str] 

  // order_signal_list_alphabetically = true then sort channels alpha before returning
  
  if ( s == "*" )
    {
      // Pass 1: work out what each channel's label *would become* after
      // alias substitution, without yet mutating header state.  Aliasing
      // can map two originally-distinct channels onto the same primary
      // label (or map one channel onto a primary that another channel
      // already natively bears), so we cannot safely commit each swap as
      // we go -- a later-processed channel might turn out to collide with
      // one we already wrote.

      std::vector<int> idx;
      std::vector<std::string> newlabel;   // primary name, pre-uniquification
      std::vector<std::string> origlabel;  // label before any swap (for aliasing[] bookkeeping)
      std::vector<bool> did_alias;

      for (int s=0;s<label.size();s++)
	{

	  // ? only consider data tracks

	  if ( no_annotation_channels  &&
	       is_annotation_channel( s ) ) continue;

	  std::string lb = label[s];
	  const std::string orig_lb = lb;

	  std::string uppercase_lb = Helper::toupper( lb );
	  //	  std::cout << " search uppercase_lb [ " << uppercase_lb << " | lb = " << lb << "\n" ;

	  bool aliased = false;

	  // swap in alias? [ aliases are always stored as UPPERCASE ]
	  if ( cmd_t::label_aliases.find( uppercase_lb ) != cmd_t::label_aliases.end() )
	    {
	      // swap in the primary
	      lb = cmd_t::label_aliases[ uppercase_lb ];
	      aliased = true;
	    }

	  // special case, if matches the primary but is of different case ( and not retaining case of query)
	  if ( ! globals::retain_alias_case )
	    {
	      if ( cmd_t::primary_upper2orig.find( uppercase_lb ) != cmd_t::primary_upper2orig.end() )
		{
		  if ( cmd_t::primary_upper2orig[ uppercase_lb ] != lb ) // case mismatch?
		    {
		      lb = cmd_t::primary_upper2orig[ uppercase_lb ];
		      aliased = true;
		    }
		}
	    }

	  idx.push_back( s );
	  newlabel.push_back( lb );
	  origlabel.push_back( orig_lb );
	  did_alias.push_back( aliased );
	}

      // Pass 2: commit labels, uniquifying any alias-induced collision
      // exactly as genuine duplicate labels are uniquified when an EDF
      // header is first read (e.g. "C3_M2", "C3_M2.1", ... -- see the
      // uniquification loop above).  Channels that are *not* being
      // aliased (i.e. already natively named this way) are committed
      // first, in index order, so a channel that already, natively,
      // bears a given name always keeps it as-is: only the channel(s)
      // being aliased onto that name can be bumped to a ".1", ".2", ...
      // suffix.  Only among several channels that all arrive at the same
      // label purely via aliasing does plain index order decide which
      // keeps the unsuffixed name.

      std::set<std::string> seen;
      for ( int phase = 0 ; phase < 2 ; ++phase )
      for (size_t i=0; i<idx.size(); i++)
	{
	  // phase 0: commit non-aliased (native) labels; phase 1: aliased ones
	  if ( did_alias[i] != (bool)phase ) continue;

	  const int s = idx[i];
	  std::string lb = newlabel[i];
	  std::string uc_l = Helper::toupper( lb );

	  if ( did_alias[i] )
	    aliasing[ lb ] = origlabel[i];

	  if ( seen.find( uc_l ) != seen.end() )
	    {
	      int inc = 1;
	      while ( 1 )
		{
		  const std::string cand_uc = uc_l + "." + Helper::int2str( inc );
		  if ( seen.find( cand_uc ) == seen.end() )
		    {
		      if ( ! globals::validation_mode )
			logger << " uniquifying " << lb;

		      lb = lb + "." + Helper::int2str( inc );
		      uc_l = cand_uc;

		      if ( ! globals::validation_mode )
			logger << " to " << lb << "\n";

		      break;
		    }
		  else
		    ++inc;
		}
	    }

	  seen.insert( uc_l );
	  label2header[ uc_l ] = s;
	  label[s] = lb;

	  r.add( s, lb );
	}
    }


  //
  // comma-delimited; but within a single signal specification,
  // we allow a pipe-delimited list, where we pick the first that matches
  //  
  //  A,B|C,D|E|F,G  - mean A and ( B or C ) and ( D or E or F ) and G 
  //  
  
  

  std::vector<std::string> tok0 = Helper::quoted_parse( s , "," );    

  //
  // add wildcards XX*
  //

  std::vector<std::string> tok;
  for (int t=0; t<tok0.size(); t++)
    {
      const int lt = tok0[t].size();
      if ( lt == 0 ) continue; // should not happen, but in case

      if ( lt > 0 && tok0[t][lt-1] != '*' )
	tok.push_back(tok0[t]);
      else // find all matches (based on raw, unaliased) 
	{
	  
	  const std::string rootlabel = Helper::toupper( tok0[t].substr(0,lt-1) );
	  
	  for (int s=0;s<label.size();s++)
	    {
	      // not a signal
	      if ( no_annotation_channels  && 
		   is_annotation_channel( s ) ) continue;
	      
	      // get putative match
	      const std::string lb = Helper::toupper( label[s] );

	      // too short?
	      if ( lb.size() < rootlabel.size() ) continue;

	      //	      std::cout << " lb root [" << lb << "] [" << rootlabel << "] " << Helper::imatch( lb, rootlabel ) << "\n";

	      // matches, add to list
	      if ( Helper::imatch( lb, rootlabel ) ) 
		tok.push_back( label[s] );
	      
	    }
	}
    }

  
  //
  // first identify any include/exclude rules
  //

  std::set<std::string> includes, excludes;
  
  for (int t=0;t<tok.size();t++)
    {
      // only match [x] or [-x]
      if ( ! ( tok[t][0] == '[' && tok[t][ tok[t].size() -1 ] == ']' ) ) continue;
      std::string str = tok[t].substr(1,tok[t].size() - 2 );
      if ( str == "" ) continue;
      bool exc = str[0] == '-';      
      if ( exc ) excludes.insert( Helper::toupper( str.substr(1) ) );
      else includes.insert( Helper::toupper( str ) );
    }
  
  //
  // now primary parsing
  //
  
  for (int t=0;t<tok.size();t++)    
    {
      
      // now we can skip exclude rules
      if ( tok[t][0] == '[' && tok[t][ tok[t].size() -1 ] == ']' ) continue;
      
      // apply any include/exclude rile: note - these only work on the
      // raw input strings (currently), not on any alias terms
      //  ... should be acceptable but note in docs
      
      if ( excludes.size() || includes.size() )
	{
	  std::string str = Helper::toupper( tok[t] );
	  bool okay = true;
	  std::set<std::string>::const_iterator ii = includes.begin();
	  while ( ii != includes.end() )
	    {
	      if ( str.find( *ii ) == std::string::npos ) okay = false;
	      ++ii;
	    }
	  
	  std::set<std::string>::const_iterator xx = excludes.begin();
          while( xx !=excludes.end() )
            {
              if ( str.find( *xx ) != std::string::npos ) okay = false;
              ++xx;
            }
	  
	  //skip this term?
	  if ( ! okay ) continue;
	}

      // if still here, look for aliases

      std::vector<std::string> tok2_ = Helper::quoted_parse( tok[t] , "|" );    
      
      // first swap in any aliases, and place those at the front of the list
      // then continue as before

      // swap in alias first? -- this may double alias, but fine.
      
      // e.g. 
      // alias   sigX|sigY|sigZ
      // signal  sigY|sigZ|sig0
      // will make all --> sigX (which is correct)

      std::string alias = "";

      for (int t2=0;t2<tok2_.size();t2++)    
	{
	  const std::string uc_lb = Helper::toupper( tok2_[t2] );
	  
	  if ( cmd_t::primary_upper2orig.find( uc_lb ) != cmd_t::primary_upper2orig.end() )
	    {
	      if ( cmd_t::primary_alias.find( cmd_t::primary_upper2orig[ uc_lb ] ) != cmd_t::primary_alias.end() )
		{
		  if ( alias == "" ) alias = cmd_t::primary_upper2orig[ uc_lb ] ;  
		  else if ( ! Helper::iequals( alias , uc_lb ) )
		    Helper::halt( "more than one alias implied" );		  
		}
	    }
	  else if ( cmd_t::label_aliases.find( uc_lb ) != cmd_t::label_aliases.end() ) 
	    {
	      if ( alias == "" ) 
		alias = cmd_t::label_aliases[ uc_lb ];	  
	      else if ( ! Helper::iequals( alias , cmd_t::label_aliases[ uc_lb ] ) )
		Helper::halt( "more than one alias implied" );
	    }
	}
      
      //
      // update list if needed
      //
      
      std::vector<std::string> tok2;
      if ( alias != "" ) 
	{
	  tok2.push_back( alias );
	  const std::vector<std::string> & avec = cmd_t::primary_alias.find( alias )->second;
	  std::vector<std::string>::const_iterator aa = avec.begin();
	  while ( aa != avec.end() )
	    {	      
	      tok2.push_back( *aa );
	      ++aa;
	    }	  
	  for (int t2=0;t2<tok2_.size();t2++) 
	    {
	      if ( tok2_[t2] != alias ) 
		tok2.push_back( tok2_[t2] );   
	    }
	}
      else
	tok2 = tok2_;
      
      std::set<int> added;

      
      //
      // proceed as before
      // 

      for (int t2=0;t2<tok2.size();t2++)    
	{
	  
	  // add first match found 
	  if ( label2header.find( Helper::toupper( tok2[t2] ) )  != label2header.end() ) 
	    {
	      
	      const int l = label2header[ Helper::toupper( tok2[t2] ) ];
	      
	      if ( t2 > 0 ) // relabel if wasn't first choice?
		{
		  label2header[ Helper::toupper( tok2[0] ) ] = l;		  
		}	  
	      
	      const int l0 = label2header[ Helper::toupper( tok2[0] ) ] ;
	      
	      if ( added.find( l0 ) == added.end() )
		{
		  r.add( l0 , label[l] );
		  added.insert( l0 );
		}
	      
	      break;
	    }
	}
     
    }


  //
  // parse out any offenders based on [includes] and [-excludes]
  //
  

  //
  // optionally, sort
  //

  if ( globals::order_signal_list_alphabetically )
    r.sort();
  
  return r;
}

void edf_header_t::rename_channel( const std::string & old_label , const std::string & new_label )
{

  Helper::require_label_without_commas( new_label , "signal" );

  // expects exact match (i.e. this only called from XML <Signals> / <CanonicalLabel> information  
  // also by SIGNALS pick/rename
  for (int s=0;s<label.size();s++) if ( label[s] == old_label ) label[s] = new_label;
  label_all[ Helper::toupper( new_label ) ] = label_all[ Helper::toupper( old_label ) ];
  label2header[ Helper::toupper( new_label ) ] = label2header[ Helper::toupper( old_label ) ];
  
}


double edf_header_t::sampling_freq( const int s ) const
{  
  if ( s < 0 || s >= n_samples.size() ) return -1;
  return n_samples[ s ] / record_duration;
}

std::vector<double> edf_header_t::sampling_freq( const signal_list_t & signals ) const
{
  const int n = signals.size();
  std::vector<double> fs( n );
  for (int s=0;s<n;s++)
    fs[s] = n_samples[ signals.signals[s] ] / record_duration;
  
  return fs;
}


void edf_header_t::check_channels()
{
  // when loading EDF, we would have made unique  (a, a.1, a.2, etc) any identical channel
  // names;  here we also need to check that aliases aren't making non-unique labels
  // e.g. 
  //   A|B,C
  // but EDF has both "B" and "C" 

  // therefore, for each cmd_t::primary_alias[term].vector[] we need to make sure that 
  // we do not see more than one instance

  bool okay = true;

  std::map<std::string,std::vector<std::string> >::const_iterator ii = cmd_t::primary_alias.begin();
  while ( ii != cmd_t::primary_alias.end() )
    {
      std::set<std::string> obs;
      std::vector<std::string>::const_iterator jj = ii->second.begin();
      while ( jj != ii->second.end() )
	{
	  if ( original_signal_no_aliasing( *jj ) != -1 ) obs.insert( *jj );
	  ++jj;
	}
      if ( obs.size() > 1 ) 
	{
	  okay = false;
	  logger << " different channels map to the same alias term: "
		 << ii->first << " <- " << Helper::stringize( obs , " | " ) << "\n";
	}
      ++ii;
    }
  
  if ( ! okay ) 
    Helper::halt( "different channels present in the EDF are mapped to the same alias (see the list above): fix the alias definitions" );

  
}


bool edf_t::restructure( const bool force , const bool verbose , const bool preserve_cache )
{
  
  //
  // Map back onto original epochs
  //

  timeline.set_epoch_mapping();

  if ( luna_re_debug_enabled() )
    {
      std::cerr << "[LUNA_RE_DEBUG] edf_t::restructure(): begin"
                << " nr=" << header.nr
                << " nr_all=" << header.nr_all
                << " rec2tp=" << timeline.rec2tp.size()
                << " rec2epoch=" << timeline.rec2epoch.size()
                << " mask_set=" << timeline.is_epoch_mask_set()
                << " force=" << force
                << "\n";

      std::map<int,std::set<int> >::const_iterator rr = timeline.rec2epoch.begin();
      while ( rr != timeline.rec2epoch.end() )
        {
          std::cerr << "[LUNA_RE_DEBUG] edf_t::restructure(): rec2epoch r=" << rr->first << " ->";
          std::set<int>::const_iterator ee = rr->second.begin();
          while ( ee != rr->second.end() )
            {
              std::cerr << " " << *ee;
              ++ee;
            }
          std::cerr << "\n";
          ++rr;
        }
    }

  //
  // Check that we have anything to do
  //
  
  if ( ! timeline.is_epoch_mask_set() ) 
    {
      if ( ! force )
	{
	  logger << "  no epoch mask set, no restructuring needed\n";
	  
	  writer.value( "NR1" , header.nr );
	  writer.value( "NR2" , header.nr );
	  
	  writer.value( "DUR1" , header.nr * header.record_duration );
	  writer.value( "DUR2" , header.nr * header.record_duration );

	  return false;
	}
    }
  

  bool any_records_dropped = false;
  int cnt = 0;
  int r = timeline.first_record();
  while ( r != -1 ) 
    {
      if ( timeline.masked_record( r ) )
	{
	  any_records_dropped = true;
	  break;
	}
      ++cnt;
      r = timeline.next_record(r);
    }

  // nothing to do...
  if ( ! any_records_dropped ) 
    {
      if ( ! force )
	{
	  writer.value( "NR1" , cnt );
	  writer.value( "NR2" , cnt );
	  
	  writer.value( "DUR1" , cnt * header.record_duration );
	  writer.value( "DUR2" , cnt * header.record_duration );

	  // as mask if empty, remove it (i.e. so that subsequent commands
	  // know this is not a masked record
 	  timeline.clear_epoch_mask( false );  // clears all epoch masks

	  return false;
	}
    }


  //
  // We now will have a discontinuous EDF+
  //

  if ( ! header.edfplus ) 
    {
      logger << "  restructuring as an EDF+:";
      set_edfplus();
    }
      
  set_discontinuous();


  //
  // First, check that all necessary records have actually been loaded
  // This will not reload records, and will only load 'retained' records
  //
  
  // Alternative??  if not found below, just read
  //  read_records( 0 , header.nr_all - 1 );

  //
  // Ensure is loaded if we need it
  //

  std::set<int> include;

  for (int r = 0 ; r < header.nr_all; r++)
    {
      // do we need to load this record in from disk?
      bool found     = dense_samples || records.find(r) != records.end();

      // was this record dropped from a prior RE?
      bool retained  = timeline.retained(r);
      
      // is this masked in the current retained set?
      bool unmasked  = !timeline.masked_record(r);

      if ( luna_re_debug_enabled() )
        std::cerr << "[LUNA_RE_DEBUG] edf_t::restructure(): r=" << r
                  << " retained=" << retained
                  << " unmasked=" << unmasked
                  << " found=" << found
                  << "\n";

      if ( verbose )
	{
	  const uint64_t tp = timeline.rec2tp[ r ] ;
	  const double sec = tp * globals::tp_duration;
	  writer.level( r+1 , "REC" );
	  writer.value( "RETAINED" , retained );
	  writer.value( "MASK" , ! unmasked );
	  writer.value( "START" , sec );
	  writer.value( "STOP" , sec + header.record_duration );

	  // get epochs
	  if  ( timeline.epoched() )
	    {

	      std::map<int,std::set<int> >::const_iterator ii = timeline.rec2epoch.find( r );
	      
	      if ( ii != timeline.rec2epoch.end() )
		{	     
		  std::set<int>::const_iterator jj = ii->second.begin();
		  // output 1-based epochs
		  std::stringstream ss;
		  while ( jj != ii->second.end() )
		    {
		      if ( jj !=  ii->second.begin() )
			ss << ",";
		      ss << 1 + *jj ; 
		      ++jj;
		    }
		  writer.value( "EPOCH" , ss.str() );
		}	      
	    }
	}
      
	      if ( retained )
		if ( unmasked ) 
		  {
		    if ( ! found && ! read_records( r, r ) )
                      {
                        if ( verbose ) writer.unlevel( "REC" );
                        return false;
                      }
		    include.insert( r );
                    if ( luna_re_debug_enabled() )
                      std::cerr << "[LUNA_RE_DEBUG] edf_t::restructure(): include r=" << r << "\n";
		  }    
	    }

  if ( luna_re_debug_enabled() )
    std::cerr << "[LUNA_RE_DEBUG] edf_t::restructure(): include.size=" << include.size() << "\n";

  if ( verbose )
    writer.unlevel( "REC" );
  
  
  //
  // Remove records based on epoch-mask
  //

  int n_before = header.nr;
  int n_after = include.size();
  if ( ! dense_samples )
    {
      n_before = records.size();
      auto keep = include.begin();
      for ( auto record = records.begin(); record != records.end(); )
        {
          if ( keep != include.end() && record->first == *keep )
            {
              ++record;
              ++keep;
            }
          else
            record = records.erase( record );
        }
      n_after = records.size();
    }

  if ( n_after == 0 ) globals::empty = true;

  const double s_before = header.record_duration * n_before  ;
  const double s_after = header.record_duration * n_after ;

  const double m_before = s_before / 60.0;
  const double m_after = s_after / 60.0;

  logger << "  retaining " << n_after << " of " << n_before << " records\n"; 
  logger << "  of " << m_before << " minutes, dropping " << m_before - m_after << ", retaining " << m_after << "\n";
  logger << "  resetting mask\n";
  writer.value( "NR1" , n_before );
  writer.value( "NR2" , n_after );
  
  writer.value( "DUR1" , s_before );
  writer.value( "DUR2" , s_after );

  int n_data_channels = 0 , n_annot_channels = 0;

  for (int s=0;s<header.ns;s++)
    {
      if ( header.is_data_channel(s) )
        ++n_data_channels;
      else
        ++n_annot_channels;
    }

  // signal info -- total number of channels (data / annot )
  writer.value( "NS" , n_data_channels );
  writer.value( "NA" , n_annot_channels );
  

  // update EDF header
  // nb. header.nr_all stays the same, reflecting the 
  // original file which has not changed

  header.nr = n_after;

  // adjust timeline (now will be a discontinuous track)
  
  timeline.restructure( include , preserve_cache );
  if ( dense_samples ) dense_samples->refresh_layout();

  return true;

}



void edf_t::update_physical_minmax( const int s )
{
  
  interval_t interval = timeline.wholetrace();  
  slice_t slice( *this , s , interval );
  const std::vector<double> * d = slice.pdata();
  const int n = d->size();
  
  double pmin = (*d)[0];
  double pmax = (*d)[0];
  
  for (int i=1;i<n;i++)
    {
      if      ( (*d)[i] < pmin ) pmin = (*d)[i];
      else if ( (*d)[i] > pmax ) pmax = (*d)[i];
    }
  
  header.physical_min[s] = pmin;
  header.physical_max[s] = pmax;  
  
  // update bitvalue/offset also

  header.bitvalue[s] = ( pmax - pmin ) / (double)( header.digital_max[s] - header.digital_min[s] );
  header.offset[s] = ( pmax / header.bitvalue[s] ) - header.digital_max[s] ;

}


void edf_t::shift( int s , int shift_sp , bool wrap )
{

  if ( shift_sp == 0 ) return;

  // i.e. parameterize as +ve means to push the series forward
  shift_sp = -shift_sp;
  
  // get data : note, this ignores EDF discontinuities
  
  slice_t slice( *this , s , timeline.wholetrace() );

  const std::vector<double> * d = slice.pdata();
  
  const int np = d->size();

  if ( np <= fabs(shift_sp) ) return;
  
  std::vector<double> d2( np , 0 );
  
  for (int i=0;i<np;i++)
    {

      int j = i - shift_sp;
      
      if ( j < 0 )
	{
	  if ( wrap ) 
	    {
	      j = np - shift_sp + i;
	      d2[j] = (*d)[i];
	    }
	}
      else if ( j >= np ) 
	{ 
	  if ( wrap ) 
	    {
	      j = j - np;
	      d2[j] = (*d)[i];
	    }
	}
      else
	{
	  d2[j] = (*d)[i];
	}
    }
  
  update_signal( s , &d2 );

}


void edf_t::set_order( param_t & param )
{
  
  

}


void edf_t::copy_signal( const std::string & from_label , const std::string & to_label )
{
  
  const int s1 = header.signal( from_label );
  
  if ( s1 == -1 ) 
    Helper::halt( "could not find signal " + from_label );
  
  if ( header.has_signal( to_label ) ) 
    Helper::halt( to_label + " already exists in the EDF" );
  

  //
  // get data
  //
  
  interval_t interval = timeline.wholetrace();  
  slice_t slice( *this , s1 , interval );
  const std::vector<double> * d = slice.pdata();
  
  
  //
  // add signal (w/ same pmin/pmax and dmin/dmax)
  //
  
  add_signal( to_label , header.sampling_freq(s1) , *d ,
	      header.physical_min[s1] , header.physical_max[s1] ,
	      header.digital_min[s1] , header.digital_max[s1] 
	      );

  
  //
  // and copy the header values that would not have been properly set by add_signal()
  //

  const int s2 = header.signal( to_label );
  
  if ( s2 == -1 ) 
    Helper::halt( "problem with COPY: could not find new signal " + to_label );
  
  header.transducer_type[s2] = header.transducer_type[s1];
  header.phys_dimension[s2] = header.phys_dimension[s1];
  header.prefiltering[s2] = header.prefiltering[s1];
  
}


void edf_t::update_records( int a , int b , int s , const std::vector<double> * d )
{

  if ( header.is_annotation_channel(s) ) 
    Helper::halt( "edf_t:: internal error, cannot update an annotation channel" );

  // keep digital min/max scale as is.

  // for signal s, place back data in 'd' into EDF record structure
  // and update the physical min/max

  const int points_per_record = header.n_samples[s];
  const int n_records = b - a + 1 ;

  //std::cerr << "a,b = " << a << " " << b << " " << header.nr << "\n";

  if ( a < 0 || b < 0 || n_records <= 0 || a >= header.nr_all || b >= header.nr_all )    
    Helper::halt( "bad record specification in edf_t::update_records()" );
  const int n = d->size();
  
  if ( n != n_records * points_per_record )
    Helper::halt( "internal error in update_records()" );
  
  // use existing digital/physical min/max encoding
  // but will need to make sure we stay within digital min/max
  
  const int16_t dmin = header.digital_min[s];
  const int16_t dmax = header.digital_max[s];
  
  double pmin = header.physical_min[s];
  double pmax = header.physical_max[s];
  
  double bv = header.bitvalue[s];
  double os = header.offset[s];
  
  int cnt = 0;
  
  // assume records have already been read in... if they have, this function
  // automatically returns so okay to call just in case

  read_records( a , b );

  for ( int r = a ; r <= b ; r++ ) 
    {
      
      // find records      
      std::vector<int16_t>    & data  = records.find(r)->second.data[ s ];
      
      // check that we did not change sample rate      
      if ( data.size() != points_per_record ) 
	Helper::halt( "changed sample rate, cannot update record" );
      
      for (int p=0;p<points_per_record;p++)
	{
	  double x = (*d)[cnt];
	  if ( x < pmin ) x = pmin;
	  else if ( x > pmax ) x = pmax;

	  data[p] = edf_record_t::phys2dig( (*d)[cnt] , bv , os );
	  ++cnt;	  
	}
    }
}

  
void edf_t::update_signal_retain_range( int s , const std::vector<double> * d )
{
  if ( s < 0 || s >= header.ns ) Helper::halt( "bad 's' value in update_signal_retain_range()" );

  int16_t dmin = header.digital_min[s];
  int16_t dmax = header.digital_max[s];
  double pmin = header.physical_min[s];
  double pmax = header.physical_max[s];

  update_signal( s , d , &dmin, &dmax, &pmin, &pmax );
}

void edf_t::update_signal( int s , const std::vector<double> * d , int16_t * dmin_ , int16_t * dmax_ , const double * pmin_ , const double * pmax_ )
{
  update_signal_impl( s , *d , dmin_ , dmax_ , pmin_ , pmax_ , nullptr );
}

void edf_t::update_signal( int s , std::vector<double> && values )
{
  update_signal_impl( s , values , nullptr , nullptr , nullptr , nullptr , &values );
}

void edf_t::update_signal_impl( int s , const std::vector<double> & values , int16_t * dmin_ , int16_t * dmax_ ,
                               const double * pmin_ , const double * pmax_ , std::vector<double> * owned_values )
{

  const bool debug = false;
  
  // if non-null, use these dmax/dmin pmax/pmin values to update signal 
  
  if ( header.is_annotation_channel(s) ) 
    Helper::halt( "edf_t:: internal error, cannot update an annotation channel" );
  
  // Replace the signal and update the physical min/max.

  const int points_per_record = header.n_samples[s];
  const int n = values.size();
  
  if ( n != header.nr * points_per_record )
    {
      logger << " obs N = " << n << "\n"
	     << " exp N = " << header.nr << " * " << points_per_record << " = " << header.nr * points_per_record << "\n";

      logger << " EDF record size = " << header.record_duration << "\n";
      
      logger << " Note: the EDF record size must be able to contain an\n"
	     << "       integer number of samples at the requested sampling rate\n"
	     << "       (if needed, use RECORD-SIZE dur=1 to change EDF record size\n"
	     << "       to allow an arbitrary integer sampling rate)\n\n"; 
			 
      Helper::halt( "problem with EDF structure; otherwise, an internal error in update_signal()" );
    }
  if ( debug ) std::cout << " n = " << n << "\n";
  
  bool set_dminmax = dmin_ != NULL ; 
  bool set_pminmax = pmin_ != NULL ; 
  
  // use full digital min/max scale if not otherwise specified
  int16_t dmin = -32768;
  int16_t dmax = 32767;  

  if ( set_dminmax )
    {
      dmin = *dmin_;
      dmax = *dmax_;
      
      if ( dmin == dmax )
	{
	  dmin = -32768;
	  dmax = 32767;
	}
      else if ( dmin > dmax )
	{
	  dmin = *dmax_;
	  dmax = *dmin_;
	}
    }
    
  double pmin = values[0];
  double pmax = values[0];
  
  if ( set_pminmax )
    {
      pmin = *pmin_;
      pmax = *pmax_;
      
      if ( pmin == pmax )
        {
          pmin--;
          pmax++;
        }
      else if ( pmin > pmax )
        {
          pmin = *pmax_;
          pmax = *pmin_;
        }      
    }
  else
    {
      // empirically find physical min/max for this signal
      for (int i=0;i<n;i++)
	{
	  if      ( values[i] < pmin ) pmin = values[i];
	  else if ( values[i] > pmax ) pmax = values[i];
	}
      
      // exapand range as needed
      if ( fabs( pmin - pmax ) < 1e-6 )
	{
	  pmin--;
	  pmax++;
	}
      
    }
  
  if ( debug )
    {
      std::cout << " pmin, pmax = " << pmin << " " << pmax << "\n";
      std::cout << " dmin, dmax = " << dmin << " " << dmax << "\n";
    }
  
  
  //
  // update header min/max (but leave orig_physical_min/max unchanged)
  //
  
  header.digital_min[s] = dmin;
  header.digital_max[s] = dmax;

  header.physical_min[s] = pmin;
  header.physical_max[s] = pmax;

  
  double bv = ( pmax - pmin ) / (double)( dmax - dmin );
  double os = ( pmax / bv ) - dmax;

  // TODO: we should flag in the header that this signal has been transformed
  // (?always) we expect that all data will have been read, so no more will be read
  // from disk;  if it were, these could be the incorrect BV/OS values, of course. 
  // We should set a flag that header has changed, and bail out if subsequent reads are made

  header.bitvalue[s] = bv;
  header.offset[s] = os;

  if ( dense_samples )
    {
      std::vector<double> output;
      if ( owned_values ) output = std::move( *owned_values );
      else output = values;
      if ( dense_quantize_updates ) quantize_physical_values( output , pmin , pmax , bv , os );
      dense_samples->replace( s , std::move( output ) );
      return;
    }

  
  int cnt = 0;

  if ( debug ) std::cout << " records[] size = " << records.size() << "\n";
  
  int r = timeline.first_record();
  while ( r != -1 ) 
    {

      if ( debug )
	{
	  std::cout << " r = " << r << "\n";
	  if ( records.find(r) == records.end() ) std::cout << " could not find record\n";
	  std::cout << records.find(r)->second.data.size() << " is data[] size\n";
	  std::cout << " s = " << s << "\n";
	}
		  
      // find records
      
      //      std::vector<double> & pdata = records.find(r)->second.pdata[ s ];
      std::vector<int16_t>    & data  = records.find(r)->second.data[ s ];
      
      // check that we did not change sample rate
      
      if ( data.size() != points_per_record ) 
	{
	  //pdata.resize( points_per_record , 0 );
	  data.resize( points_per_record , 0 );
	}

      
      for (int p=0;p<points_per_record;p++)
	{
	  
	  // check that does not exceed range
	  double x = values[cnt];
	  if ( x < pmin ) x = pmin;
	  if ( x > pmax ) x = pmax;
	  
	  // also need to convert to bit-value
	  // pdata[s][j] = header->bitvalue[s] * ( header->offset[s] + d );	  
	  // reverse digital --> physical scaling
	  
	  //data[p] = (*d)[cnt] / bv - os;
	  data[p] = edf_record_t::phys2dig( x , bv , os );
	
	  ++cnt;	  
	}

      r = timeline.next_record(r);
    }
}




edf_record_t::edf_record_t( edf_t * e ) 
{    

  edf = e;

  // only store digital value, convert on-the-fly
  data.resize( edf->header.ns );
  //pdata.resize( edf->header.ns );
  
  for (int s = 0 ; s < edf->header.ns ; s++)
    {
      if ( edf->header.is_annotation_channel(s) )
	{
	  data[s].resize( 2 * edf->header.n_samples[s] , 0 );
	  //pdata[s].resize( edf->header.n_samples[s] * fac , 0 );
	}
      else
	{
	  data[s].resize( edf->header.n_samples[s] , 0 );
	  //pdata[s].resize( edf->header.n_samples[s] , 0 );
	}
    }
  
}


void edf_t::reset_start_time()
{

  // get time of first record
  int r = timeline.first_record();
  if ( r == -1 ) return;

  interval_t interval = timeline.record2interval(r);

  // keep as is?
  if ( interval.start == 0 ) return;
  
  // interval for this record
  logger << "  setting EDF start time from " << header.starttime ;
  
  clocktime_t et( header.starttime );

  if ( ! et.valid )
    {
      logger << "  invalid EDF start time, setting to 00.00.00\n";
      header.starttime = "00.00.00";
      return;      
    }

  
  // time to advance in seconds
  const double time_sec = ( interval.start * globals::tp_duration ) ; 

  // set day to non-null so that we track the number of days wrapped, as needed
  et.d = 1;
  et.advance_seconds( time_sec );

  // if day has moved forward, change the date
  header.starttime = et.as_string();
  logger << " to " << header.starttime  << "\n";

  // adjust startdate?
  if ( et.d != 1 )
    {
      date_t date1( header.startdate );
      for (int dd=0; dd < et.d-1; dd++)
	date1.next_day();
      logger << "  setting EDF start date from " << header.startdate ;
      header.startdate = date1.as_string( '.' , 2 );
      logger << " to " << header.startdate << "\n";      
    }
  
}


void edf_t::set_continuous()
{
  if ( ! header.edfplus ) return;
  header.continuous = true;
  header.reserved[0] = 'E';
  header.reserved[1] = 'D';
  header.reserved[2] = 'F';
  header.reserved[3] = '+';
  header.reserved[4] = 'C';

}

void edf_t::set_discontinuous()
{
  if ( ! header.edfplus ) return;
  header.continuous = false;
  header.reserved[0] = 'E';
  header.reserved[1] = 'D';
  header.reserved[2] = 'F';
  header.reserved[3] = '+';
  header.reserved[4] = 'D';
}


void edf_t::set_edfplus()
{
  if ( header.edfplus ) return;
  header.edfplus = true;
  header.continuous = true;    
  set_continuous(); // this sets reversed field EDF+C
  add_time_track();
}

void edf_t::set_edf()
{
  if ( ! header.edfplus ) return;
  header.edfplus = false;
  header.continuous = true;  
  header.reserved[0] = ' '; 
  header.reserved[1] = ' ';
  header.reserved[2] = ' ';
  header.reserved[3] = ' ';
  header.reserved[4] = ' ';
  set_continuous(); 
  drop_time_track();
  drop_annots();
}

void edf_t::drop_annots()
{
  // drop all 'EDF Annot' signals from in-memory EDF
  // (i.e. part of making an EDF from an EDF+
  
  for (int s=0;s<header.ns;s++)
    if ( header.is_annotation_channel(s) )
      drop_signal( s );

  has_edf_annots = false;
  
}

void edf_t::drop_time_track()
{
  // means that the EDF will become 'continuous'
  set_continuous();

  // no TT in any case?
  if ( header.time_track() == -1 ) return;
  drop_signal( header.time_track() );
  
}


int edf_t::add_time_track( const std::vector<uint64_t> * tps )
{
  
  // if tps == NULL, this implies a continuous record
  //   - this will be the typical case -- i.e. if it is
  //     an EDF+D/discontinuous, then (by definition) we will
  //     have read in a time-track

  // however, one exception to this is when merging standard EDFs
  // to make a new EDF (--merge) and if there are gaps between files.
  // here we need to set the EDF+D time-track explicitly- which is
  // done by calling this function by having tps != NULL but a vector
  // of time-points for each record

  const bool contin = tps == NULL;
  
  if ( contin && ! header.continuous ) 
    return header.time_track();
  
  if ( ! header.edfplus )
    set_edfplus();

  
  // time-track already set?
  if ( contin && header.time_track() != -1 )
    return header.time_track();  
  
  // check EDF+D time-track size, if specified
  if ( ! contin )
    if ( tps->size() != header.nr )
      Helper::halt( "internal error: expecting " + Helper::int2str( header.nr )
		    + " records but given time-track for " + Helper::int2str( (int)tps->size() ) );


  // add a new time-track?
  
  if ( header.time_track() == -1 ) 
    {
      
      // update header
      ++header.ns;
      
      // set t_track channel
      header.t_track  = header.ns - 1;
      header.t_track_edf_offset = record_size; // i.e. at end of record
      
      const int16_t dmax = 32767;
      const int16_t dmin = -32768;
      
      // need to set a record size -- this should be enough?
      // default (defs/defs.cpp) is currently 15 (i.e. 30 chars)
      const int n_samples = globals::edf_timetrack_size;
      
      // how many existing 'EDF Annotations' tracks?
      int annot_tracks = 0 ; 
      
      std::map<std::string,int>::const_iterator jj = header.label_all.begin();
      while ( jj != header.label_all.end() )
	{
	  if ( Helper::imatch( jj->first  , "EDF Annotation" , 14 ) ) 
	    annot_tracks++;                     
	  ++jj;
	}
      
      header.label.push_back( "EDF Annotations" + ( annot_tracks > 0 ? Helper::int2str( annot_tracks ) : "" ) );
      header.annotation_channel.push_back( true );

      // note: annot, so not added to header/record signal map label2header

      header.transducer_type.push_back( "" );
      header.phys_dimension.push_back( "" );
      
      header.physical_min.push_back( 0 ); // ignored
      header.physical_max.push_back( 1 ); // ignored
      header.digital_min.push_back( dmin );
      header.digital_max.push_back( dmax );
      
      header.orig_physical_min.push_back( 0 ); // ignored
      header.orig_physical_max.push_back( 1 ); // ignored
      header.orig_digital_min.push_back( dmin );
      header.orig_digital_max.push_back( dmax );
      
      header.prefiltering.push_back( "" );
      header.n_samples.push_back( n_samples );
      header.signal_reserved.push_back( "" );  
      header.bitvalue.push_back( 1 ); // ignored
      header.offset.push_back( 0 );   // ignored
      if ( dense_samples ) dense_samples->append( {} );
    }
  
  if ( dense_samples ) return header.t_track;

  // create each 'TAL' timestamp, and add to record
  double dur_sec = header.record_duration;
  double onset = 0; // start at T=0 [ for EDF+C ], else uses tps[] below

  // uint64_t onset_tp = 0;
  // uint64_t dur_tp = header.record_duration_tp;

  // for each record
  int r = timeline.first_record();

  // counter (EDF+D only, to index tps[]) 
  int rc = 0;

  while ( r != -1 ) 
    {

      // either EDF+C or EDF+D times
      double tsec = contin ? onset : ( (*tps)[rc] / (double)globals::tp_1sec ) ;
      
      std::string ts = "+" + Helper::dbl2str( tsec , globals::time_format_dp ) + "\x14\x14\x00";
      
      // need to make sure that the record (i.e. other signals) 
      // are first loaded into memory...
      
      bool record_in_memory = loaded(r);
      
      if ( ! record_in_memory )
	{
	  
	  // this will be created with ns+1 slots (i.e. 
	  // already with space for the new timetrack, 
	  // so we can add directly)
	  
	  edf_record_t record( this ); 
	  
	  record.read( r );

	  records.insert( std::map<int,edf_record_t>::value_type ( r , record ) );

	}

	  
      //
      // Add the time-stamp as the new track (i.e. if we write as EDF+)
      //

      if ( contin )
	{
      
	  if ( ! record_in_memory ) // record structure already 'updated' from above
	    records.find(r)->second.add_annot( ts , header.t_track );
	  else // push_back on end of record
	    records.find(r)->second.add_annot( ts );
	}
      else
	{
	  // different logic for the EDF+D / --merge case

	  // here, we are adding a EDF+D time-track (from --merge)
	  // there will already be a time-track
	  records.find(r)->second.add_annot( ts , header.t_track );
	  
	}
      
      //
      // And mark the actual record directy (i.e. if this is used in memory)
      // for EDF+C  (if EDF+D, this does not matter)
      
      onset += dur_sec;
      //onset_tp += dur_tp;
      
      // next record [ used for EDF+D ]
      ++rc;
      
      r = timeline.next_record(r);
    }

  return header.time_track();

}



uint64_t edf_t::timepoint_from_EDF( int r )
{
  
  //
  // cached? (i.e. if done prior stream-read)
  //
  
  if ( cached_EDF_timepoints.find( r ) != cached_EDF_timepoints.end() )
    return cached_EDF_timepoints[ r ];

  if ( lsf_input )
    {
      const auto p = timeline.rec2tp.find(r);
      if ( p != timeline.rec2tp.end() ) return p->second;
      Helper::halt( "LSF record has no timing metadata" );
    }
  
  
  //
  // For indexed EDFZ, this is stored in the embedded index.
  //

  if ( file == NULL )
    return edfz->get_tindex( r );

    
  //
  // Read this is called when constructing a time-series for 
  // an existing EDF+D, only
  //
  
  if ( ! header.edfplus ) Helper::halt( "should not call timepoint_from_EDF for basic EDF");
  if (   header.continuous ) Helper::halt( "should not call timepoint_from_EDF for EDF+C");
  if (   header.time_track() == -1 ) Helper::halt( "internal error: no EDF+D time-track" );
  
  // allocate buffer space
  int ttsize = 2 * globals::edf_timetrack_size;  
  byte_t * p = new byte_t[ ttsize ];
  byte_t * p0 = p;
  
  // determine offset into EDF
  uint64_t offset = header_size + (uint64_t)(record_size) * r;      
  offset += header.time_track_offset(); 
  
  // time-track is record : edf->header.time_track 
  // find the appropriate record
#ifdef __EMSCRIPTEN__
  if (fseeko(file, offset, SEEK_SET) != 0 || fread(p, 1, ttsize, file) != ttsize)
    Helper::halt("could not read EDF+ time track in record " + Helper::int2str(r));
#else
  fseek( file , offset , SEEK_SET );

  // and read only time-track (all of it)
  size_t rdsz = fread( p , 1, ttsize , file );
#endif
  
  std::string tt( ttsize , '\x00' );

  int e = 0;
  for (int j=0; j < ttsize; j++)
    {      
      tt[j] = *p;
      if ( tt[j] == '\x14' || tt[j] == '\x15' ) break;
      ++p;
      ++e;
    }

  double tt_sec = 0;

  if ( ! Helper::str2dbl( tt.substr(0,e) , &tt_sec ) ) 
    Helper::halt( "problem converting time-track in EDF+: expecting a numeric onset, but found: " + tt.substr(0,e) );
  
  delete [] p0;
  
  uint64_t tp = globals::tp_1sec * tt_sec;

  // to handle floating point issues -- enforce that the last few digits of an EDF+ specified time-point should be zeros
  uint64_t div10 = tp % 10LLU ; 

  if ( div10 != 0 )
    {
      // round down, or up
      if ( div10 < 5 ) tp -= div10 ;
      else tp += 10LLU - div10;
    }
  
  // cache in case recalled 
  cached_EDF_timepoints[ r ] = tp;

  return tp; 
  
}
  
void edf_t::flip( const int s )
{
  if ( header.is_annotation_channel(s) ) return;
  logger << "  flipping polarity of " << header.label[s] << "\n";

  // get all data
  interval_t interval = timeline.wholetrace();
  slice_t slice( *this , s , interval );
  const std::vector<double> * d = slice.pdata();
  std::vector<double> rescaled( d->size() );
  
  for (int i=0;i<d->size();i++)  rescaled[i] = - (*d)[i];

  // update signal (and min/max in header)
  update_signal( s , &rescaled );
  
}

void edf_t::reverse( const int s )
{
  if ( s < 0 || s >= header.ns ) return;
  
  if ( header.is_annotation_channel(s) ) return;
  logger << "  reversing  " << header.label[s] << "\n";

  // get all data
  interval_t interval = timeline.wholetrace();
  slice_t slice( *this , s , interval );
  const std::vector<double> * d = slice.pdata();
  const int np = d->size();
  std::vector<double> reversed( np );
  for (int i=0;i<np;i++)
    reversed[i] = (*d)[np-i-1];
  update_signal_retain_range( s , &reversed );  
}



void edf_t::set_scale( const int s , double * min , double * max , double * clip_min , double * clip_max )
{
  if ( header.is_annotation_channel(s) ) return;

  interval_t interval = timeline.wholetrace();
  slice_t slice( *this , s , interval );
  const std::vector<double> * d = slice.pdata();
  std::vector<double> rescaled( d->size() );

  const bool do_minmax = min != NULL && max != NULL ; 
  
  double rng = do_minmax ? *max - *min : 0 ; 

  double emin , emax;
  // rescale
  for (int i=0;i<d->size();i++) 
    {
      rescaled[i] = (*d)[i];
      
      if ( clip_min && rescaled[i] < *clip_min ) rescaled[i] = *clip_min;
      if ( clip_max && rescaled[i] > *clip_max ) rescaled[i] = *clip_max;

      if ( do_minmax )
	{
	  if ( i == 0 )
	    {
	      emin = rescaled[i];
	      emax = rescaled[i];
	    }      
	  else if ( rescaled[i] < emin ) emin = rescaled[i];
	  else if ( rescaled[i] > emax ) emax = rescaled[i];
	}
    }
  
  // scale
  if ( do_minmax )
    {
      const bool not_flat = emax > emin;
      double erng = emax - emin; 
      if ( not_flat )
	for (int i=0;i<d->size();i++)
	  rescaled[i] = *min + rng * ( ( rescaled[i] - emin ) / erng  );  
      else
	for (int i=0;i<d->size();i++)
	  rescaled[i] = ( *min + *max ) / 2.0;

    }
  
  // update signal (and min/max in header)
  update_signal( s , &rescaled );

  // update headers
  logger << "  scaled " << header.label[s] ;
  if ( clip_min != NULL ) logger << " | clipped min = " << *clip_min;
  if ( clip_max != NULL ) logger << " | clipped max = " << *clip_max;
  if ( do_minmax ) logger << " | scaled between " << *min << " and " << *max ;
  logger << "\n";

}

void edf_t::rescale( const int s , const std::string & sc , const bool quietly )
{
  
  if ( header.is_annotation_channel(s) ) return;

  // allow case-insensitive matching
  bool is_mV = Helper::imatch( header.phys_dimension[s] , "mV" );
  bool is_uV = Helper::imatch( header.phys_dimension[s] , "uV" );
  bool is_V  = Helper::imatch( header.phys_dimension[s] , "V" );  

  bool rescale_from_mV_to_uV = is_mV && sc == "uV"; // *1000
  bool rescale_from_uV_to_mV = is_uV && sc == "mV"; // /1000
  
  bool rescale_from_V_to_uV = is_V && sc == "uV"; // * 1e6
  bool rescale_from_V_to_mV = is_V && sc == "mV"; // * 1e3
  
  if ( ! ( rescale_from_mV_to_uV || rescale_from_uV_to_mV 
	   || rescale_from_V_to_uV || rescale_from_V_to_mV ) ) 
    {
      //logger << " no rescaling needed\n";
      return;
    }

  // get all data
  interval_t interval = timeline.wholetrace();
  slice_t slice( *this , s , interval );
  const std::vector<double> * d = slice.pdata();
  std::vector<double> rescaled( d->size() );

  // get rescaling factor
  double fac = 1;
  if      ( rescale_from_uV_to_mV ) fac = 1.0/1000.0;
  else if ( rescale_from_mV_to_uV ) fac = 1000;
  else if ( rescale_from_V_to_mV )  fac = 1000;
  else if ( rescale_from_V_to_uV )  fac = 1000000;
  
  // rescale
  for (int i=0;i<d->size();i++) 
    {
      rescaled[i] = (*d)[i] * fac;
    }

  // update signal (and min/max in header)
  update_signal( s , &rescaled );

  // update headers
  if ( rescale_from_mV_to_uV || rescale_from_V_to_uV ) 
    {
      if ( ! quietly )
	logger << "  rescaled " << header.label[s] << " to uV\n";
      header.phys_dimension[s] = "uV";     
    }
  
  if ( rescale_from_uV_to_mV || rescale_from_V_to_mV ) 
    {
      if ( ! quietly )
	logger << "  rescaled " << header.label[s] << " to mV\n";
      header.phys_dimension[s] = "mV";
    }
}



void edf_t::minmax( signal_list_t & signals , const double * ppmin , const double * ppmax , const bool force )
{

  const int ns = signals.size();
  
  if ( ns == 0 ) return;
  
  const bool clip = ppmin != NULL || ppmax != NULL ; 
  
  // *either*
  //   set PMIN/PMAX to be equal across all channels in signals (set to equal the first) 
  // *or*
  //   if pmin or pmax is non-null, then set signal min/max to these values, do not change DMIN/DMAX

  if ( ! clip ) 
    {

      int16_t dmax = 0;
      int16_t dmin = 0;
      double pmin = 0 , pmax = 0;
      
      bool any_set = false;
      
      for (int s=0; s < ns; s++)
	{
	  
	  if ( ! header.is_data_channel( signals(s) ) ) continue;
	  
	  if ( ! any_set )
	    {
	      pmin = header.physical_min[ signals(s) ] ;
	      pmax = header.physical_max[ signals(s) ] ;	  
	      dmin = header.digital_min[ signals(s) ] ;
	      dmax = header.digital_max[ signals(s) ] ;
	      any_set = true;
	    }
	  else
	    {
	      if ( header.physical_min[ signals(s) ] < pmin ) pmin = header.physical_min[ signals(s) ];
	      if ( header.physical_max[ signals(s) ] > pmax ) pmax = header.physical_max[ signals(s) ];
	      if ( header.digital_min[ signals(s) ] < dmin ) dmin = header.digital_min[ signals(s) ];
	      if ( header.digital_max[ signals(s) ] > dmax ) dmax = header.digital_max[ signals(s) ];
	    }
	}
      
      //
      // now rescale each channel to these identical EDF scales
      //
      
      interval_t interval = timeline.wholetrace();
      
      for (int s=0; s < ns; s++)
	{
	  if ( ! header.is_data_channel( signals(s) ) ) continue;
	  
	  slice_t slice( *this , signals(s) , interval );
	  
	  const std::vector<double> * d = slice.pdata();
	  
	  update_signal( signals(s) , d , &dmin , &dmax , &pmin , &pmax );
	}
    
      return;
    }

  //
  // fix PMIN/PMAX
  //

  if ( clip ) 
    {

      interval_t interval = timeline.wholetrace();
      
      for (int s=0; s < ns; s++)
        {
          if ( ! header.is_data_channel( signals(s) ) ) continue;
	  
          slice_t slice( *this , signals(s) , interval );

          const std::vector<double> * d = slice.pdata();
	  
	  // clip, or as is
	  // if 'force ==T ', then only reduce range (i.e. to clip, never expand)
	  
	  const double pmin_value = ppmin != NULL ? 
	    ( force ? *ppmin 
	      : ( *ppmin > header.physical_min[ signals(s) ] ? *ppmin : header.physical_min[ signals(s) ] ) ) 
	    : header.physical_min[ signals(s) ] ; 

	  const double pmax_value = ppmax != NULL ?
	    ( force ? *ppmax
	      : ( *ppmax < header.physical_max[ signals(s) ] ? *ppmax : header.physical_max[ signals(s) ] ) )
	    : header.physical_max[ signals(s) ] ;
	 
	  // check we need to do any update - otherwise skip 
	  // i.e. MINMAX min=-2000 max=2000  
	  //   but if pmin/pmax is -100/+100 then nothing to do...

	  if ( force  
	       || *ppmin > header.physical_min[ signals(s) ] 
	       || *ppmax < header.physical_max[ signals(s) ] )
	    {
	      
	      logger << "  updating " << signals.label(s) << " to physical min / max = " << pmin_value << " / " << pmax_value << "\n";
	      
	      // null mean set dmin/dmax to full range
	      update_signal( signals(s) , d , NULL, NULL , &pmin_value , &pmax_value );
	    }
	}
      
     return;
    }
  
}


void edf_t::pack_samples( const std::vector<int> & signals )
{
  if ( dense_samples ) dense_samples->pack( signals );
}

const double * edf_t::sample_view( int signal , const interval_t & interval ,
                                     std::vector<double> & scratch , size_t & count )
{
  count = 0;
  if ( interval.empty() ) return nullptr;
  if ( signal < 0 || signal >= header.ns ) Helper::halt( "invalid signal requested for sample view" );
  if ( header.nr == 0 || header.n_samples[signal] <= 0 ) return nullptr;

  if ( dense_samples )
    {
      if ( globals::read_digital_values || header.is_annotation_channel( signal ) )
        Helper::halt( "sample-store=dense does not support this slice request" );
      int first_record, first_sample, last_record, last_sample;
      if ( ! resolve_sample_interval( *this , signal , interval.start , interval.stop ,
                                      first_record , first_sample , last_record , last_sample ) )
        return nullptr;
      return dense_samples->slice( signal , first_record , first_sample , last_record , last_sample ,
                                   scratch , count );
    }
  scratch = fixedrate_signal( interval.start , interval.stop , signal , 1 ,
                              nullptr , nullptr , nullptr , nullptr );
  count = scratch.size();
  return scratch.data();
}

namespace {

struct sample_stats_t
{
  double mean = 0, sd = 0, rms = 0, skew = 0, kurt = 0, min = 0, max = 0;

  sample_stats_t( const double * values , size_t n , bool minimal )
  {
    for ( size_t i = 0; i < n; ++i ) mean += values[i];
    mean /= double(n);
    if ( minimal ) return;

    min = max = values[0];
    double squares = 0, m2 = 0, m3 = 0, m4 = 0, kurt_m2 = 0;
    for ( size_t i = 0; i < n; ++i )
      {
        const double x = values[i];
        const double centered = x - mean;
        squares += x * x;
        m2 += centered * centered;
        m3 += centered * centered * centered;
        m4 += std::pow( centered , 4 );
        kurt_m2 += std::pow( centered , 2 );
        if ( x < min ) min = x;
        if ( x > max ) max = x;
      }
    sd = std::sqrt( m2 / double(n - 1) );
    rms = std::sqrt( squares / double(n) );
    skew = m3 / ( n * sd * sd * sd );
    const double variance = kurt_m2 / double(n);
    kurt = ( m4 / double(n) ) / ( variance * variance ) - 3;
  }
};

void select_sample_ranks( double * begin , double * end ,
                          std::vector<size_t>::const_iterator first ,
                          std::vector<size_t>::const_iterator last , double * origin )
{
  if ( first == last ) return;
  const auto mid = first + ( last - first ) / 2;
  double * nth = origin + *mid;
  std::nth_element( begin , nth , end );
  select_sample_ranks( begin , nth , first , mid , origin );
  select_sample_ranks( nth + 1 , end , mid + 1 , last , origin );
}

std::map<int,double> sample_percentiles( const double * values , size_t n ,
                                         bool percentiles , bool median )
{
  std::map<int,size_t> requested;
  if ( percentiles )
    {
      requested = { {1, size_t(n * 0.01)}, {2, size_t(n * 0.02)}, {5, size_t(n * 0.05)},
                    {95, size_t(n * 0.95)}, {98, size_t(n * 0.98)}, {99, size_t(n * 0.99)} };
      for ( int i = 0; i < 9; ++i )
        requested[10 + i * 10] = size_t(n * ( 0.1 + i * 0.1 ));
    }
  // Key 0 is the lower median. It is distinct from the P50 rank for even n.
  if ( median ) requested[0] = ( n - 1 ) / 2;
  if ( requested.empty() ) return {};

  std::vector<size_t> ranks;
  for ( const auto & item : requested ) ranks.push_back( item.second );
  std::sort( ranks.begin(), ranks.end() );
  ranks.erase( std::unique( ranks.begin(), ranks.end() ), ranks.end() );
  std::vector<double> scratch( values , values + n );
  select_sample_ranks( scratch.data(), scratch.data() + n, ranks.begin(), ranks.end(), scratch.data() );

  std::map<int,double> result;
  for ( const auto & item : requested ) result[item.first] = scratch[item.second];
  return result;
}

}

bool edf_t::basic_stats( param_t & param )
{
  
  // Run through each record
  // Get min/max
  // Calculate RMS for each signal
  // Get mean/median/SD and skewness/kurtosis (excess 'kurt' or standard 'kurt3' )
  // optinoally, display a histogram of observed values (and figure out range)
  
  std::string signal_label = param.requires( "sig" );  

  signal_list_t signals = header.signal_list( signal_label );

  
  bool by_epoch = param.has( "epoch" );

  bool hist = param.has( "encoding" );
  
  const int ns = signals.size();
  
  
  int required_sr = param.has( "sr-under" ) ? param.requires_int( "sr-under" ) : 0 ; 

  const bool minimal = param.has( "min" ) || param.has( "minimal" );

  const bool run_pcts = param.has( "pct" ) ? param.yesno("pct") : true ;

  // kurtosis() returns 'excess kurtosis - normal has 0, so +3 back, if require original)
  const double kurt_adj = param.has( "kurt3" ) ? 3 : 0 ; 
  
  // dynamics?
  const bool calc_dynamics = param.has( "dynam" );
  if ( calc_dynamics ) by_epoch = true; // implies 'epoch'
  qdynam_t qd;
  if ( calc_dynamics )
    qd.init( *this , param );
  
  if ( dense_samples )
    {
      std::vector<int> selected;
      for ( int s = 0; s < ns; ++s )
        if ( header.is_data_channel( signals(s) ) && header.sampling_freq( signals(s) ) > 0 &&
             ( ! required_sr || header.sampling_freq( signals(s) ) <= required_sr ) )
          selected.push_back( signals(s) );
      dense_samples->pack( selected );
    }

  logger << "  processing:";
    
  for (int s=0; s<ns; s++)
    {
      
      //
      // skip annotation channels
      //
      
      if ( header.is_annotation_channel( signals(s) ) ) continue;

      //
      // SR requirements?
      //

      if ( required_sr != 0 && header.sampling_freq( signals(s) ) > required_sr ) continue;

      if ( header.sampling_freq( signals(s) ) == 0 ) continue;
	   
      //
      // Output signal
      //
      
      writer.level( header.label[ signals(s) ] , globals::signal_strat );

      //
      // Mean, variance, skewmess/kurtosis, RMS, min, max based on per-epoch stats
      //
            
      std::vector<double> e_mean, e_median , e_sd, e_rms, e_skew, e_kurt;
      
      double t_min = 0 , t_max = 0;
      
      logger << " " << header.label[ signals(s) ] ;
      
      
      //
      // EPOCH-level statistics first
      //
      
      if ( by_epoch ) 
	{

	  timeline.first_epoch();  
	  	  
	  //
	  // Iterate over epcohs
	  //
	  
	  while ( 1 ) 
	    {
	      
	      int epoch = timeline.next_epoch();      
	      
	      if ( epoch == -1 ) break;
	      
	      interval_t interval = timeline.epoch( epoch );
	      
	      //
	      // Get data 
	      //

              std::vector<double> scratch;
              size_t n = 0;
              const double * d = sample_view( signals(s), interval, scratch, n );
              if ( n < 2 ) continue;

              const sample_stats_t stats( d, n, minimal );
              auto pct = sample_percentiles( d, n, !minimal && run_pcts, true );
              const double median = pct.at(0);
              pct.erase(0);
              const double mean = stats.mean;
              const double sd = stats.sd;
              const double rms = stats.rms;
              const double skew = stats.skew;
              const double kurt = stats.kurt + kurt_adj;
              const double min = stats.min;
              const double max = stats.max;

	      //
	      // Output
	      //
	      
	      writer.epoch( timeline.display_epoch( epoch ) );

	      writer.value( "N" , static_cast<int>( n ) );
	      
	      writer.value( "MEAN" , mean );

	      writer.value( "MEDIAN" , median );

	      if ( ! minimal )
		{
		  writer.value( "MAX"  , max  );
		  writer.value( "MIN"  , min  );	      
		  
		  if ( Helper::realnum( skew ) )
		    writer.value( "SKEW" , skew );
		  
		  if ( Helper::realnum( kurt ) )
		    writer.value( "KURT" , kurt );
		  
		  writer.value( "RMS"  , rms  );
		  writer.value( "SD"  , sd  );

		  if ( run_pcts )
		    {
		      std::map<int,double>::const_iterator pp = pct.begin() ;
		      while ( pp != pct.end() )
			{
			  if ( pp->first == -1 )
			    writer.value( ( "P001" ) + Helper::int2str( pp->first ) , pp->second ) ;
			  else		    
			    writer.value( ( pp->first < 10 ? "P0" : "P" ) + Helper::int2str( pp->first ) , pp->second ) ;
			  ++pp;
			}
		    }
		}

	      //
	      // Dynamics?
	      //

	      if ( calc_dynamics )
		{
		  const int e = timeline.display_epoch( epoch ) - 1;
		  qd.add( writer.faclvl_notime() , "MEAN" , e  , mean );
		  qd.add( writer.faclvl_notime() , "MEDIAN" , e  , median );
		  if ( ! minimal )
		    {
		      qd.add( writer.faclvl_notime() , "SD" , e  , sd );
		      qd.add( writer.faclvl_notime() , "SKEW" , e  , skew );
		      qd.add( writer.faclvl_notime() , "KURT" , e  , kurt );
		    }
		}

	      
	      //
	      // Record
	      //
	      
	      e_mean.push_back( mean );

	      e_median.push_back( median );

	      if ( ! minimal )
		{
		  if ( t_min == 0 && t_max == 0 ) 
		    { 
		      t_min = min; 
		      t_max = max; 
		    } 
		  
		  if ( min < t_min ) t_min = min;
		  if ( max > t_max ) t_max = max;
		  
		  e_sd.push_back( sd );
		  e_rms.push_back( rms );	  
		  e_skew.push_back( skew );
		  e_kurt.push_back( kurt );
		}
	    }
	  
	  writer.unepoch();
	  
	  
	}

      //
      // report dynamics
      //

      if ( calc_dynamics )
	qd.proc_all();
      
      //
      // Whole-signal level output
      //
      
      interval_t interval = timeline.wholetrace();
      
      std::vector<double> scratch;
      size_t n = 0;
      const double * d = sample_view( signals(s), interval, scratch, n );
      if ( ! n ) continue;

      const sample_stats_t stats( d, n, minimal );
      writer.value( "MEAN" , stats.mean );

      if ( ! minimal )
        {
          const double rms = stats.rms;
          const double sd = stats.sd;
          const double skew = stats.skew;
          const double kurt = stats.kurt + kurt_adj;
          const double min = stats.min;
          const double max = stats.max;
          const auto pct = sample_percentiles( d, n, run_pcts, false );

	  //
	  // Output
	  //
	  	  
	  writer.value( "MAX"  , max  );
	  writer.value( "MIN"  , min  );      	  
	  writer.value( "SKEW" , skew );
	  writer.value( "KURT" , kurt );
	  
	  
	  writer.value( "RMS"  , rms  );
	  writer.value( "SD"  , sd  );

	  if ( run_pcts )
	    {
	      std::map<int,double>::const_iterator pp = pct.begin() ;
	      while ( pp != pct.end() ) 
		{
		  writer.value( ( pp->first < 10 ? "P0" : "P" ) + Helper::int2str( pp->first ) , pp->second ) ;
		  ++pp;
		}
	    }
	}
      
      //
      // Also, same strata:  summaries of epoch-level statistics
      //
      
      if ( by_epoch && e_mean.size() > 0 )
	{

	  const int ne = e_mean.size(); 

	  // means
	  double med_mean  = median_destroy( &e_mean[0] , ne );
	  double med_median = median_destroy( &e_median[0] , ne );
	  writer.value( "MEAN_MD" , med_mean );
	  writer.value( "MEDIAN_MD" , med_median );

	  writer.value( "NE" , timeline.num_total_epochs() );	  
	  writer.value( "NE1" , ne );
	  
	  if ( ! minimal )
	    {
	      
	      writer.value( "RMS_MN"  , MiscMath::mean( e_rms  ) );
	      writer.value( "SKEW_MN" , MiscMath::mean( e_skew ) );
	      writer.value( "KURT_MN" , MiscMath::mean( e_kurt ) );

	      writer.value( "RMS_MD"  , MiscMath::median( e_rms  ) );
	      writer.value( "SKEW_MD" , MiscMath::median( e_skew ) );
              writer.value( "KURT_MD" , MiscMath::median( e_kurt ) );

	    }
	}

      
      //
      // Optional, encoding 
      //
      
      // verbose output: every unique value / count 
      if ( hist )
	{
	  
	  std::map<double,int> counts;
	  for (size_t i = 0 ; i < n ; i++ )
	    counts[ d[i] ]++;
	  
	  writer.value( "OBS_ENCODING" , (int)counts.size() );
	  
	  // largest possible EDF digital span
	  
	  int span_obs = header.digital_max[ signals(s) ] - header.digital_min[ signals(s) ] + 1;
	  
	  int zero_cells = span_obs - counts.size();
	  
	  writer.value( "MAX_ENCODING" , span_obs );
	  writer.value( "PCT_ENCODING" , counts.size() / (double)span_obs );
	  
	  std::map<double,int>::const_iterator ii = counts.begin();
	  while ( ii != counts.end() )
	    {
	      writer.level( ii->first , globals::value_strat );
	      writer.value( "CNT" , ii->second );
	      ++ii;
	    }
	  writer.unlevel( "VAL" );

	}
      
      //
      // Next channel
      //
            
    }

  logger << "\n";
  

  //
  // All done
  //

  writer.unlevel( globals::signal_strat );
  
  return true;
  
}




bool signal_list_t::match( const std::set<std::string> * inp_signals ,
			   std::string * l ,
			   const std::set<std::string> & slabels )
{

  //  std::cout << " IN signal_list_t::match() \n";
  
  // inp_signals : list of input signals (EDF or subset of) / any-CASE

  // l : label to match : any-case, and we usually want to preserve
  // this, but matching is done in case-insensitive manner

  // slabels :
  
  // exact match? (i.e. no "|" alternatives specified)
  // old:   if ( inp_signals->find(*l) != inp_signals->end() ) return true; 
  // new: for case-insensitive match, we need to explicitly consider each
  std::set<std::string>::const_iterator cc = inp_signals->begin();
  while ( cc != inp_signals->end() )
    {
      if ( Helper::iequals( *l , *cc ) )
	{
	  // optionally, change case to match primary if exact match
	  if ( ! globals::retain_alias_case ) *l = *cc;
	  return true;
	}
      ++cc;
    }
  
  // alternatively, as an alias?  
  if ( cmd_t::label_aliases.find( Helper::toupper( *l ) ) != cmd_t::label_aliases.end() )
    {
      *l = cmd_t::label_aliases[ Helper::toupper( *l ) ];
      // now, does this match?
      // old: return inp_signals->find(*l) != inp_signals->end() ;
      // new: loop over each (as above)
      std::set<std::string>::const_iterator cc = inp_signals->begin();
      while ( cc != inp_signals->end() )
	{
	  if ( Helper::iequals( *l , *cc ) ) return true;
	  ++cc;
	}
      return false;
    }
  
  // subset match (i.e. one of x|y|z)
  // if both 'x' and 'y' exist, always pick 'x' first
  
  std::set<std::string>::const_iterator ii = inp_signals->begin();
  while ( ii != inp_signals->end() )
    {
      std::vector<std::string> tok = Helper::parse( *ii , "|" );
      for (int i=0;i<tok.size();i++) 
	{
	  
	  // if gone preferred value exists in some other slot, then this is not a match
	  // i.e. only include one selection, the preferred one
	  if ( i>0 && slabels.find( tok[0] ) != slabels.end() )  break; 
	    
	  if ( *l == tok[i] ) 
	    {
	      // swap in 'preferred' name (2nd, optionally change case to match primary)	      
	      if ( i>0 || ! globals::retain_alias_case ) *l = tok[0];
	      return true;
	    }
	}
      ++ii;
    }    
  return false;
}








bool edf_t::append( const std::string & filename , 
		    const std::vector<std::string> & channels , 
		    const std::vector<std::vector<std::vector<double> > > & data ) 
{

  // data[rec][channels][samples]
  
  if ( channels.size() == 0 ) return false;
  if ( data.size() == 0 ) return false;

  //
  // Read header of the original (base) EDF
  //

  annotation_set_t base_annotations;
  
  edf_t base( &base_annotations );

  base.attach( filename , "." , NULL , true ); // true implies silent mode (no console logs)

  
  //
  // Check this is not EDFZ
  //
  
  if ( base.edfz )
    Helper::halt( "cannot append to EDFZ" );

  
  //
  // key measures
  //
  //  base.header.ns      # of signals
  //  base.header.nr      # of records (will be increased)
  //  base.header.recdur  # irrelevant

  //  base.header.label[i]       channel label, should match EXACTLY data[r].first
  //  base.header.n_samples[i]   # samples per reccord for signal i, should match data[r][s].size() 
  
  const int n_new_records = data.size();

  //
  // Check all original channels exist, and have correct n_samples[]
  //  - allow for different order
  //  - ignore channels in new data but not present in the original
  
  std::map<std::string,int> ch2slot;
  for (int s=0; s<channels.size(); s++)
    ch2slot[ channels[s] ] = s;

  // consider each original channel - all must be present in the new 
  // data -- but now the order and # does not otherwise have to align
  // we will use ch2ch[] below to select the correct channel from the new 
  // data 
  
  std::vector<int> ch2ch( base.header.ns );
  for (int s=0; s<base.header.ns; s++)
    {
      if ( ch2slot.find( base.header.label[s] ) == ch2slot.end() )
	Helper::halt( "could not find " + base.header.label[s] + " in the to-be-appended data" );
      ch2ch[s] = ch2slot[ base.header.label[s] ];
    }
  
  // if ( base.header.ns != channels.size() )
  //   Helper::halt( "must have exactly same set of channels to append to an EDF" );
  
  // for (int s=0; s<base.header.ns; s++)
  //   if ( channels[s] != base.header.label[s] )
  //     Helper::halt( "must have exactly the same order of channels to append to an EDF" );
  


  //
  // Just check first record, but **assume** all records have the same length (will be checked when writing)
  //
  
  // not required any more: allowing more channels in new data (which will be ignored)
  // if ( data[0].size() != base.header.ns )
  //   Helper::halt( "data[] must exactly match EDF # of channels" );
  
  // nb ch2ch[] mapping from original to new slots
  for (int s=0; s < base.header.ns; s++)
    if ( data[0][ ch2ch[s] ].size() != base.header.n_samples[s] )
      Helper::halt( "data[] must have exactly the same # of samples per record to append" );
  
  //
  // Store key values : these necessarily match the original/base
  //

  const int orig_nr = base.header.nr;
  const int orig_ns = base.header.ns;
  const std::vector<std::string> orig_label = base.header.label;
  const std::vector<double> orig_physical_min = base.header.physical_min;
  const std::vector<double> orig_physical_max = base.header.physical_max;
  const std::vector<int> orig_digital_min = base.header.digital_min;
  const std::vector<int> orig_digital_max = base.header.digital_max;
  const std::vector<int> orig_nsamples = base.header.n_samples;

  //
  // All looks okay, so close original
  //

  base.init();

  //
  // Re-open for reading and writing 
  //

  FILE * mergefile = NULL;
    
  if ( ( mergefile = LunaIO::fopen_utf8( filename , "rb+" ) ) == NULL )
    Helper::halt( "problem opening " + filename + " to edit header" );

  //
  // Update NR in headar
  //

  std::string c = Helper::int2str( n_new_records + orig_nr );
  c.resize(8,' ');
  fseek( mergefile , 236 , SEEK_SET );  
  fwrite( c.data() , 1 , 8 , mergefile );
  
  //
  // Go to end of file 
  //

  fseek( mergefile , 0, SEEK_END); 

  const int nr = data.size();

  //
  // Precompute EDF offset/bv
  //

  std::vector<double> bv( orig_ns );
  std::vector<double> os( orig_ns );

  for (int s=0; s<orig_ns; s++)
    {      
      bv[s] = ( orig_physical_max[s] - orig_physical_min[s] ) / (double)( orig_digital_max[s] - orig_digital_min[s] );
      os[s] = ( orig_physical_max[s] / bv[s] ) - orig_digital_max[s];
    }
  
  //
  // Iterate over records
  //
  std::map<std::string,int> clippings;
  
  for (int r = 0 ; r < nr ; r++ )
    {
      
      for (int s=0;s<orig_ns;s++)
	{

	  const int nsamples = orig_nsamples[s];

	  // nb. select the correct slot from the new data using ch2ch[]
	  // otherwise, below use s rather than ch2ch[s] as we are 
	  // placing into slot s
	  const std::vector<double> & d = data[r][ ch2ch[s] ];
	  
	  if ( d.size() != nsamples ) 
	    Helper::halt( "hmm... internal error in append()" );
	  
	  const double pmin = orig_physical_min[s] ;
	  const double pmax = orig_physical_max[s] ;
	  
	  for (int j=0;j<nsamples;j++)
	    {

	      double pvalue = d[j];

	      //
	      // range checking
	      //
	      
	      if ( pvalue < pmin )
		{
		  ++clippings[ orig_label[s] ];
		  pvalue = pmin;
		}
	      else if ( pvalue > pmax )
		{
		  ++clippings[ orig_label[s] ];
		  pvalue = pmax;
		}

	      //
	      // physical --> digital scaling [ double --> int16_t ] 
	      //
	      
	      int16_t dvalue = edf_record_t::phys2dig( pvalue , bv[s] , os[s] );

	      //
	      // write in little-endian
	      //
	      
	      char a , b;
              edf_record_t::dec2tc( dvalue , &a, &b );	      
              fputc( a , mergefile );
              fputc( b , mergefile );


	    } // next sample
	} // next channel
    } // next record


  //
  // warnings?
  //

  if ( clippings.size() > 0 )
    {
      logger << "  *** warning: physical values outside of EDF-header specified physical min/max ranges:\n";
      std::map<std::string,int>::const_iterator cc = clippings.begin();
      while ( cc != clippings.end() )
	{
	  logger << "   " << cc->second << " samples for " << cc->first << "\n";
	  ++cc;
	}
    }
  
  //
  // all done, close up the file 
  //

  fclose( mergefile );

  logger << "  appended " << n_new_records << " to " << filename << ", and updated header\n";

  return true;
}


void edf_t::set_headers( param_t & param )
{

  
  if ( param.has( "id" ) )
    {
      header.patient_id = param.value( "id" ) ;
      // also update edf.id
      id = header.patient_id;
      // this will not change any DB output though
      logger << "  set 'id' to " << header.patient_id << "\n";
      if ( header.patient_id.size() > 80 )
	logger << "  *** warning - 'id' will be truncated to 80 characters if saved as EDF\n";
      if ( ! Helper::is_ascii( header.patient_id ) )
	logger << "  *** warning - 'id' contains non-ASCII characters which are not valid in EDF headers\n";
    }

  if ( param.has( "recording-info" ) )
    {
      header.recording_info = param.value( "recording-info" ) ;
      logger << "  set 'recording-info' to " << header.recording_info << "\n";
      if ( header.recording_info.size() > 80 )
        logger << "  *** warning - 'recording-info' will be truncated to 80 characters if saved as EDF\n";
      if ( ! Helper::is_ascii( header.recording_info ) )
        logger << "  *** warning - 'recording-info' contains non-ASCII characters which are not valid in EDF headers\n";
    }
  
  if ( param.has( "start-date" ) )
    {
      header.startdate = param.value( "start-date" );
      logger << "  set 'start-date' to " << header.startdate << "\n";
      if ( header.startdate.size() > 8 )
        logger << "  *** warning - 'start-date' will be truncated to 8 characters if saved as EDF\n";
    }

  if ( param.has( "start-time" ) )
    {
      header.starttime = param.value( "start-time" );
      logger << "  set 'start-time' to " << header.starttime << "\n";
      if ( header.starttime.size() > 8 )
        logger << "  *** warning - 'start-time' will be truncated to 8 characters if saved as EDF\n";
    }

  const bool no_annot_channels = true;
  
  signal_list_t signals = header.signal_list( param.value( "sig" ) , no_annot_channels );  
  
  const int ns = signals.size();

  for (int s=0;s<ns;s++)
    {

      const int slot = signals(s);
      
      // transducer_type
      // phys_dimension
      // prefiltering

      if ( param.has( "transducer" ) )
	{
	  header.transducer_type[ slot ] = param.value( "transducer" );
	  logger << "  set " << signals.label(s) << " 'transducer' to " << header.transducer_type[ slot ] << "\n";
	  if ( s == 0 && header.transducer_type[ slot ].size() > 80 )
	    logger << "  *** warning - 'transducer' will be truncated to 80 characters if saved as EDF\n";	  
	}

      if ( param.has( "physical-dimension" ) )
        {
          header.phys_dimension[ slot ] = param.value( "physical-dimension" );
	  logger << "  set " << signals.label(s) << " 'physical-dimension' to " << header.phys_dimension[ slot ] << "\n";
          if ( s == 0 && header.phys_dimension[ slot ].size() > 8 )
            logger << "  *** warning - 'physical-dimension' will be truncated to 8 characters if saved as EDF\n";
        }
      else if ( param.has( "unit" ) )
	{
          header.phys_dimension[ slot ] = param.value( "unit" );
	  logger << "  set " << signals.label(s) << " 'unit' to " << header.phys_dimension[ slot ] << "\n";
	  if ( s == 0 && header.phys_dimension[ slot ].size() > 8 )
            logger << "  *** warning - 'unit' will be truncated to 8 characters if saved as EDF\n";
        }

      if ( param.has( "prefiltering" ) )
        {
          header.prefiltering[ slot ] = param.value( "prefiltering" );
	  logger << "  set " << signals.label(s) << " 'prefiltering' to " << header.prefiltering[ slot ] << "\n";
          if ( s == 0 && header.prefiltering[ slot ].size() > 80 )
            logger << "  *** warning - 'prefiltering' will be truncated to 80 characters if saved as EDF\n";
        }
      
    }
  
}


void edf_t::update_edf_pointers( edf_t * p )
{
  for (int r = 0 ; r < header.nr_all; r++)
    {
      std::map<int,edf_record_t>::iterator it = records.find(r);
      if ( it == records.end() ) continue;
      it->second.edf = p;
    }
}


void edf_t::preread( param_t & param )
{
  if ( dense_samples )
    {
      const signal_list_t signals = header.signal_list( param.requires( "sig" ) );
      std::vector<int> selected;
      for ( int s = 0; s < signals.size(); ++s )
        if ( header.is_data_channel( signals(s) ) ) selected.push_back( signals(s) );
      dense_samples->pack( selected );
      return;
    }

  logger << "  preloading all records...\n";
  read_records( 0 , header.nr_all - 1 );
}


void edf_t::combine( param_t & param )
{
  bool make_sum = param.has( "sum" );
  bool make_median = param.has( "median" );
  bool make_mean = param.has( "mean" ) ;
  if ( make_sum + make_median + make_mean != 1 )
    Helper::halt( "can only specify one of sum, median or mean" );

  // new channel is the term
  const std::string newch = param.requires( make_sum ? "sum"
					    : ( make_median ? "median" : "mean" ) );
  
  // must be unique
  if ( header.has_signal( newch ) )
    Helper::halt( newch + " already exists in the EDF" );
       
  // requires 1+ signals
  signal_list_t signals = header.signal_list( param.requires( "sig" ) );

  const int ns = signals.size();
  
  if ( ns < 1 ) Helper::halt( "no selected channels found" );
  if ( ns == 1 ) { make_sum = true; make_mean = make_median = false; }
  if ( ns == 2 && make_median ) { make_mean = true; make_median = false; } 

  // check against the # of channels specified
  // should always match is sig is '*' but ensure we don't count as N=1
  int ns_req = 0;
  if ( param.value( "sig" ) == "*" ) ns_req = header.ns;
  else ns_req = param.strvector( "sig" ).size();

  if ( ns != ns_req )
    {
      if ( param.has( "allow-missing" ) )
	logger << "  *** only found " << ns << " of " << ns_req << " requested signals (allowing due to 'allow-missing')\n";
      else
	Helper::halt( "expecting " + Helper::int2str( ns_req )
		      + " but only found " + Helper::int2str( ns )
		      + " channels; add 'allow-missing' option to allow this" );
    }

  
  logger << "  creating new channel " << newch << " as the "
	 << ( make_mean ? "mean" : ( make_median ? "median" : "sum" ) )
	 << " of " << ns << " channels:";
  for (int s=0; s<ns; s++) logger << " " << signals.label(s);
  logger << "\n";
    
  //
  // check SR for all channels  
  //
  
  const int sr = (int)header.sampling_freq( signals(0) );
  
  for (int s=1;s<ns;s++) 
    if ( header.n_samples[ signals(s) ] != header.n_samples[ signals(0) ] )
      Helper::halt( "all signals must have similar sampling rates" );
  
  // build new channel
  //
  
  std::vector<double> x;
  
  // number of samples points per record for reference
  const int np = header.n_samples[ signals(0) ];
  
  int rec = timeline.first_record();
  while ( rec != -1 )
    {
      ensure_loaded( rec );

      edf_record_t & record = records.find(rec)->second;

      // points (rows) by signals (cols)
      std::vector<std::vector<double> > sigdata( np );
      for ( int i=0; i<np; i++) sigdata[i].resize(ns,0);
      
      // get data
      for (int s=0;s<ns;s++) 		
	{
	  std::vector<double> y = record.get_pdata( signals(s) );
	  for (int i=0; i<np; i++) sigdata[i][s] = y[i];
	}

      // combine
      if ( make_mean )
	for (int i=0; i<np; i++) x.push_back( MiscMath::mean( sigdata[i] ) );
      else if ( make_median )
	for (int i=0; i<np; i++) x.push_back( MiscMath::median( sigdata[i] ) );
      else if ( make_sum )
	for (int i=0; i<np; i++) x.push_back( MiscMath::sum( sigdata[i] ) );
      
      // next record
      rec = timeline.next_record(rec);       
    }
  
  // add signal
  add_signal( newch , sr , x );
  
}


bool edf_t::stream_read()
{
  
  // header will be attached;  load entire file w/out any 
  // fseek(), i.e. stream through the whole thing; 
  // for EDF+, this will get the timeline 

  logger << " preloading all " << header.nr_all << " records...\n";

  //read_records( 0 , header.nr_all - 1 );

  // this will only ever be called
  //  1) just after reading the edf header
  //  2) before any other records have been read
  // i.e. we can *assume* we are positioned to go ahead and
  // read all nr_all records as is, storing the signals wee
  // care about, and optionally (for EDF+) populating the
  // EDF timepoints too

  
  // allocate buffer for a single record  
  byte_t * p = new byte_t[ record_size ];

  byte_t * p0 = p; // for 'free' after reading all

  
  // expecting an EDF+D timestamps? (first annot of first EDF Annotations channel)
  const bool edfd = header.edfplus && ! header.continuous;
  
  int ttsize = edfd ? 2 * globals::edf_timetrack_size : 0 ; 
  
  
  // read every record
  for (int r = 0; r < header.nr_all; r++)
    {      
      
      // only needed for EDF+
      bool got_time = edfd ? false : true; 
      
      edf_record_t record( this ); 
      
      // point to the start of the buffer
      p = p0;
      
      // read record into buffer (either from unindexed EDFZ or EDF)     
      size_t rdsz = edfz2 != NULL ?
	edfz2->read( p , record_size ) :
	fread( p , 1, record_size , file ) ;
      	      
      //std::cout << " read " << r << " / " << header.nr_all << " --> " << rdsz << "\n";
      
      if ( rdsz != record_size ) Helper::halt( "problem preloading EDF " + filename + " - truncated file at record " + Helper::int2str( r + 1 ) + " of " + Helper::int2str( header.nr_all ) + "\n"
					       "for details, gunzip and then reload w/out preload=T" );
      
      // which signals/channels do we actually want to read?
      // header : 0..(ns-1)
      // from record data : 0..(ns_all-1), from which we pick the 'ns' entries is 'channels'
      // data[] is already created for 'ns' signals
  
      // for convenience, use name 'channels' below
      std::set<int> & channels = inp_signals_n;
      
      int s = 0;

      for (int s0=0; s0 < header.ns_all; s0++)
	{
	  
	  // need to EDF-based header, i.e. if skipped signal still need size to skip
	  const int nsamples = header.n_samples_all[s0];
	  
	  //
	  // skip this signal?
	  //
	  
	  if ( channels.find( s0 ) == channels.end() )
	    {	  
	      p += 2 * nsamples;
	      continue;
	    }
      
	  
	  //
	  // Data or annotation channel? (note: lookup is based on 's' not
	  // 's0', i.w. loaded channels, not all EDF channels
	  //
	  
	  bool annotation = header.is_annotation_channel( s );
	  
	  //
	  // s0 : actual signal in EDF
	  // s  : where this signal will land in edf_t
	  //
	  
	  if ( ! annotation ) 
	    {
	      
	      for (int j=0; j < nsamples ; j++)
		{
		  int16_t d = edf_record_t::tc2dec( *p ,  *(p+1)  ); 
		  p += 2;
		  record.data[s][j] = d;	      
		}
	    }
	  else // read as a ANNOTATION
	    {

	      // expecing a TAL EDF+D timestamp?
	      if ( edfd && ! got_time ) 
		{
		  byte_t * pt = p;
		  
		  // extract tt
		  std::string tt( ttsize , '\x00' );
		  
		  int e = 0;
		  for (int j=0; j < ttsize; j++)
		    {      
		      tt[j] = *pt;
		      if ( tt[j] == '\x14' || tt[j] == '\x15' ) break;
		      ++pt;
		      ++e;
		    }
		  
		  double tt_sec = 0;
	  
		  if ( ! Helper::str2dbl( tt.substr(0,e) , &tt_sec ) ) 
		    Helper::halt( "problem converting time-track in EDF+: expecting a numeric onset, but found: " + tt.substr(0,e) );

		  uint64_t tp = globals::tp_1sec * tt_sec;
	  
		  // to handle floating point issues -- enforce that
		  // the last few digits of an EDF+ specified
		  // time-point should be zeros
		  
		  uint64_t div10 = tp % 10LLU ; 
	  
		  if ( div10 != 0 )
		    {
		      //      std::cout << " fixin " << tp << "\t" << div100 << "\t";
		      // round down, or up
		      if ( div10 < 5 ) tp -= div10 ;
		      else tp += 10LLU - div10;
		      //      std::cout << tp << "\n";
		    }
	  
		  //std::cout << " READ [ " << tt.substr(0,e) << " ]\t" << tt_sec << "\t" << tp << "\n";
		  
		  // cache (so that timepoint_from_EDF() doesn't try to revisit the EDF+D)	  
		  cached_EDF_timepoints[ r ] = tp;

		  // indicate, for this record, that we've got the timestamp
		  got_time = true;
		}

	      
	      // because for a normal signal, each sample takes 2 bytes,
	      // here we read twice the number of datapoints
	      
	      for (int j=0; j < 2 * nsamples; j++)
		{
		  record.data[s][j] = *p;
		  p++;		  
		}	  
	      
	    }
	  
	  // next signal
	  ++s;
	  
	}
     

      //
      // Add record
      //      
      
      records.insert( std::map<int,edf_record_t>::value_type( r , record ) );
      
      
      //
      // Next record
      //
    }
  
  //
  // Clean up
  //
  
  delete [] p0;
  
  return true;


}
