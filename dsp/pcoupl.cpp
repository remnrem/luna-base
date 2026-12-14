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

#include "dsp/pcoupl.h"
#include "param.h"
#include "edf/edf.h"
#include "edf/slice.h"
#include "dsp/hilbert.h"
#include "db/db.h"
#include "miscmath/miscmath.h"

#include <algorithm>
#include <cmath>
#include <sstream>

extern writer_t writer;
extern logger_t logger;

namespace {

constexpr int phase_bin_width = 20;
constexpr int phase_bin_count = 360 / phase_bin_width;

bool numeric_metadata( const instance_t & event , const std::string & field , double & value )
{
  const avar_t * mark = event.find( field );
  if ( mark == NULL || mark->is_missing() ) return false;

  const globals::atype_t type = mark->atype();
  if ( type == globals::A_DBL_T || type == globals::A_INT_T )
    value = mark->double_value();
  else if ( type == globals::A_TXT_T )
    {
      // Unspecified metadata types in .annot files may be loaded as text.
      std::istringstream input( mark->text_value() );
      if ( !( input >> value ) || !( input >> std::ws ).eof() ) return false;
    }
  else
    return false;

  return std::isfinite( value );
}

void write_meta_modulation( const std::vector<double> & values ,
                            const std::vector<double> & sine ,
                            const std::vector<double> & cosine )
{
  writer.value( "META_N" , (int)values.size() );
  if ( values.size() >= 4 )
    {
      // R-squared of value ~ 1 + sin(phase) + cos(phase).
      const double ss = MiscMath::covariance( sine , sine );
      const double cc = MiscMath::covariance( cosine , cosine );
      const double sc = MiscMath::covariance( sine , cosine );
      const double yy = MiscMath::covariance( values , values );
      const double det = ss * cc - sc * sc;
      if ( yy > 0 && det > 1e-12 )
        {
          const double sy = MiscMath::covariance( sine , values );
          const double cy = MiscMath::covariance( cosine , values );
          const double r2 = ( cc*sy*sy + ss*cy*cy - 2*sc*sy*cy ) / ( det*yy );
          if ( std::isfinite( r2 ) )
            {
              writer.value( "META_R2" , std::clamp( r2 , 0.0 , 1.0 ) );
              return;
            }
        }
    }
  writer.missing_value( "META_R2" );
}

void write_metadata( const std::set<std::string> & fields ,
                     const std::map<uint64_t,std::vector<const instance_t *>> & instances ,
                     const std::vector<uint64_t> & anchor_times ,
                     const itpc_t & itpc )
{
  for ( const std::string & field : fields )
    {
      std::vector<double> bins[phase_bin_count];
      std::vector<double> values, sine, cosine;

      for ( size_t i = 0; i < anchor_times.size(); ++i )
        {
          if ( ! itpc.event_included[i] || ! std::isfinite( itpc.phase[i] ) ) continue;
          const double phase = itpc.phase[i];
          const int bin = hilbert_t::phase_bin( phase , phase_bin_width , phase_bin_count );
          for ( const instance_t * event : instances.at( anchor_times[i] ) )
            {
              double value;
              if ( ! numeric_metadata( *event , field , value ) ) continue;
              bins[bin].push_back( value );
              values.push_back( value );
              sine.push_back( std::sin( phase ) );
              cosine.push_back( std::cos( phase ) );
            }
        }

      writer.level( field , "META" );
      write_meta_modulation( values , sine , cosine );
      for ( int b = 0; b < phase_bin_count; ++b )
        {
          writer.level( b * phase_bin_width + phase_bin_width / 2 , "PHASE" );
          writer.value( "META_N" , (int)bins[b].size() );
          if ( bins[b].empty() ) writer.missing_value( "META_MEAN" );
          else writer.value( "META_MEAN" , MiscMath::mean( bins[b] ) );
        }
      writer.unlevel( "PHASE" );
    }
  writer.unlevel( "META" );
}

} // namespace

void dsptools::phase_coupling( edf_t & edf , param_t & param )
{
  
  // slow signals

  signal_list_t signals = edf.header.signal_list( param.requires( "sig" ) );  
  const int ns = signals.size();  
  if ( ns == 0 ) return;
  
  // events
  if ( ! param.has( "events" ) ) Helper::halt( "requires events to point to one or more annotation classes" );
  std::set<std::string> evts = param.strset( "events" );
  if ( evts.size() == 0 ) return;
  const std::set<std::string> meta_fields = param.strset( "meta" );
  if ( param.has( "meta" ) && ( meta_fields.empty() || meta_fields.count( "" ) || param.value( "meta" ) == "" ) )
    Helper::halt( "meta requires one or more annotation metadata fields" );

  // anchor : 0, 1, 2:  start(default) mid end
  int anchor = 0;
  if ( param.has( "anchor" ) )
    {
      if ( param.value( "anchor" ) == "mid" || param.value( "anchor" ) == "middle" ) anchor = 1;
      else if ( param.value( "anchor" ) == "end" || param.value( "anchor" ) == "stop" ) anchor = 2;
    }
  
  // permutations
  const int nreps = param.has( "nreps" ) ? param.requires_int( "nreps" ) : 1000 ; 
  if ( nreps < 0 ) Helper::halt( "nreps must be non-negative, but found: " + Helper::int2str( (int)nreps ) );

  // default is to permute within intervals
  const bool epoch_perm = param.has( "perm-whole-trace" ) ? false : true; 
  
  // epoch size
  double epoch_sec = 0;
  if ( epoch_perm )
    {
      // if epoch-based permutation w/ generic epochs, we need to define a fixed epoch length 
      if ( edf.timeline.generic_epochs() )
	{
	  if ( param.has( "fixed-epoch-dur" ) )
	    epoch_sec = param.requires_dbl( "fixed-epoch-dur" );
	  else
	    Helper::halt( "cannot run within-epoch permutation with generic epochs: add fixed-epoch-dur or perm-whole-trace" );
	}
      else
	{
	  if ( ! edf.timeline.epoched() ) 
	    edf.timeline.ensure_epoched();
	  epoch_sec = edf.timeline.epoch_length();	  	  
	}
      logger << "  using epoch duration of " << epoch_sec << "s for within-epoch shuffling\n";
    }
  

  //
  // make narrowband filtered on-the-fly?
  //

  const bool narrowband_input = param.has( "narrowband" );
  
  const double phase_lwr = (!narrowband_input) ? param.requires_dbl( "lwr" ) : 0;
  const double phase_upr = (!narrowband_input) ? param.requires_dbl( "upr" ) : 0;
  const double fir_ripple = param.has( "ripple" ) ? param.requires_dbl( "ripple" ) : 0.01 ;
  const double fir_tw = param.has( "tw" ) ? param.requires_dbl( "tw" ) : 0.5 ;
  
  
  //
  // for each channel
  //
  
  std::vector<double> Fs = edf.header.sampling_freq( signals );
  
  for (int s=0; s<ns; s++)
    {
      // skip annot channels
      if ( edf.header.is_annotation_channel( signals(s) ) ) continue;
      
      writer.level( signals.label(s) , globals::signal_strat );

      logger << "  processing " << signals.label(s) << "\n";

      // get all data
      slice_t slice( edf , signals(s) , edf.timeline.wholetrace() );
      	
      // signals
      const std::vector<double> * slow = slice.pdata();
      
      // time-points
      const std::vector<uint64_t> * tps = slice.ptimepoints();
      
      // filter-Hilbert
      hilbert_t * p_hilbert;

      if ( narrowband_input )
	{
	  p_hilbert = new hilbert_t( *slow );
	  logger << "  done Hilbert...\n";
	}
      else
	{
	  p_hilbert = new hilbert_t( *slow , Fs[s] , phase_lwr , phase_upr , fir_ripple , fir_tw );
	  logger << "  done filter-Hilbert...\n";
	}

      //
      // verbose output?
      //

      const bool verbose = param.has( "verbose" );
      
      
      //
      // for each event
      //

      std::set<std::string>::const_iterator ee = evts.begin();
      while ( ee != evts.end() )
	{
	  
	  //
	  // get time-points
	  //

	  annot_t * annot = edf.annotations->find( *ee );
	  if ( annot == NULL ) { ++ee; continue; }
	  
	  writer.level( *ee  , globals::annot_strat );

	  logger << "   - processing " << *ee << "\n";

	  // convert annotation time-points to sample-pointns for this signal;
	  // if the anchor is more than one sample-rate interval, implies it is 
	  // in a gap or off the grid, so ignore those.
	  
	  std::set<uint64_t> evt_tp;
          // Counts retain their unique-anchor behavior. Metadata retains each
          // annotation instance, including separate events at the same time.
          std::map<uint64_t,std::vector<const instance_t *>> meta_instances;
	  
	  const annot_map_t & events = annot->interval_events;
	  
	  annot_map_t::const_iterator aa = events.begin();
	  while ( aa != events.end() )
	    {	      
	      const interval_t & interval = aa->first.interval;
	      
	      // get anchor
	      uint64_t atp = anchor == 0 ? interval.start : ( anchor == 2 ? interval.stop - 1LLU : interval.mid() ) ;
	      
	      // add to sorted list
	      evt_tp.insert( atp );
              if ( ! meta_fields.empty() ) meta_instances[atp].push_back( aa->second );
	      
	      ++aa;
	    }
	  
	  //
	  // convert tps -> sps;   this might be a discontinous EDF, so we can't just 
	  // scale by SR;  other ways to do, but given sorted just do something dumb here
	  //
	  
	  const int np = tps->size();
	  
	  const uint64_t delta = globals::tp_1sec / Fs[s] ; 
	  
	  std::vector<int> evt_sp;
          std::vector<uint64_t> meta_anchor_times;
	  
	  int idx = 0;
	  int cnt = 0;
	  std::set<uint64_t>::const_iterator ii = evt_tp.begin();
	  while ( ii != evt_tp.end() )
	    {
	      // all done?
	      if ( idx == np ) break;
	      
	      // not yet?
	      if ( *ii > (*tps)[idx] && *ii - delta > delta )
		{
		  ++idx; // advance candidate tp, stick w/ same event
		  continue;
		}
	      
	      // passed by ?
	      if ( (*tps)[idx] > *ii && (*tps)[idx] - *ii > delta ) 
		{
		  ++ii; // advance event
		  continue;
		}
	      	      
	      // else implies a match
	      evt_sp.push_back( idx );
              if ( ! meta_fields.empty() ) meta_anchor_times.push_back( *ii );
	      ++cnt;

	      // track
	      if ( verbose ) 
		{
		  writer.level( cnt , globals::count_strat );
		  //writer.value( "T" , (*tps)[idx] );
		  //writer.value( "SP" , idx );		  
		}

	      // move to next event
	      ++ii;
	    }
	  
	  logger << "  mapped " << evt_sp.size() << " of " << evt_tp.size() << " events\n";
	  
	  if ( verbose ) 
	    writer.unlevel( globals::count_strat );	  
	  
	  //
	  // coupling analysis
	  //

	  itpc_t itpc = p_hilbert->phase_events( evt_sp , 
						 NULL , // no mask
						 nreps ,
						 Fs[s] ,
						 epoch_sec ,  // opt: within-epoch shuffle
						 true         // stratify by slow signal phase bin
						 );
	  
	  
	  //
	  // Outputs
	  //
	  
	  writer.value( "N" , (int)evt_sp.size() );
	  writer.value( "MAG" , itpc.itpc.obs );
	  writer.value( "MAG_EMP" , itpc.itpc.p );
	  writer.value( "MAG_NULL" , itpc.itpc.mean );
	  writer.value( "MAG_Z" , ( itpc.itpc.obs - itpc.itpc.mean ) / itpc.itpc.sd );
	  
	  if ( itpc.angle.obs > -9 )
	    writer.value( "ANGLE" , itpc.angle.obs );

	  //
	  // asymptotic significance of coupling test; under
	  // the null, give mean rate of 'significant'
	  // (P<0.05) coupling
	  //
	  
	  writer.value( "PV" , itpc.pv.obs ) ;
	  if ( nreps )
	    writer.value( "SIGPV_NULL" , itpc.sig.mean ) ;
	  	  
	  //
	  // phase bins
	  //
	  
	  if ( nreps )	       
	    {
	      for (int b = 0 ; b < phase_bin_count ; b++ )
		{
		  writer.level( b * phase_bin_width + phase_bin_width / 2 , "PHASE" );
		  writer.value( "OVERLAP"      , itpc.phasebin[b].obs );
		  writer.value( "OVERLAP_EXP"   , itpc.phasebin[b].mean );
		  writer.value( "OVERLAP_EMP"    , itpc.phasebin[b].p );
		  
		  if ( itpc.phasebin[b].sd > 0 ) 
		    {
		      double Z = ( itpc.phasebin[b].obs - itpc.phasebin[b].mean ) / itpc.phasebin[b].sd ; 
		      writer.value( "OVERLAP_Z" , Z );
		    }
		}
	      writer.unlevel( "PHASE" );
	    }
	  
          if ( ! meta_fields.empty() )
            write_metadata( meta_fields , meta_instances , meta_anchor_times , itpc );

	  ++ee;
	} // next annotation					  
      
      writer.unlevel( globals::annot_strat );

      // free hilbert
      delete p_hilbert;
      p_hilbert = NULL;
	
    } // next signal
  
  writer.unlevel( globals::signal_strat );
  
  // all done
}






