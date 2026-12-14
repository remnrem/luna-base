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

#include <cmath>
#include <limits>

#include "timeline/timeline.h"
#include "param.h"

#include "edf/edf.h"
#include "edf/slice.h"
#include "db/db.h"
#include "helper/logger.h"
#include "annot/annotate.h"  // for root_match()
#include "dsp/spline.h"
#include "helper/token-eval.h"



// ----------------------------------------------------------------------------
//
// S2A diagnostics...


// struct PhaseBinStats {
//   int64_t cycles = 0;
//   double tot[12] = {0};   // total seconds per bin across all cycles
// };

// static inline double wrap360(double x) {
//   x = fmod(x, 360.0);
//   if (x < 0) x += 360.0;
//   return x;
// }

// static inline int bin_index_30(double deg0_360) {
//   int b = int(floor(deg0_360 / 30.0)); // 0..11
//   if (b < 0) b = 0;
//   if (b > 11) b = 11;
//   return b;
// }


// // Diagnostic binning by integrating time along unwrapped phase.
// PhaseBinStats diag_bin_by_unwrapped_phase(const std::vector<double>& ph_deg_0_360,
//                                           const std::vector<uint64_t>& tp,
//                                           double tp_duration_sec) // globals::tp_duration
// {
//   PhaseBinStats st;
//   const int n = (int)ph_deg_0_360.size();
//   if (n < 2 || tp.size() != ph_deg_0_360.size()) return st;

//   // Build a simple unwrap in degrees: add 360 whenever wrapped.
//   std::vector<double> u(n);
//   u[0] = ph_deg_0_360[0];
//   double add = 0.0;
//   for (int i = 1; i < n; ++i) {
//     double cur = ph_deg_0_360[i];
//     double prev_wrapped = ph_deg_0_360[i-1];
//     if (cur < prev_wrapped) add += 360.0;   // wrap
//     u[i] = cur + add;
//   }

//   // Count cycles by change in floor(u/360)
//   auto cyc_index = [&](double uu) -> int64_t { return (int64_t)floor(uu / 360.0); };

//   for (int i = 1; i < n; ++i) {
//     double u0 = u[i-1];
//     double u1 = u[i];
//     if (u1 <= u0) continue;

//     const double dt = double(tp[i] - tp[i-1]) * tp_duration_sec;
//     if (dt <= 0) continue;

//     // Track cycles crossed in this interval (usually 0)
//     int64_t c0 = cyc_index(u0);
//     int64_t c1 = cyc_index(u1);
//     if (c1 > c0) st.cycles += (c1 - c0);

//     // Split dt across bins crossed between u0 and u1.
//     double t_rem = dt;
//     double a = u0;
//     double b = u1;

//     while (a < b) {
//       // current bin edge geometry on the unwrapped axis
//       double w = wrap360(a);
//       int bi = bin_index_30(w);

//       // next bin edge in wrapped coordinates (30,60,...,360)
//       double next_edge_w = 30.0 * (bi + 1);
//       // distance in degrees to next edge along the *unwrapped* axis
//       double deg_to_edge = next_edge_w - w;
//       if (deg_to_edge <= 0) deg_to_edge += 360.0; // should not happen, but safe

//       double a_edge = a + deg_to_edge; // unwrapped degree where bin ends
//       double seg_end = (a_edge < b) ? a_edge : b;

//       // allocate time proportionally to phase distance
//       double frac = (seg_end - a) / (u1 - u0);
//       double dt_seg = frac * dt;

//       st.tot[bi] += dt_seg;
//       a = seg_end;
//     }
//   }

//   return st;
// }

// // convenience printer
// void print_diag_bins(const PhaseBinStats& st) {
//   std::cout << "diag cycles = " << st.cycles << "\n";
//   for (int b = 0; b < 12; ++b) {
//     double mean = (st.cycles > 0) ? (st.tot[b] / double(st.cycles)) : 0.0;
//     std::cout << "B" << (b+1 < 10 ? "0" : "") << (b+1) << "\t" << mean << "\n";
//   }
// }



// struct BinAcc {
//   int64_t waves = 0;
//   double tot[12] = {0};   // total seconds in each bin across waves
// };


// // Integrate time-in-bin over samples [start, stop] (inclusive indices into ph/tp).
// // Assumes ph is wrapped 0..360. Locally unwraps within the wave.
// static void accumulate_bins_over_wave(const std::vector<double>& ph,
//                                       const std::vector<uint64_t>& tp,
//                                       int start, int stop,
//                                       double tp_duration_sec,
//                                       BinAcc* acc)
// {
//   if (!acc) return;
//   if (stop <= start) return;
//   if (start < 0 || stop >= (int)ph.size()) return;

//   // local unwrap u[k] for k=0..m-1
//   const int m = stop - start + 1;
//   std::vector<double> u(m);
//   u[0] = ph[start];
//   double add = 0.0;
//   for (int k = 1; k < m; ++k) {
//     double cur = ph[start + k];
//     double prev = ph[start + k - 1];
//     if (cur < prev) add += 360.0;
//     u[k] = cur + add;
//   }

//   // integrate each sample interval
//   for (int k = 1; k < m; ++k) {
//     double u0 = u[k-1];
//     double u1 = u[k];
//     if (u1 <= u0) continue;

//     double dt = double(tp[start + k] - tp[start + k - 1]) * tp_duration_sec;
//     if (dt <= 0) continue;

//     double a = u0;
//     double b = u1;

//     while (a < b) {
//       double w = wrap360(a);
//       int bi = bin_index_30(w);

//       double next_edge_w = 30.0 * (bi + 1);    // 30,60,...,360
//       double deg_to_edge = next_edge_w - w;
//       if (deg_to_edge <= 0) deg_to_edge += 360.0;

//       double a_edge = a + deg_to_edge;
//       double seg_end = (a_edge < b) ? a_edge : b;

//       double frac = (seg_end - a) / (u1 - u0);
//       double dt_seg = frac * dt;

//       acc->tot[bi] += dt_seg;
//       a = seg_end;
//     }
//   }

//   acc->waves += 1;
// }

//-----------------------------------------


extern writer_t writer;
extern logger_t logger;

// implementations of various timeline-based functions - or those
// that work with combinations of annots/signals/epochs/records
// and so do not obviously fit somewhere else
//

//  S2A (two versions; orig, + waveform version)
//  A2S
//  SPANNING
//  ANNOTS
//  MEANS
//  META
//  AXA

// also:
//  internal annot2sp() function (used by spindles analysis)
//  helper function for S2A(waveform)  s2a_helper() 

uint64_t s2a_interp( const std::vector<double> * d ,
                     const std::vector<uint64_t> * tp ,
                     const int i ,
                     const double t );

void timeline_t::annot2signal( const param_t & param )
{

  // create a new signal based on one or more annotations
  if ( ! param.has( "annot" ) ) Helper::halt( "no annotations specified: e.g. annot=A1,A2" );
  std::vector<std::string> anames = param.strvector_xsigs( "annot" );

  // SR of new signals: may be fractional/sub-1Hz (e.g. sr=0.2 with 30s
  // records), but must give an integer number of samples per EDF record
  const double sr = param.requires_dbl( "sr" );
  if ( sr <= 0 ) Helper::halt( "sr must be positive, but found: " + Helper::dbl2str( sr ) );

  const double nspr_d = sr * edf->header.record_duration;
  const int nspr = (int) std::lround( nspr_d );
  if ( nspr < 1 || std::fabs( nspr_d - nspr ) > 1e-6 )
    Helper::halt( "sr * EDF record duration (" + Helper::dbl2str( edf->header.record_duration )
		  + "s) must be a positive integer number of samples per record; "
		  + "use RECORD-SIZE to change the record size" );

  // use instance ID as a numeric value e.g. for NREMC 1 , 2 , 3 
  const bool numeric_instance = param.has( "numeric-inst" );

  // if not otherwise specified, use annot names as new channel labels
  std::vector<std::string> labels = param.has( "label" ) ? param.strvector( "label" ) : anames;

  if ( anames.size() != labels.size() )
    Helper::halt( "label size does not match annot size" );

  // get whole signal size for this SR

  const int np = nspr * edf->header.nr;

  const uint64_t srtp = (uint64_t) std::llround( globals::tp_1sec / sr );

  // create synthetic signal, 0/1 for presence/absence of the annotation
  for (int a=0; a<anames.size(); a++)
    {
      // does annot exist?
      annot_t * annot = edf->annotations->find( anames[a] );
      if ( annot == NULL ) continue;

      // get all events
      const annot_map_t & events = annot->interval_events;

      // new channel to be populated/added to EDF
      std::vector<double> adat( np , 0 );

      annot_map_t::const_iterator aa = events.begin();
      while ( aa != events.end() )
	{

	  const interval_t & interval = aa->first.interval;
	  
	  // convert from time-points to (nearest) sample-points
	  // (after removing the N+1 end point in annotations)
	  
	  int start = interval.start / srtp;
	  int stop  = (interval.stop-1LLU) / srtp;
	  
	  if ( start < 0 || stop >= np )
	    Helper::halt( "internal error in timeline_t::annot2signal()" );

	  double value = 1;
	  if ( numeric_instance )
	    {
	      if ( aa->first.id == "" || aa->first.id == "." )
		value = 0;
	      else
		{
		  // set value to numeric
		  if ( ! Helper::str2dbl( aa->first.id , &value ) )
		    Helper::halt( "requires numeric instance IDs" ); 
		}
	    }
	  
	  // populate (up to and including the start/stop, as we removed the final +1 TP above)
	  for (int p=start; p<=stop; p++)
	    adat[p] = value;

	  // next annotation
	  ++aa;
	}

      //
      // track total time implicated
      //
   
      int points = 0;
      for (int i=0;i<adat.size();i++) if ( adat[i] > 0 ) ++points;
      double seconds = points / sr;
      int minutes = seconds / 60.0;
      if ( minutes > 0 )
	seconds -= minutes * 60.0;

   
      //
      // write as a new signal
      //
   
      logger << "  adding " << events.size() << " "
	     << anames[a] << " annotations (spanning ";
      if ( minutes > 0 ) logger << minutes << " min " << seconds << " sec)";
      else logger << seconds << " sec)";

      if ( numeric_instance )
	logger << " as numeric instance-ID signal " << labels[a] << "\n";
      else
	logger << " as 0/1 signal " << labels[a] << "\n";
   
      // pass -nspr: i.e. n_samples per record directly (exact for sub-1Hz SRs)
      edf->add_signal( labels[a]  , -(double)nspr , adat );

    }
   
}



void timeline_t::signal2annot( const param_t & param )
{

  //
  // handled separately
  //

  if ( param.has( "waves" ) )
    return signal2annot_cuts( param );
  
  //
  // signal to use
  //

  std::string signal_label = param.requires( "sig" );

  signal_list_t signals = edf->header.signal_list( signal_label );

  if ( signals.size() == 0 ) Helper::halt( "could not find any signals: " + signal_label );

  const int ns = signals.size();


  //
  // S2A encoding
  //

  // encoding=LABEL,lwr,upr
  // encoding=label,val,+win
  // bins=min,max,n
  // q=N
  // pos/neg         --> only make annots for above/below X (abs)
  // pos-pct/neg-pct --> only make annots for above/below X (percentile)
  // encoding=0,360  --> but need to make separate values, i.e. otherwise will be
  //                     one big annot; so cut at zero-crossnnigs (phase 0)
  
  //  VALUE :  X    // --> X+EPS
  //           X-Y
  //           X+Y  // eps

  if ( ! ( param.has( "encoding" )
	   || param.has( "encoding2" )
	   || param.has( "bins" )
	   || param.has( "q")
	   || param.has( "pos" )
	   || param.has( "neg" )
	   || param.has( "pos-pct" )
	   || param.has( "neg-pct" ) )
       ) 
    Helper::halt( "no valid encoding\n"
		  "    encoding=label,value,...\n"
		  " or encoding2=label,value1,value2,...\n"
		  " or bins=min,max,n\n"
		  " or waves/half-waves\n"
		  " or q=n\n"
		  " or pos/neg=value\n"
		  " or pos-pct/neg-pct=pct" );

  bool e2 = param.has( "encoding" );
  bool e3 = param.has( "encoding2" );
  bool eb = param.has( "bins" );
  bool eq = param.has( "q" );
  bool etop = param.has( "pos" );
  bool ebot = param.has( "neg" );
  bool etopp = param.has( "pos-pct" );  
  bool ebotp = param.has( "neg-pct" );

  if ( e2 + e3 + eb + eq + etop + ebot + etopp + ebotp > 1 )
    Helper::halt( "can only specify one of encoding|encoding2|bins|q|waves|half-waves|pos|neg|pos-pct|neg-pct" );

  std::string bin_label = "";
  if ( param.has( "bin-label" ) ) bin_label = param.value( "bin-label" );
  else if ( param.has( "no-bin-label" ) ) bin_label = "";
  else if ( eb ) bin_label = "B";
  else if ( eq ) bin_label = "Q";
  else if ( etop || etopp ) bin_label = "POS";
  else if ( ebot || ebotp ) bin_label = "NEG";

  std::vector<std::string> enc; 
  int nxy = -1;

  const int nq = eq ? param.requires_int( "q" ) : 0 ; 

  if ( eq && ( nq < 1 || nq > 200 ) )
    Helper::halt( "q value must be between 1 and 200, but found: " + Helper::int2str( (int)nq ) );

  double th = 0;
  if ( etop ) th = param.requires_dbl( "pos" );
  else if ( etopp ) th = param.requires_dbl( "pos-pct" );
  else if ( ebot ) th = param.requires_dbl( "neg" );
  else if ( ebotp ) th = param.requires_dbl( "neg-pct" );

  if ( etopp || ebotp )
    if ( th <= 0 || th >= 1 )
      Helper::halt( "percentile thresholds must be between 0 and 1, but found: " + Helper::dbl2str( th ) );
   
  //
  // get encodings (although Q-encodings and topp/botp are signal specific, so do below)
  //

  if ( e2 ) 
    {
      enc = param.strvector( "encoding" );
      nxy = 2;
    }
  else if ( e3 ) 
    {
      enc = param.strvector( "encoding2" );
      nxy = 3;
    }
  else if ( ! ( eq || etop || ebot || etopp || ebotp ) ) // bins
    {
      // make 'encoding2' style string
      std::vector<double> b = param.dblvector("bins");
      if ( b.size() != 3 ) Helper::halt( "expecting bins=min,max,n, but found: " + Helper::int2str( (int)b.size() ) + " values" );
      const int n = b[2];
      const double bmin = b[0];
      const double bmax = b[1];
      if ( bmin >= bmax || n == 0 ) Helper::halt( "expecting bins=min,max,n with min < max and n > 0, but found: " + Helper::stringize( b ) );
      const double binc = (b[1] - b[0] ) / (double)n;
      logger << "  setting " << n << " bins of interval size " << binc << "\n";

      nxy = 3;
      enc.clear();
      int ndigs = MiscMath::num_digits( n );
      for (int i=0; i<n; i++)
	{
	  enc.push_back( bin_label + Helper::zero_pad( i+1 , ndigs ) ); // annotate label
	  enc.push_back( Helper::dbl2str( bmin + i * binc ) );
	  enc.push_back( Helper::dbl2str( bmin + (i+1) * binc ) );
	}
    }

  if ( enc.size() % nxy != 0 )
    Helper::halt( "requires " + Helper::int2str( nxy) + " args per encoding value" );


  //
  // Either make one annot class (and labels are instances)
  //  or each label --> a distinct class
  //

  const bool use_class = param.has( "class" );

  std::string class_name = use_class ? param.value( "class" ) : "" ; 

  //
  // Append channel name to label as instance ID 
  //

  const bool add_ch_label = param.has( "add-channel-label" ) ? param.yesno( "add-channel-label" ) : false ; 

  //
  // Span EDF discontinuities or no?
  //

  bool span_disc = param.has( "span-gaps" );


  //
  // Parse encodings
  //

  // encode first (label) with XX,1  XX,2  etc to allow
  // duplicate labels; but remove those when printing to annots
  std::map<std::string,std::pair<double,double> > e;

  int num_digs = MiscMath::num_digits( enc.size() );

  for (int i=0; i<enc.size(); i += nxy )
    {

      // make each label unique , i.e. to have a one-to-many mapping
      // of labels to ranges
      std::string label = enc[i] + "," + Helper::zero_pad(i , num_digs) ;
       
      double ex = 0 ;
      if ( ! Helper::str2dbl( enc[i+1] , &ex ) )
	Helper::halt( "bad numeric value for encoding" + enc[i+1] );

      // default window
      bool window = true;
      double ey = 0.05;
   
      // 'encoding2' or 'bins'
      if ( e3 || eb )
	{
	  if ( ! Helper::str2dbl( enc[i+2] , &ey ) )
	    Helper::halt( "bad numeric value for encoding" + enc[i+2] );
	  
	  window = enc[i+2].substr(0,1) == "+" ;
   
	  if ( ! window ) 
	    {
	      if ( ey < ex )
		{
		  double t = ex;
		  ex = ey;
		  ey = t;
		}
	    }
	}

      if ( window )
	{
	  double w = ey;
	  ey = ex + w;
	  ex -= w;	  
	}           
   
      // record
      e[ label ] = std::make_pair( ex , ey );

    }

  // handle abs-threshold (pos/neg) cases (-pct variants below)
  // but add e[] here just so output below is correct (i.e. 1 annot)
  if ( etop || ebot || etopp || ebotp )
    e[ bin_label ] = std::make_pair( th , th );

  logger << "  encoding " << ( eq ? nq : e.size() ) << " annotation instances\n";


  //
  // For each signal
  //

  for (int s=0; s<ns; s++)
    {
   
      if ( edf->header.is_annotation_channel( signals(s) ) )
	continue;
   
      //
      // get signal data
      //

      const std::string ch_label = signals.label(s);

      slice_t slice( *edf , signals(s) , wholetrace() );  

      std::vector<double> * d = slice.nonconst_pdata();  
      
      const std::vector<uint64_t> * tp = slice.ptimepoints();

      //
      // Get quantiles?
      //

      if ( eq )
	{
	  // wipe any current encoding
	  e.clear();

	  int num_digs = MiscMath::num_digits(nq);
	  
	  const double pi = 1 / (double)nq;
	  double p = 0;
	  for (int i=0; i<nq; i++)
	    {
	      const double lwr = MiscMath::percentile( *d , p );
	      const double upr = MiscMath::percentile( *d , i == nq-1 ? 1.0 : p + pi );
	      e[ bin_label + Helper::zero_pad(i+1,num_digs) ] = std::make_pair( lwr , upr );
	      p += pi;	      
	    }
	}

      if ( etop || etopp )
	{
	  // wipe any current encoding
	  e.clear();	  
	  const double upr = etopp ? MiscMath::percentile( *d , 1-th ) : th;
	  e[ bin_label ] = std::make_pair( upr , upr ); // only use 1 val
	}

      if ( ebot || ebotp )
	{
          // wipe any current encoding
	  e.clear();
          const double lwr = ebotp ? MiscMath::percentile( *d , th ) : th;
          e[ bin_label ] = std::make_pair( lwr , lwr ); // only use 1 val	  
	}


      //
      // Naming
      //
      //
      //  e[][int] : key is 'bin' label (e.g. B1, or POS; can be set by bin-label) 
      //    --> by default, this is assigned as the 'class' name
      //    --> if class=XXX then label class name is XXX, and label --> annotation instance ID
      //    --> if add-channel-label=T, then label appended to class label
      //
      //   class  add-ch      class    inst
      //   F      F           label    .
      //   =XX    F           XX       label
      //   F      T           label_CH .
      //   =XX    T           XX_CH    label
      
      //
      // Add annot class? (but not adding a channel label)
      //
      
      int sr = edf->header.sampling_freq( signals(s) );
      uint64_t dt = globals::tp_1sec / sr ;
	
      std::map<std::string,std::pair<double,double> >::const_iterator ee = e.begin();
      
      while ( ee != e.end() )
	{
	  
	  const std::string & label = ee->first;	  

	  // remove xxx,N uniquificaiton
	  const std::vector<std::string> ll = Helper::parse( label , "," );
	  const std::string display_label = ll.size() == 0 ? "." : ll[0] ;
      	    
	  double ex = ee->second.first;
	  double ey = ee->second.second;
	  
	  // get annot_t to add to/
	  //   (note: if exists, then add() returns existing set, so earier
	  //          to use add() rather than find() ) 
	  
	  std::string class_label = use_class ? class_name : display_label ;
	  std::string inst_label  = use_class ? display_label      : "."   ;
	  if ( add_ch_label ) class_label += "_" + ch_label;
	  
	  annot_t * a = annotations->add( class_label );
	  
	  if ( a == NULL ) Helper::halt( "internal error in signal2annot()" );
	  
	  // iterate over signal points, find in-range intervals	  
	  const int n = d->size();
	  if ( n == 0 ) {++ee; continue; }
	  
	  bool in;
	  if      ( etop || etopp ) in = (*d)[0] >= ex;
	  else if ( ebot || ebotp ) in = (*d)[0] <= ex;
	  else                      in = (*d)[0] >= ex && (*d)[0] <= ey ;
	  
	  uint64_t start = (*tp)[0];
	  
	  int cnt = 0;

	  //	  std::cout << " n = " << n << "\n";

	  for (int i=0; i<n; i++)
	    {

	      // did we just cross a gap, or is this the last data-point?
	      bool gap = span_disc ? false : ( i != 0 ? discontinuity( *tp , sr , i-1 , i ) : false ) ; 
	      
	      // if ( gap )
	      // 	std::cout << " GAP " << i << " of " << n << "\n";
	      
	      // last observed sample?
	      bool end = i == n - 1;
	      
	      // still in region?
	      bool in1;
	      if      ( etop || etopp ) in1 = (*d)[i] >= ex;
	      else if ( ebot || ebotp ) in1 = (*d)[i] <= ex;
	      else                      in1 = (*d)[i] >= ex && (*d)[i] <= ey;
	      
	      // end of an interval? 
	      if ( in && ( gap || end || ! in1 ) ) 
		{	      
		  
		  // 1-past-end encoding
		  uint64_t stop = end ? last_time_point_tp + 1LLU : (*tp)[i] ;
		  
		  // but adjust for gap (i.e. one sample point from prior point) 
		  if ( gap )
		    {
		      stop = (*tp)[i-1] + dt;
		      //std::cout << "adjusting " << start << " --> " << (*tp)[i] << " becomes " << stop << "\n";
		    }
		  
		  a->add( inst_label , interval_t( start , stop ) , ch_label );
		  
		  // update status (i.e. may still be a new interval after a gap)
		  in = in1;
		  
		  if ( gap && in1 ) 
		    {
		      start = (*tp)[i];
		      // unlikely, but could be gap and then last single sample
		      if ( end )
			{
			  a->add( inst_label , 
				  interval_t( start , last_time_point_tp + 1LLU ) ,
				  ch_label );
			  ++cnt;
			}
		    }		  
		  ++cnt;
		  //std::cout << " added " << cnt << "\n";
		}
	      else if ( in1 && ! in ) // ... or start a new interval
		{
		  start = (*tp)[i];
		  in = true;
		  if ( i == n - 1 ) // single point interval?
		    {
		      a->add( inst_label ,
			      interval_t( start , last_time_point_tp + 1LLU ) ,
			      ch_label );
		    }
		}	      
	    }
	  
	  logger << "  added " << cnt
		 << " intervals for " << class_label << "/" << inst_label ;
	  
	  if ( etop || etopp )
	    logger << " based on " 
		   << ch_label << " >= " << ex << "\n";
	  else if ( ebot || ebotp )
	    logger << " based on " 
		   << ch_label << " <= " << ex << "\n";
	  else
	    logger << " based on " << ex
		   << " <= " << ch_label << " <= " << ey << "\n";
	  
	  // next label
	  ++ee;
	}
      
      // next signal
    }
  
}


void timeline_t::signal2annot_cuts( const param_t & param )
{

  //
  // here, expecting angular values, e.g. 0 .. 360
  // --> a 'cut' of 0 means whenever we 'cross' 0 to start/stop an annotation
  //
  
  //
  // labels (always adds signal label X)
  //
  
  if ( param.empty( "waves" ) )
    Helper::halt( "no label specified waves={label}" );
  
  const std::string wave_label = param.value( "waves" ) ;
  
  const bool add_ch_inst_label = param.has( "add-channel-inst-label" ) ? param.yesno( "add-channel-inst-label" ) : false ;

  const bool add_ch_class_label = param.has( "add-channel-class-label" ) ? param.yesno( "add-channel-class-label" ) : false ;

  // pos2neg?
  const bool pos2neg = param.has( "pos2neg" ) ? param.yesno( "pos2neg" ) : false; 


    
  //
  // Selection criteria
  //

  const bool sel_tmin   = param.has( "t-min" );
  const bool sel_tmax   = param.has( "t-max" );

  const double th_tmin = sel_tmin ? param.requires_dbl( "t-min" ) : 0 ;
  const double th_tmax = sel_tmax ? param.requires_dbl( "t-max" ) : 0 ; 

  // also, allow for per phase-bin min/max outlier-detection 
  const bool sel_phbin_tmin   = param.has( "t-min-phbin" );
  const bool sel_phbin_tmax   = param.has( "t-max-phbin" );

  const double th_phbin_tmin = sel_phbin_tmin ? param.requires_dbl( "t-min-phbin" ) : 0 ;
  const double th_phbin_tmax = sel_phbin_tmax ? param.requires_dbl( "t-max-phbin" ) : 0 ;

  
  // percentile-based amg , e.g. mag=20 means in top 20% of average MAG value
  // compared to all other waves
  const bool sel_mag = param.has( "mag-percentile" );
  const double th_mag = sel_mag ? param.requires_dbl( "mag-percentile" ) : 0 ;
  if ( sel_mag && ( th_mag <= 0 || th_mag > 1 ) ) Helper::halt( "mag-percentile must be between 0 and 1, but found: " + Helper::dbl2str( th_mag ) );

  // norm values and only take is above th_magz
  const bool sel_magz = param.has( "mag-z" );
  const double th_magz = sel_magz ? param.requires_dbl( "mag-z" ) : 0 ;
  const bool use_mag = sel_mag || sel_magz ;

  // enforce monotonicity of phase bins
  const bool use_mono = param.has( "monotonic" );

  // other outputs
  const bool add_slope = param.has( "slope" ); // SLOPE
  const bool add_state = param.has( "state" ); // STATE
  const bool add_bins  = param.has( "bins" );  // BIN (x12 fixed)
  const bool add_bin_vec = param.value( "bins" ) == "class";
  
  if ( ( add_slope || add_state || add_bins ) && ! use_mono )
    Helper::halt( "requires 'monotonic' flag if using slope, state or bins" );

  if ( ( th_phbin_tmin || th_phbin_tmax ) && !  add_bins )
    Helper::halt( "cannot use t-min-phbin or t-max-phbin without bins" );

  
  //
  // signal(s) to use: assume phase-angles in main signal
  //
  
  //   X --> X_ht_ang 
  //     -->   use X for amplitude (RMS) [ optionally ]
  //     -->   ise X_ht_anh to define cycles
  
  std::string signal_label = param.requires( "sig" );
    
  signal_list_t signals = edf->header.signal_list( signal_label );
  
  if ( signals.size() == 0 )
    Helper::halt( "could not find any signals: " + signal_label );

  const int ns = signals.size();
  
  // allow alternative signal names (e.g. if not using HILBERT) 
  
  const std::string ph_ext = param.has( "phase-ext" ) ? param.value( "phase-ext" ) : "_ht_ang";

  const std::string mag_ext = param.has( "mag-sig" ) ? param.value( "mag-sig" ) : "";
  
  //
  // For each signal
  //

  for (int s=0; s<ns; s++)
    {

      int okay_cnt =0;
	  
      const std::string sig_label = signals.label(s);

      const std::string phase_label = sig_label + ph_ext; 
      
      const std::string mag_label   = sig_label + mag_ext; 
      
      const int phase_slot = edf->header.signal( phase_label );

      const int mag_slot = edf->header.signal( mag_label );

      if ( phase_slot == -1 )
	{
	  logger << "  ** could not find " << phase_label << ", skipping...\n";
	  continue;
	}
      
      if ( edf->header.is_annotation_channel( phase_slot ) )
	continue;
      
      if ( use_mag )
	{
	  if ( mag_slot == -1 ) continue;

	  if ( edf->header.is_annotation_channel( mag_slot ) )
	    continue;
	}

      //
      // Annotations
      //
      
      annot_t * a_full = add_ch_class_label ?
	edf->annotations->add( wave_label + "_FULL_" + sig_label ) :
	edf->annotations->add( wave_label + "_FULL" ) ;

      //
      // candidate waves (neg hw, then pos hw)
      //

      std::set<interval_t> fwaves;

      //
      // track QC
      //

      int mono_cnt = 0;
      int mag_cnt = 0;
      int dur_cnt = 0;
      int dur_phbin_cnt = 0;
      int all_cnt = 0;
      
      writer.level( sig_label , globals::signal_strat );

      
      //
      // get signal data: phase
      //

      slice_t slice( *edf , phase_slot , wholetrace() );  
      
      std::vector<double> ph ;
      
      if ( pos2neg )
	{
	  logger << "  shifting phase by 180-degrees to detect positive-to-negative waves\n";
	  // shift phase angles by 180 for pos2neg 
	  std::vector<double> xx = *slice.nonconst_pdata();	  
	  ph.resize( xx.size() );  
	  for (int i=0; i<xx.size(); i++)
	    {
	      if ( xx[i] >= 180 ) ph[i] = xx[i] - 180.0 ;
	      else ph[i] = xx[i] + 180.0 ;
	    }	    
	}
      else
	ph = *slice.nonconst_pdata();  

      
      const std::vector<uint64_t> * tp = slice.ptimepoints();
      
      const int sr = edf->header.sampling_freq( phase_slot );

      const uint64_t dt = globals::tp_1sec / sr ;
      
      const int n = ph.size();

      if ( n == 0 ) continue;
      

      // Build unwrapped phase per-sample (deg), resetting unwrap across discontinuities.
      
      std::vector<double> uph(ph.size());

      uph[0] = ph[0];
      
      double add_unwrap = 0.0;
      
      for (int i = 1; i < n; ++i)
	{
	  const bool gap = discontinuity(*tp, sr, i-1, i);
	  if (gap)
	    {
	      // reset unwrap across gaps; start a new local unwrap segment
	      add_unwrap = 0.0;
	      uph[i] = ph[i];
	      continue;
	    }
	  
	  const double d = ph[i] - ph[i-1];
	  if (d < -180.0) add_unwrap += 360.0;   // wrapped seam: 359 -> 1
	  
	  uph[i] = ph[i] + add_unwrap;
	}
      
     

      //
      // detect putative waves
      //
            
      // always start not in wave (i.e. have to cross the 0/180/360 points
      // first

      // int start = -1 , stop = -1;
      
      // // iterate over signal
      // // nb. starting at point i=1
      // for (int i=1; i<n; i++)
      // 	{	  
      // 	  // did we just cross a gap? if so, cancel any putative wave
      // 	  bool gap = i != 0 ? discontinuity( *tp , sr , i-1 , i ) : false ; 
	  
      // 	  if ( gap )
      // 	    {	      
      // 	      start = -1;
      // 	      stop = -1;
      // 	      continue;
      // 	    }
	  
      // 	  // did we just cross the key point: because of wrapping
      // 	  //   cross '0-deg'      -->   goes from > 180 to < 180 
	  
      // 	  const bool crosses = (ph[i] - ph[i-1]) < -180.0;
      // 	  if ( crosses ) 
      // 	    {	      
      // 	      // close an existing wave:
      // 	      if ( start != -1 )
      // 		{
      // 		  stop = i; // +1 ending
		  
      // 		  // duration criterion?
      // 		  bool okay = true;		  		  
      // 		  if ( sel_tmin || sel_tmax )
      // 		    {
      // 		      const uint64_t start_tp = (*tp)[start];
      // 		      const uint64_t stop_tp  = (*tp)[stop];		      
      // 		      const double dur = ( stop_tp - start_tp ) * globals::tp_duration;
      // 		      if ( sel_tmin && dur < th_tmin ) okay = false;
      // 		      if ( sel_tmax && dur > th_tmax ) okay = false;
      // 		    }

      // 		  if ( okay ) 
      // 		    fwaves.insert( interval_t( (uint64_t)start , (uint64_t)stop ) );
      // 		  else
      // 		    ++dur_cnt; // QC checks
		  
      // 		  ++all_cnt; // all putative waves

      // 		}
	      
      // 	      // and start a new one at same place
      // 	      start = i;
      // 	      stop = -1;
      // 	    }
	  
      // 	} // go to next sample
      

      //
      // detect putatative waves
      //

      // build cycles from unwrapped-phase 360-crossings (with interpolated seam times)
      // produces:
      //   fwaves: set<interval_t> with sample-index intervals [start_i, stop_i)
      //   wave_tp: map interval_t -> {start_tp, stop_tp} seam endpoints (timepoints)
      // ---------------------------------------------------------------------

      std::map<interval_t, std::pair<uint64_t,uint64_t>> wave_tp;

      // State for unwrapping and detecting k*360 crossings
      bool have_prev = false;
      double add = 0.0;          // +360 accumulator
      double u_prev = 0.0;       // previous unwrapped phase (deg)
      int64_t k_prev = 0;        // floor(u_prev / 360)
      
      // State for current cycle start
      int start_i = -1;          // sample index where we begin scanning this cycle (after seam)
      uint64_t start_tp = 0;     // interpolated seam timepoint for cycle start
      
      // iterate over signal (start at i=1)
      for (int i = 1; i < n; ++i)
	{
	  // gap handling: cancel any putative wave + reset unwrap state
	  bool gap = discontinuity(*tp, sr, i-1, i);
	  if (gap)
	    {
	      start_i = -1;
	      start_tp = 0;
	      have_prev = false;
	      add = 0.0;
	      continue;
	    }
	  
	  // initialize unwrap state at first non-gap step
	  if (!have_prev)
	    {
	      // set previous from i-1
	      u_prev = uph[i-1];
	      k_prev = (int64_t)floor(u_prev / 360.0);
	      have_prev = true;
	      start_i = -1;
	      start_tp = 0;
  	    }
	  
	  const double u_i = uph[i];
	  
	  const int64_t k_i = (int64_t)floor(u_i / 360.0);
	  
	  // detect crossing into the next 360-bin
	  if (k_i > k_prev)
	    {
	      // interpolate time when unwrapped phase hits (k_prev+1)*360
	      const double target = double(k_prev + 1) * 360.0;
	      const double a = u_prev;
	      const double b = u_i;
	      
	      if (b != a)
		{
		  double p = (target - a) / (b - a);
		  if (p < 0.0) p = 0.0;
		  else if (p > 1.0) p = 1.0;
		  
		  const double t0 = double((*tp)[i-1]);
		  const double t1 = double((*tp)[i]);
		  const uint64_t t_cross = (uint64_t) llround(t0 + p * (t1 - t0));
		  
		  // If we already have a previous seam, we can close a full cycle
		  if (start_i != -1)
		    {
		      const int stop_i = i;                 // keep half-open [start_i, i)
		      const uint64_t stop_tp = t_cross;
		      
		      // Duration criterion in seconds based on seam endpoints
		      bool okay = true;
		      if (sel_tmin || sel_tmax)
			{
			  const double dur = (stop_tp - start_tp) * globals::tp_duration;
			  if (sel_tmin && dur < th_tmin) okay = false;
			  if (sel_tmax && dur > th_tmax) okay = false;
			}
		      
		      if (okay)
			{
			  interval_t iv((uint64_t)start_i, (uint64_t)stop_i);
			  fwaves.insert(iv);
			  wave_tp[iv] = std::make_pair(start_tp, stop_tp);
			}
		      else
			++dur_cnt;
		      
		      ++all_cnt;
		    }
		  
		  // Start next cycle from this seam:
		  // - For sample scanning, begin at i (first sample after seam bracketing interval)
		  // - For accurate timing, use interpolated seam time
		  start_i = i;
		  start_tp = t_cross;
		  
		  // If we jumped multiple 360s in one step (rare), advance k_prev fully
		  k_prev = k_i;
		}
	    }
	  else
	    {
	      // no seam crossing
	    }
	  
	  u_prev = u_i;
	  // k_prev already updated on crossing; otherwise keep it
	}
      // ---------------------------------------------------------------------
      
      
      
      //
      // Require monotonic? Also that starts/stops in <30 and >330
      //

      if ( 0 && use_mono )
	{
	  
	  // select waves
	  std::set<interval_t> fwaves2 = fwaves;
	  fwaves.clear();
	  
	  std::set<interval_t>::const_iterator aa = fwaves2.begin();
          while ( aa != fwaves2.end() )
	    {
	      int start = aa->start;
	      int stop  = aa->stop;
	      
	      bool okay = true;

	      // for (int p=start+1;p<stop; p++)
	      //  	if ( uph[p] <= uph[p-1] )
	      //  	  okay = false;
	      
	      // also flag if not fully spanning the wave-form
	      // i.e. so we can be sure to find all 12 phase bins 
	      // if ( ph[start] >= 30 || ph[stop-1] <= 330 )
	      // 	okay = false;
	      
	      if ( okay )
		fwaves.insert( *aa );
	      else
		++mono_cnt;
	      
	      ++aa;
	    }

	}

      
      //
      // Require magnitude?
      //
      
      if ( use_mag )
	{

	  slice_t mag_slice( *edf , mag_slot , wholetrace() );
	  
	  std::vector<double> * dm = slice.nonconst_pdata();

	  if ( dm->size() != ph.size() )
	    Helper::halt( "phase and magnitude signals must have the same sample rates" );
	  
	  std::vector<double> v;
	  v.reserve(fwaves.size());
	  
	  // get average
	  std::set<interval_t>::const_iterator aa = fwaves.begin();
	  while ( aa != fwaves.end() )
	    {
	      int start = aa->start;
	      int stop  = aa->stop;

	      if (stop <= start) { v.push_back(0.0); ++aa; continue; }

	      double ss = 0.0;
	      for (int p = start; p < stop; ++p)
		{
		  const double xp = (*dm)[p];
		  ss += xp * xp;
		}
	      
	      const double mean_sq = ss / double(stop - start);
	      const double rms = sqrt(mean_sq);	      
	      v.push_back(rms);
	      ++aa;
	    }
	  
	  // normalize, if needed
	  if ( sel_magz )
	    v = MiscMath::Z( v );
	  
	  // get percentile threshold, if needed
	  double percentile = sel_mag && v.size() > 1 ? MiscMath::percentile( v , th_mag ) : 0 ;
	  
	  // select waves
	  std::set<interval_t> fwaves2 = fwaves;
	  fwaves.clear();
	  
	  int i = 0;
	  aa = fwaves2.begin();
          while ( aa != fwaves2.end() )
	    {
	      bool okay = true;
	      
	      if ( sel_mag && v[i] < percentile ) okay = false;
	      if ( sel_magz && v[i] < th_magz ) okay = false;
	      
	      if ( okay )
		fwaves.insert( *aa );
	      
	      ++i;
	      ++aa;
	    }

	  mag_cnt = fwaves2.size() - fwaves.size();
	  
	}
      
            
      //
      // break down completed cycles into BIN, STATE and SLOPE sub-variables?
      //
      
      
      // between start and stop(-1) we should have a smoothish increasing line of
      // 0 to 360 (assuming reasonable # of samples etc given SR)
      
      // STATE : start .. first past 180
      //         first past 180 .. stop
      
      // SLOPE : 0 to 90 (FALL)
      //         90 to 270 (RISE)
      //         270 to 360 (FALL)

      // track potential exclusions of full waveas based on phbin dur criteria
      std::set<interval_t> fwaves_exclusions;

      annot_t * a_pos = NULL;
      annot_t * a_neg = NULL;
      annot_t * a_rise = NULL;
      annot_t * a_fall = NULL;
      annot_t * a_bins = NULL;

      std::vector<annot_t*> avec_bins( 12 , NULL );
      
      if ( add_state )
	{	      
	  a_pos = add_ch_class_label ?
	    edf->annotations->add( wave_label + ( pos2neg ? "_NEG_" : "_POS_" ) + sig_label ) :
	    edf->annotations->add( wave_label + ( pos2neg ? "_NEG" : "_POS" ) ) ;
	  
	  a_neg = add_ch_class_label ?
	    edf->annotations->add( wave_label + ( pos2neg ? "_POS_" : "_NEG_" ) + sig_label ) :
	    edf->annotations->add( wave_label + ( pos2neg ? "_POS" : "_NEG" ) ) ;
	}
      
      if ( add_slope )
	{	      
	  a_rise = add_ch_class_label ?
	    edf->annotations->add( wave_label + ( pos2neg ? "_FALL_" : "_RISE_" ) + sig_label ) :
	    edf->annotations->add( wave_label + ( pos2neg ? "_FALL" : "_RISE" ) ) ;
	  
	  a_fall = add_ch_class_label ?
	    edf->annotations->add( wave_label + ( pos2neg ? "_RISE_" : "_FALL_" ) + sig_label ) :
	    edf->annotations->add( wave_label + ( pos2neg ? "_RISE" : "_FALL" ) ) ;
	}
      
      if ( add_bins )
	{	      
	  if ( add_bin_vec )
	    {
	      for (int b=0; b<12; b++)
		{
		  const std::string b_label = ( b+1>9 ? "B" : "B0" ) + Helper::int2str( b+1 );
		  avec_bins[b] = add_ch_class_label ?
		    edf->annotations->add( wave_label + "_BIN_" + b_label + "_" + sig_label ) :
		    edf->annotations->add( wave_label + "_BIN_" + b_label ) ;
		}	      
	    }
	  else
	    a_bins = add_ch_class_label ?
	      edf->annotations->add( wave_label + "_BIN_" + sig_label ) :
	      edf->annotations->add( wave_label + "_BIN" ) ;
	}
      

       //
      // iterate over events, adding if meets criteria
      //
      
      std::set<interval_t>::const_iterator aa = fwaves.begin();

      int final_cnt = 0;
      
      while ( aa != fwaves.end() )
	{
	  
	  int start = aa->start;
	  int stop  = aa->stop;

	  const int wstart = start;
	  const int wstop = stop;

	  // Unwrapped base for this cycle: the 0° seam at the start of the wave in unwrapped coordinates
	  const double base = 360.0 * floor(uph[wstart] / 360.0);

	  // get adjusted points (interpolate between samples for more
	  // accurate annotation durations)
	  // const uint64_t start_tp = s2a_interp( &ph, tp, start, 0 ); 
	  // const uint64_t stop_tp  = s2a_interp( &ph, tp, stop, 0 ); 
	  // --> now previously computed (above)
	  interval_t key((uint64_t)start, (uint64_t)stop);
	  auto it = wave_tp.find(key);
	  if (it == wave_tp.end()) Helper::halt("missing wave_tp seam endpoints");
	  const uint64_t start_tp = it->second.first;
	  const uint64_t stop_tp  = it->second.second;
	  
	  interval_t tinterval = interval_t( start_tp , stop_tp );
	  
	  // find all phase landmarks (30-deg bins)
	  
	  std::vector<uint64_t> bs( 13 , 0LLU );
	  bs[0] = tinterval.start;
	  bs[12] = tinterval.stop;
	  
	  // *because we enfore monotonic* we know that the
	  // wave at least starts/end below 30-deg / after 330-deg,
	  // so we are guaranteed to see all 12 phase bins; but check anyway
	  
	  int bcnt = 0; // should be populating 

	  // std::cout << " new wave = " << tinterval.start << " ... " << tinterval.stop << "\n";
	  // std::cout << "  --> start/stop = " << start << " " << stop << "\n";
	  // std::cout << "  --> start_tp / stop_tp = " << start_tp << " " << stop_tp << "\n";

	  for (int b=1; b<12; b++)
	    {
	      
	      const double phase_angle = base + b * 30.0;

	      //std::cout << " finding phase bin " << b << " " << phase_angle << "\n";

	      for (int p=start;p<stop; p++)
		{
		  
		  if ( uph[p] >= phase_angle )
		    {
		      
		      // get closest to 'phage_angle' (between p and p-1)		      
		      bs[ b ] = s2a_interp(&uph, tp, p, phase_angle);
			
		      // std::cout << " got bs[ b ] = " << bs[ b ] << "\n";
		      
		      // update start to avoid minor retracing of steps
		      // but allow for case where we have a zero-gap (i.e.
		      // make sure each element of bs is filled
		      
		      start = p == start ? start : p - 1;
		      
		      // track that we found this point
		      
		      ++bcnt;
		      
		      // and skip to the next 
		      
		      break;
		    }
		}
	      
	      // next bin
	    }
	  
	  
	  //
	  // is this waveform okay?
	  //
	  
	  bool okay = bcnt == 11 ;
	
	  // additional phase-bin duration criteria?
	  if ( okay && ( sel_phbin_tmin || sel_phbin_tmax ) )
	    {
	      
	      for (int b=1; b<13; b++)
		{
		  const uint64_t tp1 = bs[ b-1 ] ;
		  const uint64_t tp2 = bs[ b ] ;

		  //		  std::cout << " wd " << final_cnt << " " << b << " " << tp1 << " " << tp2 << " " << ( tp2 - tp1 ) * globals::tp_duration << "\n";
		  
		  const uint64_t tp = tp2 > tp1 ? tp2 - tp1 : 0LLU ; 
		  const double t = tp * globals::tp_duration ;
		  
		  if ( sel_phbin_tmin && t < th_phbin_tmin ) okay = false;
		  if ( sel_phbin_tmax && t > th_phbin_tmax ) okay = false;
		}
	    }
	  
	  
	  //
	  // skip this interval due to phbin criteria
	  //
	  
	  if ( ! okay )
	    {
	      ++dur_phbin_cnt;
	      ++aa;
	      continue;
	    }
	  
	  
	  // tmp
	  //accumulate_bins_over_wave(ph, *tp, wstart, wstop-1, globals::tp_duration, &alt_acc);
	  
	  //
	  // add annotations 
	  //

	  ++final_cnt;
	  
	  a_full->add( add_ch_inst_label ? sig_label : "FULL" , 
		       tinterval , 
		       sig_label );
	  
	      
	  //
	  // add in intervals
	  //
	  
	  if ( add_bins )
	    {
	      
	      for (int b=1; b<13; b++)
		{
		  uint64_t tp1 = bs[ b-1 ] ;
		  uint64_t tp2 = bs[ b ] ;
		  
		  if ( tp2 > tp1 )
		    {
		      if ( add_bin_vec )
			{
			  avec_bins[b-1]->add( "." , interval_t( tp1 , tp2 ) , sig_label );
			}
		      else
			{
			  const std::string ph_label = ( b>9 ? "B" : "B0" ) + Helper::int2str( b );
			  a_bins->add( ph_label , interval_t( tp1 , tp2 ) , sig_label );
			}
		      
		    }
		}
	    }
	  
	      
	  if ( add_state )
	    {
	      const uint64_t tp180 = bs[ 6 ];
	      
	      // add
	      a_neg->add( add_ch_inst_label ? sig_label : ( pos2neg ? "POS" : "NEG" ) ,
			  interval_t( tinterval.start , tp180 ) , 
			  sig_label );
	      
	      a_pos->add( add_ch_inst_label ? sig_label : ( pos2neg ? "NEG" : "POS" ) ,
			  interval_t( tp180 , tinterval.stop ) , 
			  sig_label );
	      
	    }
	  
	  
	  if ( add_slope )
	    {
	      const uint64_t tp90  = bs[ 3 ];
	      const uint64_t tp270 = bs[ 9 ];
	      
	      // add
	      a_rise->add( add_ch_inst_label ? sig_label : ( pos2neg ? "FALL" : "RISE" ),
			   interval_t( tp90  , tp270 ) , 
			   sig_label );
	      
	      a_fall->add( add_ch_inst_label ? sig_label : ( pos2neg ? "RISE" : "FALL" ),
			   interval_t( tinterval.start , tp90 ) , 
			   sig_label );
	      
	      a_fall->add( add_ch_inst_label ? sig_label : ( pos2neg ? "RISE" : "FALL" ),
			   interval_t( tp270  , tinterval.stop ) , 
			   sig_label );
	      
	    }
	  
	      	     
	  
	  //
	  // next wave
	  //
	  
	  ++aa;
	}
            
      
      logger << "  added " << final_cnt
	     << " waves for " << sig_label << "\n";
      
      //
      // QC outputs
      //
      
      writer.value( "EXC1_DUR"  , dur_cnt );
      writer.value( "EXC2_MONO" , mono_cnt );
      writer.value( "EXC3_MAG"  , mag_cnt );
      writer.value( "EXC4_PDUR"  , dur_phbin_cnt );
      writer.value( "N" , final_cnt );
      writer.value( "N0" , all_cnt );
      

      // writer.value("ALT_WAVES", (int)alt_acc.waves);
      // for (int b=0; b<12; ++b) {
      // 	double mean = alt_acc.waves > 0 ? alt_acc.tot[b] / double(alt_acc.waves) : 0.0;
      // 	const std::string lab = std::string("ALT_B") + (b+1 < 10 ? "0" : "") + Helper::int2str(b+1);
      // 	writer.value(lab, mean);
      // }
      
      
      // next signal
    }
  
  writer.unlevel( globals::signal_strat );
  
}



void timeline_t::list_spanning_annotations( const param_t & param )
{
    
  if ( mask_set ) 
    Helper::halt( "cannot run SPANNING with a MASK set... use RE" );

  
  // currently, SPANNING only for continuous EDFs
  // if ( ! edf->header.continuous )
  //   Helper::halt( "currently, can only run SPANNING on continuous EDF" );
  
  // given a /set/ of annotations, determine 
  //   - seconds outside of EDF
  //   - total duration of signal covered by these (seconds)
  //   - coverage as a proportion of EDF file
  //   - coverage as a proportion of in-memory representation
  //   - number of contiguous blocks of the requested annotations
  // etc
  

  //
  // which signals: either look at all, or the requested set
  //
  
  std::vector<std::string> requested = param.has( "annot" ) && param.value( "annot" ) != "." 
    ? param.strvector_xsigs( "annot" ) 
    : annotations->names() ;
  

  //
  // Get all annotations (i.e. not stratified by epoch), sort by time and collapse
  //
  

  std::set<instance_idx_t> events;


  //
  // iterate over each annotation
  //

  for (int a = 0 ; a < requested.size() ; a++ ) 
    {
      
      annot_t * annot = annotations->find( requested[a] );
      
      if ( annot == NULL ) continue;
      
      const int num_events = annot->num_interval_events();
      
      //
      // iterator over interval/event map
      //
      
      annot_map_t::const_iterator ii = annot->interval_events.begin();
      while ( ii != annot->interval_events.end() )
	{	  
	  const instance_idx_t & instance_idx = ii->first;	  
	  events.insert( instance_idx );	  
	  ++ii;
	}
      
      
    }


  //
  // track total coverage, etc
  //

  uint64_t total = 0;
  
  uint64_t total_all = 0;

  uint64_t total_collapsed = 0;
  
  uint64_t invalid_tps = 0;

  int over_extended = 0;

  int annot_blocks = 0;

  // keep track of where longest spanning annot reaches to 
  // or 0 if past the previous spanning annot
  
  uint64_t earliest = 0;

  uint64_t furthest = 0;
  
  // TODO: track parts of recording that are not spanned
  //std::set<interval_t> unspanned;

  std::set<instance_idx_t>::const_iterator aa = events.begin();
  while ( aa != events.end() )
    {
      
      const interval_t & interval = aa->interval;
      
      //
      // track total (uncollapsed) duration across all ANNOTs
      // i.e. whether valid or not
      //

      total_all += interval.duration();
      
      // 
      // what overlap, if any?
      //
      
      uint64_t vtp = valid_tps( interval );
      
      bool is_valid = interval.duration() == vtp;

      if ( ! is_valid ) 
	{

	  // duration of annots that do not map to a EDF region
	  invalid_tps +=  interval.duration() - vtp; 
	  
	  // count of intervals that do not perfectly match valid regions
	  ++over_extended;
	  
	  // report
	  writer.level( over_extended , globals::count_strat );
	  
	  writer.value( "ANNOT" , aa->parent->name );
	  writer.value( "INST" , aa->id );
	  writer.value( "START" , interval.start_sec() );
	  writer.value( "STOP" , interval.stop_sec() );
	  writer.value( "DUR" , interval.stop_sec() - interval.start_sec() );
	  writer.unlevel( globals::count_strat );
	}
      
          
      //
      // track collapsed duration, but here only consider completely 'valid' intervals
      //

      if ( is_valid ) 
	{
	  
	  // only count whole annotations for this total 
	  // (i.e. entire annot must be contained in a contiguous segment
	  //   of the record )

	  total += interval.duration();

	  // start of a 'new' region?
	  
	  if ( furthest == 0 ) 
	    {
	      earliest = interval.start;
	      furthest = interval.stop;
	      ++annot_blocks;
	    }
	  else // we already have at least one region counted
	    {
	      
	      // is the old region finished?  if so, add
	      if ( interval.start > furthest ) 
		{
		  total_collapsed += furthest - earliest ;
		  earliest = interval.start;
		  furthest = interval.stop;
		  ++annot_blocks; // track that this starts a new block
		}
	      else // add to current region 
		{
		  if ( interval.stop > furthest )
		    furthest = interval.stop;
		}
	      
	    }
	 	  
	}
	  
      // next segment
      ++aa;
      
    }
  
  // add final interval(s)
  
  total_collapsed +=  furthest - earliest ;
  

  //
  // Report
  //
  

  writer.value( "REC_SEC" , Helper::tp2sec( total_duration_tp )  );
  writer.value( "REC_HMS" , Helper::timestring( total_duration_tp , ':' )  );

  writer.value( "ANNOT_N" , (int)events.size() );
  writer.value( "ANNOT_SEC" , Helper::tp2sec( total )  );
  writer.value( "ANNOT_HMS" , Helper::timestring( total , ':' )  );

  
  // do any (valid) annots overlap each other?
  writer.value( "ANNOT_OVERLAP" , (int)( total_collapsed < total ) );

  // how many annots over-extended beyond range of EDF?
  writer.value( "INVALID_N" , over_extended );
  writer.value( "VALID_N" , (int)events.size() - over_extended );
  
  // number of annotation segments, i.e. annotation-based analog of 
  // the SEGMENTS command  
  writer.value( "NSEGS" , annot_blocks );

  // // total annotation duration, whether overlaping or not
  // writer.value( "ALL_ANNOT_SEC" , Helper::tp2sec( total_all )  );
  
  // extent of this over-extension
  writer.value( "INVALID_SEC" , Helper::tp2sec( invalid_tps ) );
  
  writer.value( "SPANNED_PCT" , 100 * ( Helper::tp2sec( total_collapsed ) / Helper::tp2sec( total_duration_tp ) )  );
  writer.value( "SPANNED_SEC" , Helper::tp2sec( total_collapsed )  );
  writer.value( "SPANNED_HMS" , Helper::timestring( total_collapsed , ':' ) );

  writer.value( "UNSPANNED_SEC" , Helper::tp2sec( total_duration_tp - total_collapsed ) );
  writer.value( "UNSPANNED_PCT" , 100 * ( 1 - Helper::tp2sec( total_collapsed ) / Helper::tp2sec( total_duration_tp ) )  );
  writer.value( "UNSPANNED_HMS" , Helper::timestring( total_duration_tp - total_collapsed , ':' ) ); 
    
}


void timeline_t::list_all_annotations( const param_t & param )
{

  //
  // Options
  //

  // count annotations per epoch
  bool per_epoch = param.has( "epoch" );

  // do this either way, as EDF+ mode requires epochs to locate annots
  if ( ! epoched() ) 
    {
      int ne = set_epoch( globals::default_epoch_len , globals::default_epoch_len );
      logger << "  set epochs to default " << globals::default_epoch_len << " seconds, " << ne << " epochs\n";
    }

  // how to decide whether an interval overlaps a mask or not?
  //  start  -- keep annotations that start in an unmasked region
  //  any    -- keep annotations that have any overlap in an unmasked region
  //  all    -- only keep annotations that are completely within unmasked regions
  
  int keep_mode = 0; 
  if ( param.has( "any" ) ) keep_mode = 0;
  if ( param.has( "all" ) ) keep_mode = 1;
  if ( param.has( "start" ) ) keep_mode = 2;  
  
  logger << "  keeping annotations based on ";
  if ( keep_mode == 0 )      logger << "any overlap with";
  else if ( keep_mode == 1 ) logger << "complete (all) overlap with";
  else if ( keep_mode == 2 ) logger << "starting in";
  logger << " an unmasked region\n";
  
  bool show_masked = param.has("show-masked");
  if ( show_masked )
    logger << "  and also showing masked annotations\n";
  
  // annotation names

  std::vector<std::string> names = annotations->names();

  // restrict to a subset? (allow wildcards here as well as xsigs )
  std::set<std::string> req_annots;

  if ( param.has( "annot" ) )
    req_annots = annotate_t::root_match( param.strset_xsigs( "annot" ) , names );

  const bool restricted = req_annots.size();
  
  //
  // Per epoch summary of all annotations
  //

  if ( per_epoch ) 
    {
      
      first_epoch();
      
      while ( 1 ) 
	{
	  
	  int e = show_masked ? next_epoch_ignoring_mask() : next_epoch();
	  
	  if ( e == -1 ) break;
	  
	  writer.epoch( display_epoch( e ) );

	  interval_t interval = epoch( e );

	  // get each annotations
	  for (int a=0;a<names.size();a++)
	    {
	      
	      // ignore this annot?
	      if ( restricted && req_annots.find( names[a] ) == req_annots.end() )
		continue;
	      
	      annot_t * annot = annotations->find( names[a] );

	      // get overlapping annotations for this epoch
	      annot_map_t events = annot->extract( interval );

	      // list
	      annot_map_t::const_iterator ii = events.begin();
	      while ( ii != events.end() )
		{	  
		  const instance_idx_t & instance_idx = ii->first;

		  const instance_t * instance = ii->second;

		  const interval_t & interval = instance_idx.interval;
		  
		  bool is_masked = false;
		  
		  // keep if any part of A overlaps any unmasked region
		  if      ( keep_mode == 0 ) is_masked = ! interval_overlaps_unmasked_region( interval );
		  
		  // ...or, only if entire A is in unmasked region
		  else if ( keep_mode == 1 ) is_masked = ! interval_is_completely_unmasked( interval );
		  
		  // ...or, if start of A is in an unmasked region
		  else if ( keep_mode == 2 ) is_masked = interval_start_is_masked( interval ) ;

		  // skip?
		  if ( is_masked && ! show_masked ) { ++ii; continue; } 
		  
		  // else display
		  writer.level( instance_idx.id , "INST" );
		  writer.level( interval.as_string() , "INTERVAL" );
		  writer.level( instance_idx.ch_str , globals::signal_strat );

		  writer.value( "EMASK" , masked( e ) );
		  writer.value( "AMASK" , is_masked );
		  
		  
		  ++ii;
		}      

	      writer.unlevel( "INTERVAL" );
	      writer.unlevel( "INST" );
	      writer.unlevel( globals::signal_strat );

	    }
	}
      
      writer.unepoch();

      // all done now for epoch-stratified listing
      return;
    }
  


  //
  // Get all annotations (i.e. not stratified by epoch)
  //

  
  // sort by time, collapse across events
  std::map<instance_idx_t,const instance_t*> events;
  
  // class
  std::map<std::string,int> counts;
  std::map<std::string,double> dur;
  
  // class x inst
  std::map<std::string,std::map<std::string,int> > counts2;
  std::map<std::string,std::map<std::string,double> > dur2;
  
  
  // iterate over each annotation
  for (int a = 0 ; a < names.size() ; a++ ) 
    {
      
      // ignore this annot?                                                                                                                           
      if ( restricted && req_annots.find( names[a] ) == req_annots.end() )
	continue;

      annot_t * annot = annotations->find( names[a] );
      
      if ( annot == NULL ) Helper::halt( "internal problem in list_all_annotations()" );

      const int num_events = annot->num_interval_events();
      
      if ( 0 ) 
	{
	  std::cout << names[a] << "\n";
	  std::cout << " ne = " << num_events << "\n";
	  std::cout << " file = " << annot->file << "\n";
	  
	  const int nf = annot->types.size();
	  std::cout << " fields = " << nf << "\n";

	  std::map<std::string, globals::atype_t>::const_iterator tt = annot->types.begin();
	  while ( tt != annot->types.end() )
	    {
	      std::cout << "  " << tt->first << ", is " << globals::type_name[ tt->second ] << "\n";
	      ++tt;
	    }
	  std::cout << "\n";	  

	}

      
      //
      // iterator over interval/event map
      //

      annot_map_t::const_iterator ii = annot->interval_events.begin();
      while ( ii != annot->interval_events.end() )
	{	  

	  const instance_idx_t & instance_idx = ii->first;
	  const instance_t * instance = ii->second;

	  bool keep_this = false;

	  // allow for 0-duration annots: in EDF+D mode, these
	  // functions (interval_overlaps_unmasked_region() etc) will
	  // not return anything, as they end up calling a function to determine
	  // directly the record count spanned.   As we don't want to mess w/ those
	  // deep functions for now, just make a fix here
	  // all other uses of masked_interval() etc are based on epochs, which
	  // will never have zero-duration
	  
	  // 0-duration time-stamps changed to have an arbitrary 1LLU duration:
	  interval_t search = instance_idx.interval;
	  if ( search.duration() == 0LLU ) search.stop += 1LLU;

	  if ( show_masked )
	    keep_this = true;
	  else
	    {
	      if      ( keep_mode == 0 ) keep_this = interval_overlaps_unmasked_region( search );
	      else if ( keep_mode == 1 ) keep_this = interval_is_completely_unmasked( search );
	      else if ( keep_mode == 2 ) keep_this = ! interval_start_is_masked( search );
	    }

	  if ( keep_this )
	    {      	      
	      events[ instance_idx ] = instance ; 
	      
	      counts[ annot->name ]++;
	      counts2[ annot->name ][ instance_idx.id ] ++;
	      
	      dur[ annot->name ] += instance_idx.interval.duration_sec(); 	      
	      dur2[ annot->name ][ instance_idx.id ] += instance_idx.interval.duration_sec(); 	      
	    }
	      
	  
	  ++ii;
	}
    }

  //
  // report HMS?
  //
  
  clocktime_t starttime( edf->header.starttime );
  bool hms = true;  
  if ( ! starttime.valid )
    {
      logger << "  *** could not find valid start-time in EDF header ***\n";
      hms = false;
    }


  // now print all by time point
  std::map<instance_idx_t,const instance_t*>::const_iterator aa = events.begin();
  while ( aa != events.end() )
    {
      
      const instance_idx_t & instance_idx = aa->first;
      
      const interval_t & interval = instance_idx.interval;
      
      const instance_t * instance = aa->second;

      // stratify output by interval
    
      writer.interval( interval );
      
      writer.level( instance_idx.parent->name , globals::annot_strat );
      
      writer.level( instance_idx.id , globals::annot_instance_strat );	  

      writer.value( "START" , interval.start_sec() );

      // NOTE: not sure why we previously did this... for output only, keep consistent form
      // do not +1 time-unit
      //writer.value( "STOP" , interval.stop_sec_exact() );

      writer.value( "STOP" , interval.stop_sec() );
      
      writer.value( "DUR" , interval.stop_sec() - interval.start_sec() );

      // channel label
      writer.value( "CH" , instance_idx.ch_str );

      // HMS : elapsed
      // HMS : clock

      if ( hms )
	{
	  
	  double tp1_sec = interval.start_sec();
	  clocktime_t present1 = starttime;
	  //present1.advance( tp1_sec / 3600.0 );
	  present1.advance_seconds( tp1_sec );
	  
	  // add down to 1/100th of a second
	  double tp1_extra = tp1_sec - (long)tp1_sec;

	  // Not sure why we used this form previously... to be consistent, stick with STOP being +1 end
	  
	  // stop_sec_exact() return last time point (rather than usual 1-past-the-end)
	  //double tp2_sec = interval.stop_sec_exact();

	  double tp2_sec = interval.stop_sec();

	  clocktime_t present2 = starttime;
	  //present2.advance( tp2_sec / 3600.0 );
	  present2.advance_seconds( tp2_sec );
	  
	  double tp2_extra = tp2_sec - (long)tp2_sec;
	   
	  writer.value( "START_HMS"  , present1.as_string(':') +  Helper::dbl2str_fixed( tp1_extra , globals::time_format_dp  ).substr(1) );
	  writer.value( "STOP_HMS"   , present2.as_string(':') +  Helper::dbl2str_fixed( tp2_extra , globals::time_format_dp  ).substr(1) );

	  // elapsed time (00:00:00 is start of EDF)
	  clocktime_t present3;
	  present3.advance_seconds( tp1_sec );	  	  
	  // add down to 1/100th of a second
	  tp1_extra = tp1_sec - (long)tp1_sec;

	  clocktime_t present4;	  
	  present4.advance_seconds( tp2_sec );	  
	  tp2_extra = tp2_sec - (long)tp2_sec;
	   	  
	  // std::cout << "xx\t" << present3.as_string(':') 
	  // 	    << "\t" 
	  // 	    << tp1_sec << "\t" 
	  // 	    << (long)tp1_sec << "\t"
	  // 	    << tp1_extra << "\t" 
	  // 	    << Helper::dbl2str_fixed( tp1_extra , globals::time_format_dp ) << "\n";

	  writer.value( "START_ELAPSED_HMS"  , present3.as_string(':') +  Helper::dbl2str_fixed( tp1_extra , globals::time_format_dp ).substr(1) );
	  writer.value( "STOP_ELAPSED_HMS"   , present4.as_string(':') +  Helper::dbl2str_fixed( tp2_extra , globals::time_format_dp ).substr(1) );


	}
	

      if ( ! instance->empty() ) 
	{
	  writer.value(  "VAL" , instance->print() );
	}

      if ( show_masked ) 
	{
	  
	  bool start_masked = interval_start_is_masked( interval ) ; 
	  bool some_masked = interval_overlaps_masked_region( interval );
	  bool all_masked = interval_is_completely_masked( interval );
	  bool some_unmasked = interval_overlaps_unmasked_region( interval );
	  bool all_unmasked = interval_is_completely_unmasked( interval );
	  
	  writer.value( "START_MASKED"  , start_masked );
	  writer.value( "SOME_MASKED"   , some_masked );
	  writer.value( "ALL_MASKED"    , all_masked );
	  writer.value( "SOME_UNMASKED" , some_unmasked );
	  writer.value( "ALL_UNMASKED"  , all_unmasked );
	}
      
      writer.unlevel( globals::annot_instance_strat );

      writer.unlevel( globals::annot_strat );
      
      ++aa;
      
    }
  writer.uninterval();


  //
  // final counts, durations by class
  //
  
  std::map<std::string,int>::const_iterator cc = counts.begin();
  while ( cc != counts.end() ) 
    {

      writer.level( cc->first , globals::annot_strat );
      writer.value( "COUNT" , cc->second );      
      writer.value( "DUR" , dur[ cc->first ] );

      if ( counts2[ cc->first ].size() > 0 )
	{
	  std::map<std::string,int>::const_iterator dd = counts2[ cc->first ].begin();
	  while ( dd != counts2[ cc->first ].end() )
	    {	      
	      writer.level( dd->first , globals::annot_instance_strat );	  
	      writer.value( "COUNT" , dd->second );      
	      writer.value( "DUR" , dur2[ cc->first ][ dd->first ] );
	      ++dd;
	    }
	  writer.unlevel( globals::annot_instance_strat );
	}

      ++cc;
    }
  writer.unlevel( globals::annot_strat );
}


int timeline_t::annot2sp( edf_t & edf , const std::string & astr ,
			  bool only_this_channel ,
			  std::vector<interval_t> * sample_points , 
			  std::vector<interval_t> * time_points , 
			  int * orig_n , 
			  std::string ch , int sr )
{
  
  sample_points->clear();
  time_points->clear();
  
  // use "CH" to get SR (unless it is otherwise specified)
  //  but read all annots (irrespective of channel) unless only_this_channel == 1
  //  (in which case, we require a specified CH ratehr than a SR (where we simply
  //   find the first match) 

  if ( only_this_channel && ( ch == "" || ch == "." ) )
    Helper::halt( "require a specified channel for annot2sp() " );
  
  // either, find the SR of the given channel:
  if ( sr == 0 )
    {
      signal_list_t signals = edf.header.signal_list( ch );
      if ( signals.size() == 0 ) return 0;
      if ( signals.size() != 1 ) Helper::halt( "problem matching a single channel" );
      std::vector<double> Fs = edf.header.sampling_freq( signals );      
      sr = Fs[0];
    }
  else
    {      
      signal_list_t signals = edf.header.signal_list( "*" );
      std::vector<double> Fs = edf.header.sampling_freq( signals );
      for (int s=0; s<Fs.size(); s++)
	{
	  if ( (int)(Fs[s]) == sr )
	    {
	      ch = signals.label( s );
	      break;
	    }
	}
    }

  
  if ( sr == 0 || ch == "" || ch == "." )
    Helper::halt( "problem finding a channel w/ SR matching" );


  signal_list_t signals = edf.header.signal_list( ch );
  if ( signals.size() != 1 ) Helper::halt( "problem matching a single channel" );
    
  logger << "  using " << ch << " (SR = " << sr << ") to align annotations to sample-points\n";

  
  // must map to within 1 sample (n.b. if at edge, ignored)
  const double max_diff = 1/(double)sr;
  logger << "  mapping to closest sample-point within " << max_diff << " seconds\n";
  
  
  //
  // get the annotation
  //
  
  annot_t * annot = annotations->find( astr );
  
  if ( annot == NULL )
    Helper::halt( "could not find annotation class " + astr );

  
  
  //
  // get time-points for this SR (via pull of a dummy channel) 
  //

  slice_t slice( edf , signals(0) , edf.timeline.wholetrace() );
  
  const std::vector<uint64_t> * tp = slice.ptimepoints();

  const int np = tp->size();
  
  //
  // Iterate over elements, and build a single ordered table of all times
  //
  
  std::map<uint64_t,int> times;

  *orig_n = 0;
  
  const annot_map_t & events = annot->interval_events;  
  annot_map_t::const_iterator aa = events.begin();
  while ( aa != events.end() )
    {
      // get this annot interval
      const instance_idx_t instance = aa->first;
      
      bool add = ( ! only_this_channel ) || instance.ch_str == ch ; 
      if ( add )
	{
	  // track count
	  (*orig_n)++;

	  times[ instance.interval.start ] = -1;
	  times[ instance.interval.stop ] = -1;
	}
      ++aa;      
    }
  
  //
  // now map all *unique & sorted* times 
  //
  
  // index of tp-map (starts at 1)
  int idx = 1;

  std::map<uint64_t,int>::iterator tt = times.begin();
  while ( tt != times.end() )
    {
      
      const uint64_t & curr = tt->first;
      const uint64_t & prior = (*tp)[idx-1];
      const uint64_t & next = (*tp)[idx];
      
      // shift sample-point window up
      if ( next < curr )
	{	  
	  ++idx;
	  if ( idx == np ) break;
	  continue; // i.e. bounce back but do not update ++tt
	}

      //      std::cout << "\n considering = " << curr << "\n";      
      //std::cout << " idx now = " << idx << " ; curr , prior next = " << curr << " " << prior << " " << next << "\n";
      
      // is in-between these two points?
      if ( curr >= prior && curr <= next )
	{
	  const uint64_t d1 = curr - prior;
	  const uint64_t d2 = next - curr ;
	  
	  const bool first = d1 < d2 ; 
	  
	  //	  std::cout << " closest first = " << first  << "\n";
	  
	  double df = ( first ? d1 : d2 ) * globals::tp_duration ; 
	  
	  //std::cout << "  in nbetween = " << df << "\n";
	  
	  // close enough?
	  if ( df <= max_diff )
	    {
	      int sp = first ? idx-1 : idx ;

	      //std::cout << " storing " << sp << "\n";

	      // store
	      tt->second = sp ;	      
	    }

	}
	  

      // advance to next point 
      
      ++tt;
    }
  
  
  //
  // map back to starts and stops
  //
      
  aa = events.begin();
  while ( aa != events.end() )
    {
      
      int start = -1 , stop = -1;

      const instance_idx_t & instance = aa->first;
      
      bool add = ( ! only_this_channel ) || instance.ch_str == ch ; 
      
      if ( add )
	{
	  if ( times.find( instance.interval.start ) != times.end() )
	    start = times[ instance.interval.start ];
	  
	  if ( times.find( instance.interval.stop ) != times.end() )
	    stop = times[ instance.interval.stop ];
	  
	  // std::cout << " start , stop = " << start << "\t" << stop << " <---- "
	  // 	    << instance.interval.start << "  " << instance.interval.stop << "\n";
	  
	  // add this event (both SP and TP to ensure these are aligned
	  // in the returned value (i.e. to go to makeing a spindle_t ) 
	  if ( start != -1 && stop != -1 )
	    {
	      sample_points->push_back( interval_t( (uint64_t)start , (uint64_t)stop ) );
	      time_points->push_back( instance.interval );
	    }
	}
      
      ++aa;

    }

  
  return sample_points->size();
  
}


void timeline_t::signal_means_by_annot( const param_t & param )
{

  
  //
  // annots
  //

  // for root-match
  std::vector<std::string> names = annotations->names();
  
  if ( ! param.has( "annot" ) ) Helper::halt( "no annotations specified: e.g. annot=A1,A2" );

  std::vector<std::string> anames = Helper::set2vec( annotate_t::root_match( param.strset_xsigs( "annot" ) , names ) );

  
  //
  // ignore annotation instannce IDs?
  //

  const bool ignore_instance_ids = ! param.has( "by-instance" );


  //
  // min-max normalized means 
  //

  const bool norms = param.has( "norm" );

  //
  // flanking windows
  //

  const bool flanking = param.has( "w" );

  const double flanking_tp = flanking ? param.requires_dbl( "w" ) * globals::tp_1sec : 0 ;
  
  //
  // signals
  //
  
  std::string signal_label = param.requires( "sig" );
  const bool no_annotations = true;
  signal_list_t signals = edf->header.signal_list( signal_label , no_annotations );  
  const int ns = signals.size();

  if ( ns == 0 ) return;
  
  const double Fs = edf->header.sampling_freq( signals(0) );
  for (int s=1; s<ns; s++)
    if ( edf->header.sampling_freq( signals(s) ) != Fs )
      Helper::halt( "signals must have similar sampling rates" );
  
    
  //
  // stores
  //

  // class -> [instance] -> N   [ assumes same SR across channel ]
  // class -> [instance] -> channel -> sum 
  
  std::map<std::string,std::map<std::string,int> > an;
  std::map<std::string,std::map<std::string,std::map<int,double> > > ax;

  // flanking : prior
  std::map<std::string,std::map<std::string,int> > left_an;
  std::map<std::string,std::map<std::string,int> > right_an;

  std::map<std::string,std::map<std::string,std::map<int,double> > > left_ax;
  std::map<std::string,std::map<std::string,std::map<int,double> > > right_ax;

  //
  // iterate over annots
  //


  for (int a=0; a<anames.size(); a++)
    {
      
      // does annot exist?
      annot_t * annot = edf->annotations->find( anames[a] );
      if ( annot == NULL ) continue;
      const std::string & class_name = anames[a];
      
      // get all events
      const annot_map_t & events = annot->interval_events;

      //std::cout << " considering " << events.size() << "\n";
      //int idx = 0;
      
      annot_map_t::const_iterator aa = events.begin();
      while ( aa != events.end() )
	{
	  // instance ID (or not)
	  const std::string inst_id = ignore_instance_ids ? "." : aa->first.id ;
	  
	  // ++idx;
	  // std::cout << " idx " << idx << " class_name = " << class_name <<  " " << inst_id << "\n";

	  
	  // get main interval
	  const interval_t & interval = aa->first.interval;
      
	  eigen_matslice_t mslice( *edf , signals , interval );	  
	  
	  const Eigen::MatrixXd & X = mslice.data_ref();
          const int rows = X.rows();
          const int cols = X.cols();

	  // add to count, accumulate mean
	  an[ class_name ][ inst_id ] += rows;	  
	  Eigen::ArrayXd sum = X.array().colwise().sum();	  
	  for (int s=0; s<ns; s++)
	    ax[ class_name ][ inst_id ][ s ] += sum[ s ];

	  // repeat for flanking regions?
	  if ( flanking )
	    {
	      // left
	      interval_t left = interval;
	      left.shift_left( flanking_tp );	      
	      eigen_matslice_t left_mslice( *edf , signals , left );
	      const Eigen::MatrixXd & left_X = left_mslice.data_ref();
	      left_an[ class_name ][ inst_id ] += left_X.rows();
	      Eigen::ArrayXd left_sum = left_X.array().colwise().sum();
	      for (int s=0; s<ns; s++)
		left_ax[ class_name ][ inst_id ][ s ] += left_sum[ s ];

	      // right
	      interval_t right = interval;
	      right.shift_right( flanking_tp );	      
	      eigen_matslice_t right_mslice( *edf , signals , right );
	      const Eigen::MatrixXd & right_X = right_mslice.data_ref();
	      right_an[ class_name ][ inst_id ] += right_X.rows();
	      Eigen::ArrayXd right_sum = right_X.array().colwise().sum();
	      for (int s=0; s<ns; s++)
		right_ax[ class_name ][ inst_id ][ s ] += right_sum[ s ];	      	      
	    }
	  
	  // next annotation
	  ++aa;
	}

    } // next annotation
  
  
  //
  // Report means, along w/ normalized values (optionally) 
  //

 
  // first, by by channel

  for (int s=0; s<ns; s++)
    {

      writer.level( signals.label( s ) , globals::signal_strat );
      
      // class -> [instance] -> N   [ assumes same SR across channel ]
      // class -> [instance] -> channel -> sum 
      // std::map<std::string,std::map<std::string,int> > an;
      // std::map<std::string,std::map<std::string,std::map<int,double> > > ax;  
      //                                                     ^
      //                                                     |
      //                                                 channel slot

      //
      // Build norm tables (min/max ranges, within annot class only)
      //
      
      std::map<std::string,double> ann2inst_min;
      std::map<std::string,double> ann2inst_max;
      
      std::map<std::string,std::map<std::string,int> >::const_iterator ii = an.begin();
      while ( ii != an.end() )
	{
 
	  double minval = 0 , maxval = 0;
	  
	  // by instance ID
	  std::map<std::string,int>::const_iterator jj = ii->second.begin();
          while ( jj != ii->second.end() )
            {
	      
	      const double x = ax[ ii->first ][ jj->first ][ s ] / (double)jj->second;

	      // min/max
	      if ( jj == ii->second.begin() )
		minval = maxval = x;
	      else if ( x < minval )
		minval = x;
	      else if ( x > maxval )
		maxval = x;
	      
	      ++jj;
	    }

	  // get mean for this class
	  ann2inst_min[ ii->first ] = minval;
	  ann2inst_max[ ii->first ] = maxval;
	  
	  ++ii;
	}

      
      //
      // Report outputs
      //
      
      // by annotation class
      ii = an.begin();
      while ( ii != an.end() )
	{
	  
	  writer.level( ii->first , globals::annot_strat );
	  
	  const bool do_inst_norms = ii->second.size() > 2 && ! ignore_instance_ids ;
	  
	  // by instance ID 	  
	  std::map<std::string,int>::const_iterator jj = ii->second.begin();
	  while ( jj != ii->second.end() )
	    {
	      
	      // if ignoring instance IDs, then only a single '.' here, so skip
	      // adding as a factor
	      if ( ! ignore_instance_ids ) 
		writer.level( jj->first , globals::annot_instance_strat );
	      
	      // by channel
	      // ax = ax[ ii->first ][ jj->first ][ s ] 
	      const double x = ax[ ii->first ][ jj->first ][ s ] / (double)jj->second ;
	      
	      // main mean
	      writer.value( "M" , x );
	      writer.value( "S" , jj->second / (double)Fs ); // span in seconds
	      
	      // normed? 
	      if ( do_inst_norms )
		{
		  writer.value( "M1" , ( x - ann2inst_min[ ii->first ] ) / ( ann2inst_max[ ii->first ] - ann2inst_min[ ii->first ] ) );
		}
	      
		
	      // flanking regions?
	      if ( flanking )
		{
		  writer.value( "L" , left_ax[ ii->first ][ jj->first ][ s ] / (double)left_an[ ii->first ][ jj->first ] ) ;
		  writer.value( "R" , right_ax[ ii->first ][ jj->first ][ s ] / (double)right_an[ ii->first ][ jj->first ] ) ;
		}

	      // next instance
	      ++jj;
	    }	  

	  if ( ! ignore_instance_ids )
	    writer.unlevel( globals::annot_instance_strat );
	  
	  // next class
	  ++ii;	  
	}

      writer.unlevel( globals::annot_strat );
      
      // next channel
    }
  
  writer.unlevel( globals::signal_strat );
  
  // all done
}


std::set<interval_t> timeline_t::gaps( const std::set<interval_t> & segs )
{
  std::set<interval_t> g;

  // no segs - implies one big gap
  if ( segs.size() == 0 )
    {
      g.insert( interval_t( 0LLU , last_time_point_tp + 1LLU  ) );
      return g;
    }

  // start/end?
  std::set<interval_t>::const_iterator ss = segs.begin();
  if ( ss->start != 0LLU ) g.insert( interval_t( 0LLU , ss->start ) );
  
  std::set<interval_t>::const_iterator ss1 = segs.begin();
  ++ss1;
  
  while ( ss1 != segs.end() )
    {
      g.insert( interval_t( ss->stop , ss1->start ) );
      ++ss1;
      ++ss;
    }

  // end? back up one
  --ss1;
  if ( ss1->stop != last_time_point_tp + 1LLU )
    g.insert( interval_t( ss1->stop , last_time_point_tp + 1LLU ) );
  return g;
}

std::set<interval_t> timeline_t::segments() 
{
  // return a list of current segments, i.e. mirroring the internal EDF+
  // same logic/code as for SEGMENTS command (edf/dumper.cpp)

  std::set<interval_t> segs;
  
  // we only need to consider this for discontinuous EDF+ 
  
  if ( edf->header.continuous || ! edf->header.edfplus )
    {
      segs.insert( interval_t( 0 , total_duration_tp ) );
      return segs;
    }

  
  // need to query the time-tracks
    
  int r = first_record();
  
  uint64_t tp0 = rec2tp[r];
  
  uint64_t tp_start = tp0;

  while ( r != -1 )
    {
      
      // next record
      r = next_record( r );
      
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
	  tp = rec2tp[r] ;
	  
	  // discontinuity / end of segment?
	  // allow for minor round, must be within
	  // 1/10,000th of a second
	  // 0.0001 * 1e9 =  1e+05 tps
	  
          uint64_t len = tp - tp0;
	  uint64_t dif = len > edf->header.record_duration_tp ? len - edf->header.record_duration_tp : edf->header.record_duration_tp - len ;
          segend = dif > 10000LLU;
	  
	}
      
      // record this segment 
      
      if ( segend )
	{
	  
	  double secs1 = tp_start * globals::tp_duration ; 	  
	  double secs2 = tp0 * globals::tp_duration + edf->header.record_duration; 

	  // start = tp_start
	  // end   = tp0 + header.record_duration_tp  (i.e. up to and +1 past end of record)
	  segs.insert( interval_t( tp_start , tp0 + edf->header.record_duration_tp ) );
	  
	  // current point becomes start of the next segment
	  tp_start = tp;
	  
	}
      
      // current point becomes the last one, for next lookup
      tp0 = tp;
      
    }

  return segs;
  
}


void timeline_t::set_annot_metadata( const param_t & param )
{

  //  annot  : annotations to add MD to
  //  md     : key name of meta-data
  //  w     : specify a window +/- x seconds around each
  //  w-left / w-right : window only to left or right
  
  //  sig   : name of signal(s)
  //          implies signal mode;
  //          should be a single signal 
  //                   
  
  //  other : other annots
  //          cannot include self
  //          can be multiple (in which case, all annots are effectively pooled)
  
  //
  // functions: 
  //   signal-mode functions: mean, min, max, range, sd
  //     
  //   annot-mode functions:
  //        overlap (0/1) : is this key annot spanned by 1+ other annot?
  //        complete-overlap (0/1)  : is key annot completely spanned by (1+) of other annots?
  //        count (N) : count number of instances of all others
  //        nearest : distance to nearestN (in seconds) [ 0 ]
  //        nearest-midpoint : similar, but based on annot midpoints
  
  
  //
  // annot(s) to add MD to 
  //

  if ( ! param.has( "annot" ) ) Helper::halt( "no annotations specified: e.g. annot=A1,A2" );
  std::vector<std::string> anames = param.strvector_xsigs( "annot" );

	  
  //
  // flanking windows
  //

  const bool flanking = param.has( "w" );
  const double flanking_tp = flanking ? param.requires_dbl( "w" ) * globals::tp_1sec : 0 ;

  const bool left_flanking = param.has( "w-left" );
  const double left_flanking_tp = left_flanking ? param.requires_dbl( "w-left" ) * globals::tp_1sec : 0 ;

  const bool right_flanking = param.has( "w-right" );
  const double right_flanking_tp = right_flanking ? param.requires_dbl( "w-right" ) * globals::tp_1sec : 0 ;

  if ( flanking && ( left_flanking || right_flanking ) )
    Helper::halt( "cannot specify both 'w' and 'left-w' or 'right-w'" );

  //
  // flatten other annots (i.e. to define complete-overlap, etc,  we ignore that we have N2-N2 epoch boundary
  //   but for other contexts, e.g. count, we need to have option to not flatten
  //

  const bool flatten = param.has( "flatten" );
  
  //
  // signals
  //
  
  const bool no_annotations = true;
  signal_list_t signals = edf->header.signal_list( param.value( "sig" ) , no_annotations );  
  const int ns = signals.size() ;
  // if ns > 1 then the channel label gets added to mdtag;

  const bool signal_mode = param.value("sig") != "*" && ns > 0 ; 
  
  if ( signal_mode )
    {
      if ( ns == 0 ) Helper::halt( "no valid signals found" );
      const int Fs = edf->header.sampling_freq( signals(0) );      
      for (int s=1; s<ns; s++)
	if ( edf->header.sampling_freq( signals(s) ) != Fs )
	  Helper::halt( "signals must have similar sampling rates" );
    }

  //
  // special case: add metadata for duration of event
  //

  const bool dur_mode = param.has( "dur" ) ;

  //
  // expression mode: evaluate a per-instance expr using existing metadata as variables
  //

  const bool expr_mode = param.has( "expr" );

  //
  // other annots (flag/count/gap/copy-md/... functions)
  //

  const bool other_mode = param.has( "other" );

  std::vector<std::string> oanames;
  if ( other_mode )
    oanames = param.strvector_xsigs( "other" );

  //
  // can only be in a single mode
  //

  if ( dur_mode + other_mode + signal_mode + expr_mode != 1 )
    Helper::halt( "specify exactly one mode: dur, sig (with mean/min/max/range), "
		  "other (with flag/count/gap/copy-md function), or expr" );

  //
  // functions
  //

  std::string fn = "";
  std::string look_mode = "";
  std::string copy_md = "";
  std::string prefer_mode = "first";
  
  if ( signal_mode )
    {
      int fc = 0;
      if ( param.has( "mean" ) ) { fn = "mean"; ++fc; } 
      if ( param.has( "min" ) ) { fn = "min"; ++fc; } 
      if ( param.has( "max" ) ) { fn = "max"; ++fc; }
      if ( param.has( "range" ) ) { fn = "range"; ++fc; }
      if ( fc != 1 ) Helper::halt( "must specify exactly one of: mean, min, max, range" );
    }
  else if ( other_mode )
    {
      const bool copy_mode = param.has( "copy-md" );
      const bool flag_mode = param.has( "flag" );
      const bool overlap_alias_mode = param.has( "overlap" );
      const bool complete_overlap_mode = param.has( "complete-overlap" );
      const bool whole_other_mode = param.has( "whole-other" );
      const bool count_mode = param.has( "count" );
      const bool gap_mode = param.has( "gap" );
      const bool gap_start_mode = param.has( "gap-start" );
      const bool gap_stop_mode = param.has( "gap-stop" );
      const bool gap_midpoint_mode = param.has( "gap-midpoint" );
      const bool nearest_alias_mode = param.has( "nearest" );
      const bool nearest_start_alias_mode = param.has( "nearest-start" );
      const bool nearest_stop_alias_mode = param.has( "nearest-stop" );
      const bool nearest_midpoint_alias_mode = param.has( "nearest-midpoint" );

      int fc = 0; 
      if ( flag_mode ) { fn = "flag"; ++fc; }
      if ( overlap_alias_mode ) { fn = "flag"; ++fc; }
      if ( complete_overlap_mode ) { fn = "complete-overlap"; ++fc; }
      if ( whole_other_mode ) { fn = "whole-other"; ++fc; }
      if ( count_mode ) { fn = "count"; ++fc; }
      if ( gap_mode ) { fn = "gap"; ++fc; }
      if ( gap_start_mode ) { fn = "gap-start"; ++fc; }
      if ( gap_stop_mode ) { fn = "gap-stop"; ++fc; }
      if ( gap_midpoint_mode ) { fn = "gap-midpoint"; ++fc; }
      if ( copy_mode ) { fn = "copy-md"; ++fc; }
      if ( nearest_alias_mode ) { fn = "gap"; ++fc; }
      if ( nearest_start_alias_mode ) { fn = "gap-start"; ++fc; }
      if ( nearest_stop_alias_mode ) { fn = "gap-stop"; ++fc; }
      if ( nearest_midpoint_alias_mode ) { fn = "gap-midpoint"; ++fc; }

      if ( fc != 1 )
	Helper::halt( "must specify exactly one of: flag, count, complete-overlap, whole-other, gap, gap-start, gap-stop, gap-midpoint, copy-md" );

      const bool explicit_look = param.has( "look" );
      if ( explicit_look )
	look_mode = param.value( "look" );
      else if ( overlap_alias_mode )
	look_mode = "overlap";
      else if ( nearest_alias_mode || nearest_start_alias_mode || nearest_stop_alias_mode || nearest_midpoint_alias_mode )
	look_mode = "nearest";
      else
	look_mode = "any";

      if ( look_mode != "any"
	   && look_mode != "overlap"
	   && look_mode != "next"
	   && look_mode != "prev"
	   && look_mode != "nearest"
	   && look_mode != "next-start"
	   && look_mode != "next-stop"
	   && look_mode != "next-midpoint"
	   && look_mode != "prev-start"
	   && look_mode != "prev-stop"
	   && look_mode != "prev-midpoint" )
	Helper::halt( "look= must be one of: any, overlap, next, prev, nearest, next-start, next-stop, next-midpoint, prev-start, prev-stop, prev-midpoint" );

      if ( overlap_alias_mode && explicit_look && look_mode != "overlap" && look_mode != "any" )
	Helper::halt( "overlap is only compatible with look=overlap (or omitted look=)" );

      if ( ( nearest_alias_mode || nearest_start_alias_mode || nearest_stop_alias_mode || nearest_midpoint_alias_mode )
	   && explicit_look && look_mode != "nearest" )
	Helper::halt( "nearest aliases are only compatible with look=nearest (or omitted look=)" );

      if ( fn == "copy-md" )
	{
	  copy_md = param.requires( "copy-md" );
	  if ( look_mode == "any" )
	    Helper::halt( "copy-md= requires look= to select a specific other annotation" );
	}

      if ( ( fn == "gap" || fn == "gap-start" || fn == "gap-stop" || fn == "gap-midpoint" )
	   && look_mode == "any" )
	Helper::halt( "gap outputs require look= to select a specific other annotation" );

      if ( ( fn == "complete-overlap" || fn == "whole-other" )
	   && look_mode != "any" && look_mode != "overlap" )
	Helper::halt( "complete-overlap and whole-other are only defined for look=any or look=overlap" );

      if ( param.has( "prefer" ) )
	{
	  prefer_mode = param.value( "prefer" );
	  if ( prefer_mode != "first" && prefer_mode != "last" && prefer_mode != "longest" )
	    Helper::halt( "prefer= must be one of: first, last, longest" );
	}
      else
	prefer_mode = ( look_mode == "any" || look_mode == "overlap" ) ? "longest" : "first";

      if ( flatten
	   && ( fn == "copy-md" || fn == "gap" || fn == "gap-start" || fn == "gap-stop" || fn == "gap-midpoint" )
	   && ( look_mode == "any" || look_mode == "overlap" ) )
	Helper::halt( "flatten is only supported for flag, count, complete-overlap, and whole-other" );
    }


  //
  // MD tag 
  //

  std::string mdtag = param.requires( "md" );
  
  //
  // parse expression for expr_mode (done once; re-bound per instance inside the loop)
  //

  Eval * expr_eval = NULL;
  if ( expr_mode )
    {
      std::string expr_str = Helper::unquote( param.requires( "expr" ) , '#' );
      expr_eval = new Eval( expr_str );
      logger << "  META expr= : " << expr_str << "\n";
    }

  //
  // other-mode parameters and lookups
  //

  struct meta_other_t {
    interval_t interval;
    instance_t * instance;
    std::string label;
  };

  std::multimap< interval_t , meta_other_t > b_events;
  std::multimap< uint64_t , meta_other_t > b_starts;
  std::multimap< uint64_t , meta_other_t > b_stops;
  std::multimap< uint64_t , meta_other_t > b_midpoints;
  std::vector<annot_t*> b_annot_ptrs;
  std::vector<std::string> b_annot_names;

  if ( other_mode )
    {
      for (int oa=0; oa<(int)oanames.size(); oa++)
	{
	  annot_t * ba = annotations->find( oanames[oa] );
	  if ( ba == NULL ) continue;
	  b_annot_ptrs.push_back( ba );
	  b_annot_names.push_back( oanames[oa] );

	  const annot_map_t & bevs = ba->interval_events;
	  annot_map_t::const_iterator ii = bevs.begin();
	  while ( ii != bevs.end() )
	    {
	      meta_other_t evt;
	      evt.interval = ii->first.interval;
	      evt.instance = ii->second;
	      evt.label = oanames[oa];
	      b_events.insert( std::make_pair( evt.interval , evt ) );
	      b_starts.insert( std::make_pair( evt.interval.start , evt ) );
	      b_stops.insert( std::make_pair( evt.interval.stop , evt ) );
	      b_midpoints.insert( std::make_pair( evt.interval.mid() , evt ) );
	      ++ii;
	    }
	}

      logger << "  built tables of " << b_events.size() << " other events for META lookups\n";
    }

  //
  // iterate over annots
  //

  for (int a=0; a<anames.size(); a++)
    {
      
      // does annot exist?
      annot_t * annot = edf->annotations->find( anames[a] );
      if ( annot == NULL ) continue;
      const std::string & class_name = anames[a];
      
      // get all events
      const annot_map_t & events = annot->interval_events;

      annot_map_t::const_iterator aa = events.begin();
      while ( aa != events.end() )
	{

	  const instance_idx_t & idx = aa->first;
	  instance_t * instance = aa->second;

	  // copy main interval
	  interval_t interval = idx.interval;


	  //
	  // special case: dur 
	  //

	  if ( dur_mode )
	    {
	      // use original interval, i.e. this is done pre-expansions
	      instance->set( mdtag , interval.duration_sec() );

	      // all done now --> to next event
	      ++aa;
	      continue;
	    }


	  //
	  // expr_mode: evaluate expression using this instance's metadata as scalar variables
	  //

	  if ( expr_mode )
	    {
	      // build a flat instance_t with each metadata field as a bare scalar variable
	      instance_t in;
	      std::map<std::string,avar_t*>::const_iterator kk = instance->data.begin();
	      while ( kk != instance->data.end() )
		{
		  const avar_t * v = kk->second;
		  globals::atype_t t = v->atype();
		  if      ( t == globals::A_DBL_T  ) in.set( kk->first , v->double_value() );
		  else if ( t == globals::A_INT_T  ) in.set( kk->first , v->int_value()    );
		  else if ( t == globals::A_TXT_T  ) in.set( kk->first , v->text_value()   );
		  else if ( t == globals::A_BOOL_T ) in.set( kk->first , v->bool_value()   );
		  ++kk;
		}
	      // also expose duration as 'dur'
	      in.set( "dur" , idx.interval.duration_sec() );

	      instance_t out;
	      expr_eval->bind( in , &out );
	      if ( expr_eval->evaluate() )
		{
		  Token::tok_type rt = expr_eval->rtype();
		  if ( rt == Token::FLOAT )
		    {
		      double d; expr_eval->value(d);
		      instance->set( mdtag , d );
		      annot->types[ mdtag ] = globals::A_DBL_T;
		    }
		  else if ( rt == Token::INT )
		    {
		      int i; expr_eval->value(i);
		      instance->set( mdtag , i );
		      annot->types[ mdtag ] = globals::A_INT_T;
		    }
		  else if ( rt == Token::STRING )
		    {
		      std::string s; expr_eval->value(s);
		      instance->set( mdtag , s );
		      annot->types[ mdtag ] = globals::A_TXT_T;
		    }
		  else if ( rt == Token::BOOL )
		    {
		      bool b; expr_eval->value(b);
		      instance->set( mdtag , b );
		      annot->types[ mdtag ] = globals::A_BOOL_T;
		    }
		}
	      ++aa; continue;
	    }


	  //
	  // annot-mode
	  //

	  if ( other_mode )
	    {
	      uint64_t right_win_tp = right_flanking ? (uint64_t)right_flanking_tp
		                    : ( flanking      ? (uint64_t)flanking_tp : 0 );
	      uint64_t left_win_tp  = left_flanking  ? (uint64_t)left_flanking_tp
		                    : ( flanking      ? (uint64_t)flanking_tp : 0 );
	      const bool has_right_win = right_flanking || flanking;
	      const bool has_left_win  = left_flanking  || flanking;
	      interval_t look_int = idx.interval;
	      if      ( flanking      ) look_int.expand( flanking_tp );
	      else if ( left_flanking ) look_int.expand_left( left_flanking_tp );
	      else if ( right_flanking) look_int.expand_right( right_flanking_tp );

	      typedef std::vector<meta_other_t> meta_other_list_t;

	      auto append_key_matches = [&]( const std::multimap< uint64_t , meta_other_t > & table ,
					     const uint64_t key ,
					     meta_other_list_t * out )
		{
		  std::pair< std::multimap< uint64_t , meta_other_t >::const_iterator ,
			     std::multimap< uint64_t , meta_other_t >::const_iterator > rr = table.equal_range( key );
		  std::multimap< uint64_t , meta_other_t >::const_iterator ii = rr.first;
		  while ( ii != rr.second )
		    {
		      out->push_back( ii->second );
		      ++ii;
		    }
		};

	      auto gather_overlap_candidates = [&]( const interval_t & query ) -> meta_other_list_t
		{
		  meta_other_list_t candidates;
		  for (int bi=0; bi<(int)b_annot_ptrs.size(); bi++)
		    {
		      annot_map_t ovlp = b_annot_ptrs[bi]->extract( query );
		      annot_map_t::const_iterator oi = ovlp.begin();
		      while ( oi != ovlp.end() )
			{
			  meta_other_t evt;
			  evt.interval = oi->first.interval;
			  evt.instance = oi->second;
			  evt.label = b_annot_names[bi];
			  candidates.push_back( evt );
			  ++oi;
			}
		    }
		  return candidates;
		};

	      auto pick_preferred = [&]( const meta_other_list_t & candidates , meta_other_t * matched ) -> bool
		{
		  if ( candidates.empty() ) return false;
		  *matched = candidates[0];

		  if ( prefer_mode == "last" )
		    {
		      for (int ci=1; ci<(int)candidates.size(); ci++)
			if ( candidates[ci].interval.start > matched->interval.start ) *matched = candidates[ci];
		    }
		  else if ( prefer_mode == "longest" )
		    {
		      uint64_t best_isect = 0;
		      for (int ci=0; ci<(int)candidates.size(); ci++)
			{
			  const interval_t & bi = candidates[ci].interval;
			  uint64_t is = bi.start > idx.interval.start ? bi.start : idx.interval.start;
			  uint64_t ie = bi.stop  < idx.interval.stop  ? bi.stop  : idx.interval.stop;
			  uint64_t isect = ie > is ? ie - is : 0;
			  if ( ci == 0 || isect > best_isect )
			    {
			      best_isect = isect;
			      *matched = candidates[ci];
			    }
			}
		    }
		  else
		    {
		      for (int ci=1; ci<(int)candidates.size(); ci++)
			if ( candidates[ci].interval.start < matched->interval.start ) *matched = candidates[ci];
		    }

		  return true;
		};

	      auto point_distance_tp = [&]( const uint64_t a , const uint64_t b ) -> uint64_t
		{
		  return a > b ? a - b : b - a;
		};

	      auto pick_nearest_point_candidates = [&]( const std::multimap< uint64_t , meta_other_t > & table ,
						       const uint64_t anchor ,
						       const uint64_t max_dist_tp ,
						       const bool has_max_dist ) -> meta_other_list_t
		{
		  meta_other_list_t candidates;
		  if ( table.empty() ) return candidates;

		  std::multimap< uint64_t , meta_other_t >::const_iterator hi = table.lower_bound( anchor );
		  bool have_best = false;
		  uint64_t best_dist = 0;

		  if ( hi != table.end() )
		    {
		      best_dist = point_distance_tp( hi->first , anchor );
		      if ( !has_max_dist || best_dist <= max_dist_tp )
			{
			  have_best = true;
			  append_key_matches( table , hi->first , &candidates );
			}
		    }

		  if ( hi != table.begin() )
		    {
		      std::multimap< uint64_t , meta_other_t >::const_iterator lo = hi;
		      --lo;
		      uint64_t d = point_distance_tp( lo->first , anchor );
		      if ( !has_max_dist || d <= max_dist_tp )
			{
			  if ( !have_best || d < best_dist )
			    {
			      candidates.clear();
			      best_dist = d;
			      have_best = true;
			      append_key_matches( table , lo->first , &candidates );
			    }
			  else if ( d == best_dist && ( hi == table.end() || lo->first != hi->first ) )
			    append_key_matches( table , lo->first , &candidates );
			}
		    }

		  return candidates;
		};

	      auto gap_point_sec = [&]( const uint64_t seed_tp , const uint64_t other_tp ) -> double
		{
		  if ( other_tp == seed_tp ) return 0;
		  const double sec = point_distance_tp( seed_tp , other_tp ) / (double)globals::tp_1sec;
		  return other_tp > seed_tp ? sec : -sec;
		};

	      meta_other_list_t candidates;
	      meta_other_t matched_evt;
	      bool have_matched_evt = false;

	      if ( look_mode == "any" || look_mode == "overlap" )
		candidates = gather_overlap_candidates( look_int );
	      else if ( look_mode == "next" )
		{
		  std::multimap< uint64_t , meta_other_t >::const_iterator ii = b_starts.lower_bound( idx.interval.stop );
		  if ( ii != b_starts.end() )
		    {
		      uint64_t gap = ii->first - idx.interval.stop;
		      if ( !has_right_win || gap <= right_win_tp )
			append_key_matches( b_starts , ii->first , &candidates );
		    }
		}
	      else if ( look_mode == "prev" )
		{
		  std::multimap< uint64_t , meta_other_t >::const_iterator ii = b_stops.upper_bound( idx.interval.start );
		  if ( ii != b_stops.begin() )
		    {
		      --ii;
		      uint64_t gap = idx.interval.start - ii->first;
		      if ( !has_left_win || gap <= left_win_tp )
			append_key_matches( b_stops , ii->first , &candidates );
		    }
		}
	      else if ( look_mode == "next-start" )
		{
		  std::multimap< uint64_t , meta_other_t >::const_iterator ii = b_starts.lower_bound( idx.interval.start );
		  if ( ii != b_starts.end() )
		    {
		      uint64_t gap = ii->first - idx.interval.start;
		      if ( !has_right_win || gap <= right_win_tp )
			append_key_matches( b_starts , ii->first , &candidates );
		    }
		}
	      else if ( look_mode == "next-stop" )
		{
		  std::multimap< uint64_t , meta_other_t >::const_iterator ii = b_stops.lower_bound( idx.interval.stop );
		  if ( ii != b_stops.end() )
		    {
		      uint64_t gap = ii->first - idx.interval.stop;
		      if ( !has_right_win || gap <= right_win_tp )
			append_key_matches( b_stops , ii->first , &candidates );
		    }
		}
	      else if ( look_mode == "next-midpoint" )
		{
		  const uint64_t mid = idx.interval.mid();
		  std::multimap< uint64_t , meta_other_t >::const_iterator ii = b_midpoints.lower_bound( mid );
		  if ( ii != b_midpoints.end() )
		    {
		      uint64_t gap = ii->first - mid;
		      if ( !has_right_win || gap <= right_win_tp )
			append_key_matches( b_midpoints , ii->first , &candidates );
		    }
		}
	      else if ( look_mode == "prev-start" )
		{
		  std::multimap< uint64_t , meta_other_t >::const_iterator ii = b_starts.upper_bound( idx.interval.start );
		  if ( ii != b_starts.begin() )
		    {
		      --ii;
		      uint64_t gap = idx.interval.start - ii->first;
		      if ( !has_left_win || gap <= left_win_tp )
			append_key_matches( b_starts , ii->first , &candidates );
		    }
		}
	      else if ( look_mode == "prev-stop" )
		{
		  std::multimap< uint64_t , meta_other_t >::const_iterator ii = b_stops.upper_bound( idx.interval.stop );
		  if ( ii != b_stops.begin() )
		    {
		      --ii;
		      uint64_t gap = idx.interval.stop - ii->first;
		      if ( !has_left_win || gap <= left_win_tp )
			append_key_matches( b_stops , ii->first , &candidates );
		    }
		}
	      else if ( look_mode == "prev-midpoint" )
		{
		  const uint64_t mid = idx.interval.mid();
		  std::multimap< uint64_t , meta_other_t >::const_iterator ii = b_midpoints.upper_bound( mid );
		  if ( ii != b_midpoints.begin() )
		    {
		      --ii;
		      uint64_t gap = mid - ii->first;
		      if ( !has_left_win || gap <= left_win_tp )
			append_key_matches( b_midpoints , ii->first , &candidates );
		    }
		}
	      else if ( look_mode == "nearest" )
		{
		  const bool point_nearest = fn == "gap-start" || fn == "gap-stop" || fn == "gap-midpoint";
		  const bool has_search_win = has_right_win || has_left_win;
		  const uint64_t search_tp = has_right_win ? right_win_tp : ( has_left_win ? left_win_tp : 0 );

		  if ( point_nearest )
		    {
		      if ( fn == "gap-start" )
			candidates = pick_nearest_point_candidates( b_starts , idx.interval.start , search_tp , has_search_win );
		      else if ( fn == "gap-stop" )
			candidates = pick_nearest_point_candidates( b_stops , idx.interval.stop , search_tp , has_search_win );
		      else if ( fn == "gap-midpoint" )
			candidates = pick_nearest_point_candidates( b_midpoints , idx.interval.mid() , search_tp , has_search_win );
		    }
		  else if ( !b_events.empty() )
		    {
		      std::multimap< interval_t , meta_other_t >::const_iterator ii = b_events.upper_bound( idx.interval );
		      bool any = false;
		      bool first_comp = true;
		      uint64_t dist = 0;
		      meta_other_t near_evt;

		      while ( 1 )
			{
			  if ( ii == b_events.end() )
			    {
			      --ii;
			    }

			  any = true;
			  const interval_t & other_interval = ii->second.interval;
			  const bool before = other_interval.stop  <= idx.interval.start;
			  const bool after  = other_interval.start >= idx.interval.stop;
			  uint64_t d1 = before ? idx.interval.start - other_interval.stop
					       : ( after ? other_interval.start - idx.interval.stop : 0 );

			  if ( d1 < dist || first_comp )
			    {
			      dist = d1;
			      near_evt = ii->second;
			      first_comp = false;
			    }

			  if ( dist == 0 ) break;

			  if ( has_search_win )
			    {
			      if ( idx.interval.start > other_interval.start
				   && idx.interval.start - other_interval.start > search_tp ) break;
			      if ( idx.interval.start < other_interval.start
				   && other_interval.start - idx.interval.start > search_tp ) break;
			    }
			  if ( ii == b_events.begin() ) break;
			  --ii;
			}

		      if ( any && ( !has_search_win || dist <= search_tp ) )
			{
			  if ( dist == 0 )
			    candidates = gather_overlap_candidates( idx.interval );
			  else
			    candidates.push_back( near_evt );
			}
		    }
		}

	      std::set<interval_t> flattened_candidates;
	      bool use_flattened_candidates = flatten
		&& ( look_mode == "any" || look_mode == "overlap" )
		&& ( fn == "flag" || fn == "count" || fn == "complete-overlap" || fn == "whole-other" );
	      if ( use_flattened_candidates )
		{
		  for (int ci=0; ci<(int)candidates.size(); ci++)
		    flattened_candidates.insert( candidates[ci].interval );
		  flattened_candidates = annotate_t::flatten( flattened_candidates );
		}

	      if ( fn == "copy-md"
		   || fn == "gap"
		   || fn == "gap-start"
		   || fn == "gap-stop"
		   || fn == "gap-midpoint" )
		have_matched_evt = pick_preferred( candidates , &matched_evt );

	      if ( fn == "flag" )
		{
		  const int value = use_flattened_candidates ? (int)( flattened_candidates.size() != 0 )
							     : (int)( candidates.size() != 0 );
		  instance->set( mdtag , value );
		  annot->types[ mdtag ] = globals::A_INT_T;
		}
	      else if ( fn == "count" )
		{
		  const int value = use_flattened_candidates ? (int)flattened_candidates.size()
							     : (int)candidates.size();
		  instance->set( mdtag , value );
		  annot->types[ mdtag ] = globals::A_INT_T;
		}
	      else if ( fn == "complete-overlap" )
		{
		  int x = 0;
		  if ( use_flattened_candidates )
		    {
		      std::set<interval_t>::const_iterator ii = flattened_candidates.begin();
		      while ( ii != flattened_candidates.end() )
			{
			  if ( look_int.is_completely_spanned_by( *ii ) ) { x = 1; break; }
			  ++ii;
			}
		    }
		  else
		    {
		      for (int ci=0; ci<(int)candidates.size(); ci++)
			if ( look_int.is_completely_spanned_by( candidates[ci].interval ) ) { x = 1; break; }
		    }
		  instance->set( mdtag , x );
		  annot->types[ mdtag ] = globals::A_INT_T;
		}
	      else if ( fn == "whole-other" )
		{
		  int x = 0;
		  if ( use_flattened_candidates )
		    {
		      std::set<interval_t>::const_iterator ii = flattened_candidates.begin();
		      while ( ii != flattened_candidates.end() )
			{
			  if ( ii->is_completely_spanned_by( look_int ) ) { x = 1; break; }
			  ++ii;
			}
		    }
		  else
		    {
		      for (int ci=0; ci<(int)candidates.size(); ci++)
			if ( candidates[ci].interval.is_completely_spanned_by( look_int ) ) { x = 1; break; }
		    }
		  instance->set( mdtag , x );
		  annot->types[ mdtag ] = globals::A_INT_T;
		}
	      else if ( fn == "copy-md" )
		{
		  if ( have_matched_evt )
		    {
		      avar_t * v = matched_evt.instance->find( copy_md );
		      if ( v != NULL )
			{
			  globals::atype_t t = v->atype();
			  if      ( t == globals::A_DBL_T  ) { instance->set( mdtag , v->double_value() ); annot->types[mdtag] = t; }
			  else if ( t == globals::A_INT_T  ) { instance->set( mdtag , v->int_value()    ); annot->types[mdtag] = t; }
			  else if ( t == globals::A_TXT_T  ) { instance->set( mdtag , v->text_value()   ); annot->types[mdtag] = t; }
			  else if ( t == globals::A_BOOL_T ) { instance->set( mdtag , v->bool_value()   ); annot->types[mdtag] = t; }
			}
		    }
		}
	      else if ( fn == "gap" || fn == "gap-start" || fn == "gap-stop" || fn == "gap-midpoint" )
		{
		  if ( have_matched_evt )
		    {
		      double sec = 0;
		      if ( fn == "gap" )
			{
			  const bool before = matched_evt.interval.stop  <= idx.interval.start;
			  const bool after  = matched_evt.interval.start >= idx.interval.stop;
			  if ( before )
			    sec = - ( idx.interval.start - matched_evt.interval.stop ) / (double)globals::tp_1sec;
			  else if ( after )
			    sec =   ( matched_evt.interval.start - idx.interval.stop ) / (double)globals::tp_1sec;
			}
		      else if ( fn == "gap-start" )
			sec = gap_point_sec( idx.interval.start , matched_evt.interval.start );
		      else if ( fn == "gap-stop" )
			sec = gap_point_sec( idx.interval.stop , matched_evt.interval.stop );
		      else if ( fn == "gap-midpoint" )
			sec = gap_point_sec( idx.interval.mid() , matched_evt.interval.mid() );

		      instance->set( mdtag , sec );
		      instance->set( mdtag + "_id" , matched_evt.label );
		      annot->types[ mdtag ] = globals::A_DBL_T;
		      annot->types[ mdtag + "_id" ] = globals::A_TXT_T;
		    }
		  else
		    {
		      std::string lab1 = ".";
		      instance->set( mdtag + "_id" , lab1 );
		      annot->types[ mdtag + "_id" ] = globals::A_TXT_T;
		    }
		}

	      ++aa;
	      continue;
	    }


	  //
	  // expand?
	  //
	  
	  if ( flanking ) interval.expand( flanking_tp );
	  else if ( left_flanking ) interval.expand_left( left_flanking_tp );
	  else if ( right_flanking ) interval.expand_right( right_flanking_tp );

	  //
	  // signal mode
	  //
	  
	  if ( signal_mode )
	    {	      	      
	      eigen_matslice_t mslice( *edf , signals , interval );	  
	      
	      const Eigen::MatrixXd & X = mslice.data_ref();
	      
	      Eigen::ArrayXd stat;

	      if ( fn == "mean" ) stat = X.array().colwise().mean();
	      else if ( fn == "min" ) stat = X.array().colwise().minCoeff();
	      else if ( fn == "max" ) stat = X.array().colwise().maxCoeff();	  
	      else if ( fn == "range" ) stat = X.array().colwise().maxCoeff() - X.array().colwise().minCoeff();
	      
	      // add as meta-data
	      if ( ns == 1 ) instance->set( mdtag , stat[0] );
	      else for (int s=0; s<ns; s++) instance->set( mdtag + "_" + signals.label(s) , stat[s] );
	    }
	  
	  // next event
	  ++aa;
	}
      
    } // next annotation class

  if ( expr_eval ) delete expr_eval;

  // all done
}




//
// Implements AXA 
//

void timeline_t::annot_crosstabs( const param_t & param )
{

  // for root-match
  std::vector<std::string> names = annotations->names();
  
  // get list of annotations
  std::vector<std::string> requested = param.has( "annot" ) && param.value( "annot" ) != "."
    ? param.strvector_xsigs( "annot" )
    : names ; 
  
  // allow root-matching
  //  requested = Helper::set2vec( annotate_t::root_match( Helper::vec2set( requested ) , names ) );
  
  // group annots by class only, or also by instance IDs?
  const bool by_instance = param.has( "by-instance" );
  
  // only consider cls-cls comparisons where the instance ID matches
  //   e.g. cls = ISO(band)  inst = ISO(phasebin)
  const bool match_instance = param.has( "match-instance" );
  if ( match_instance && ! by_instance ) Helper::halt( "match-instance requires by-instance is set" );

  
  // flatten events?
  const bool flatten = param.has( "flatten" ) ? param.yesno( "flatten" ) : false;

  // event-level output?
  const bool verbose = param.has( "verbose" ) ? param.yesno( "verbose" ) : false;

  // within channel only? 
  //  note: some annotations might not have a channel specified,
  //        in which case the catch all "." counts as a 'channel'
  const bool within_channel = param.has( "within-channel" );

  // anchor (-1,0,+1) for start, mid, stop
  const int anchor = param.has( "start" ) ? -1 : ( param.has( "stop" ) ? +1 : 0 ) ; 
  
  // time limit for match  ( neg means no window) 
  const double window = param.has( "w" ) ? param.requires_dbl( "w" ) : -1 ; 

  // truncate to window (vs default, to exclude)  [ same behav as OVERLAP ] 
  const bool truncate_to_window = param.has( "truncate" ) || param.has( "trunc" );
  
  // Background segments are half-open and shared by distance and offset analyses.
  const bool has_bg = param.has( "bg" );
  const bool do_offset = param.has( "offset" );
  if ( do_offset && ! has_bg ) Helper::halt( "AXA offset requires bg" );
  // optionally restrict (potentially large) offset output to a subset of seeds;
  // other AXA outputs remain all-by-all
  const bool offset_seed_subset = param.has( "offset-seed" );
  if ( offset_seed_subset && ! do_offset ) Helper::halt( "AXA offset-seed requires offset" );
  const std::set<std::string> offset_seeds = offset_seed_subset ?
    param.strset_xsigs( "offset-seed" ) : std::set<std::string>();
  std::vector<interval_t> background;
  if ( has_bg )
    {
      std::set<interval_t> raw;
      for ( const auto & name : param.strvector_xsigs( "bg" ) )
        {
          annot_t * bg = annotations->find( name );
          if ( bg == NULL ) Helper::halt( "AXA background annotation not found: " + name );
          for ( const auto & event : bg->interval_events )
            if ( event.first.interval.stop > event.first.interval.start )
              raw.insert( event.first.interval );
        }
      for ( const auto & interval : raw )
        {
          if ( background.empty() || interval.start > background.back().stop )
            background.push_back( interval );
          else if ( interval.stop > background.back().stop )
            background.back().stop = interval.stop;
        }
    }
  const auto anchor_tp = [anchor]( const interval_t & i ) {
    return anchor == -1 ? i.start : ( anchor == 1 ? i.stop : i.mid() );
  };
  const auto segment = [&background,has_bg]( uint64_t t ) {
    if ( ! has_bg ) return 0;
    auto i = std::upper_bound( background.begin(), background.end(), t,
                              []( uint64_t x, const interval_t & b ) { return x < b.start; } );
    if ( i == background.begin() ) return -1;
    --i;
    return t < i->stop ? int( i - background.begin() ) : -1;
  };
  // Lag grid: centres at 0, +/-increment, ... up to +/-max; each window is the
  // half-open interval [centre - width/2, centre + width/2). OFFSET is the centre (seconds).
  std::vector<std::pair<double,double> > offset_windows;
  std::vector<double> offset_centres;
  if ( do_offset )
    {
      const auto v = param.dblvector( "offset" );
      if ( v.size() != 3 ) Helper::halt( "AXA expects offset=width,increment,max, but found: " + Helper::int2str( (int)v.size() ) + " values" );
      if ( ! std::isfinite(v[0]) || ! std::isfinite(v[1]) || ! std::isfinite(v[2]) ||
           v[0] <= 0 || v[1] <= 0 || v[2] < 0 ||
           (v[0] + v[2]) * globals::tp_1sec >= std::ldexp(1.0, 63) ||
           v[1] * globals::tp_1sec >= std::ldexp(1.0, 63) )
        Helper::halt( "AXA offset requires positive width/increment and nonnegative maximum" );
      const uint64_t width = std::llround( v[0] * globals::tp_1sec );
      const uint64_t increment = std::llround( v[1] * globals::tp_1sec );
      const uint64_t maximum = std::llround( v[2] * globals::tp_1sec );
      if ( width == 0 || increment == 0 ) Helper::halt( "AXA offset width/increment must be at least one timepoint" );
      const int64_t n = maximum / increment;
      const double half = width / 2.0;
      for ( int64_t i = -n; i <= n; ++i )
        {
          const double c = ( i * (int64_t)increment ) / (double)globals::tp_1sec;
          offset_windows.push_back( std::make_pair( ( i * (int64_t)increment - half ) / (double)globals::tp_1sec ,
                                                    ( i * (int64_t)increment + half ) / (double)globals::tp_1sec ) );
          offset_centres.push_back( c );
        }
    }

   // count implied annotations 
   if ( requested.size() == 0 )
     Helper::halt( "no annotations" );

   //
   // build up table of events
   //

   // ch -> annot -> interval lists
   std::map<std::string,std::map<std::string,std::set<interval_t> > > events;

   // track annot instance ID (for match-instance) 
   std::map<std::string,std::string> label2instance;

   // label (possibly class_instance) -> class (for offset-seed matching)
   std::map<std::string,std::string> label2class;


   //
   // iterate over each annotation
   //

   for (int a = 0 ; a < requested.size() ; a++ ) 
     {

       annot_t * annot = annotations->find( requested[a] );

       if ( annot == NULL ) continue;

       const int num_events = annot->num_interval_events();

       logger << "  found " << num_events << " instances of " << requested[a] << "\n";

       //
       // iterator over interval/event map
       //

       const std::string label = requested[a];

       annot_map_t::const_iterator ii = annot->interval_events.begin();
       while ( ii != annot->interval_events.end() )
	 {	  

	   const instance_idx_t & instance_idx = ii->first;

	   // add to the list

	   const std::string ch_str = within_channel ? instance_idx.ch_str : "." ;
	   const std::string label1  = label + ( by_instance ? "_" + instance_idx.id : "" ); 
	   if ( match_instance ) label2instance[ label1 ] = instance_idx.id; 
	   label2class[ label1 ] = label;

	   // record
	   events[ ch_str ][ label1 ].insert( instance_idx.interval );

	   ++ii;
	 }

     }

   //
   // Flatten all events first?
   //  - if within channel, then flattening only happens w/in channels too
   //

   if ( flatten )
     {
       std::map<std::string,std::map<std::string,std::set<interval_t> > >::iterator aa = events.begin();
       while ( aa != events.end() )
	 {
	   std::map<std::string,std::set<interval_t> > & events1 = aa->second;
	   std::map<std::string,std::set<interval_t> >::iterator ee = events1.begin();
	   while ( ee != events1.end() )
	     {	      
	       int n1 = ee->second.size();
	       ee->second = annotate_t::flatten( ee->second );
	       int n2 = ee->second.size();
	       if ( n2 < n1 ) logger << "  reduced " << ee->first << " from " << n1 << " to " << n2 << " events\n";
	       ++ee;
	     }
	   ++aa;
	 }
     }


   //
   // Over each channel
   //

   std::map<std::string,std::map<std::string,std::set<interval_t> > >::const_iterator ch = events.begin();
   while ( ch != events.end() )
     {

       // track channel?

       if ( within_channel )
	 writer.level( ch->first , globals::signal_strat );


       //
       // Pull out annotations (for this channel) 
       //

       const std::map<std::string,std::set<interval_t> > & events1 = ch->second;

       std::map<std::string,std::map<int,std::vector<uint64_t> > > anchors;
       for ( const auto & cls : events1 )
         for ( const auto & event : cls.second )
           {
             const uint64_t t = anchor_tp( event );
             const int k = segment( t );
             if ( k >= 0 ) anchors[cls.first][k].push_back( t );
           }
       for ( auto & cls : anchors )
         for ( auto & seg : cls.second ) std::sort( seg.second.begin(), seg.second.end() );

       //
       // Nothing to do?
       //

       if ( events1.size() < 2 )
	 {
	   logger << "  *** nothing to do, fewer than two annotation classes found";
	   if ( within_channel ) logger << " for channel " << ch->first ;
	   logger << "\n";
	 }

       //
       // Consider all pairs of events
       //

       std::map<std::string,std::set<interval_t> >::const_iterator bb = events1.begin();
       while ( bb != events1.end() )
	 {

	   writer.level( bb->first , globals::annot_strat );

	   // we want to keep 'a' 'as is' (i.e. might be flattened, but might not be
	   //  but for 'b', here we should flatten to make the looks easier., for the
	   //  overlap analyses;  for the nearest analysis, keep the original set,
	   //  and extract the anchor point here:

	   // flatten remaining values
	   std::set<interval_t> eligible_b;
           for ( const auto & event : bb->second )
             if ( segment( anchor_tp( event ) ) >= 0 ) eligible_b.insert( event );
           const std::set<interval_t> b = annotate_t::flatten( eligible_b );

	   std::map<std::string,std::set<interval_t> >::const_iterator aa = events1.begin();
	   while ( aa != events1.end() )
	     {

	       // does instance match?
	       if ( match_instance ) 
		 {
		   // skip if not
		   if ( label2instance[ aa->first ] != label2instance[ bb->first ] )
		     {
		       ++aa;
		       continue;
		     }
		 }

	       writer.level( aa->first , "SEED" );

	       const std::set<interval_t> & a = aa->second;

	       // std::cout << "\n\n------------------------------"
	       //  		<< aa->first << " .... " << bb->first << "\n";

	       // to track outputs
	       std::vector<double> sav_p, sav_t, sav_n, sav_a;

	       // nearest (within w) [ will only contain instances that were within range ] 
	       std::vector<double> sav_d, sav_dabs;

	       // determine for lists a and b :
	       //   total % of overlap per all 'a'
	       //   mean % of overlap per 'a' event
	       //   num_secs of 'b' given 'a'
	       //   time from seed 'anchor' to nearest 'b' 'anchor' (signed + abs) 
	       //   % of 'a' with at least some 'b' overlap

	       // for each 'seed' (i.e. conditioning event)
	       std::set<interval_t>::const_iterator seed = a.begin();
	       while ( seed != a.end() )
		 {

                   const uint64_t seed_tp = anchor_tp( *seed );
                   const int k = segment( seed_tp );
                   if ( k < 0 ) { ++seed; continue; }
                   const auto & targets = anchors[bb->first][k];
                   // Choose nearest before applying exclusion/capping; ties go backwards.
                   auto next = std::lower_bound( targets.begin(), targets.end(), seed_tp );
                   if ( ! targets.empty() )
                     {
                       uint64_t nearest = next == targets.end() ? targets.back() : *next;
                       const auto distance = [seed_tp]( uint64_t t ) {
                         return t >= seed_tp ? t - seed_tp : seed_tp - t;
                       };
                       if ( next != targets.begin() && distance(*(next - 1)) <= distance(nearest) )
                         nearest = *(next - 1);
                       double d = distance(nearest) / (double)globals::tp_1sec;
                       if ( nearest < seed_tp ) d = -d;
                       if ( window < 0 || fabs(d) <= window || truncate_to_window )
                         {
                           if ( window >= 0 && fabs(d) > window ) d = d < 0 ? -window : window;
                           sav_d.push_back( d );
                           sav_dabs.push_back( fabs(d) );
                         }
                     }
                   // Points contribute to distances/profile, never interval-overlap means.
                   if ( seed->stop == seed->start ) { ++seed; continue; }

		  //
		  // Find overlaps (using the flattened b)
		  //
		  
		  std::set<interval_t>::const_iterator oclosest = b.upper_bound( *seed );

		  std::set<interval_t> overlaps;
		  
		  while ( 1 )
		    {
		      if ( oclosest == b.end() ) break;
		      if ( oclosest->start >= seed->stop ) break;
		      ++oclosest;
		    }
		  
		  // now count back
		  while ( 1 )
		    {		      
		      
		      if ( oclosest == b.begin() ) break;		  
		      --oclosest;
		      
		      //std::cout << " olap: back-track , considering " << oclosest->as_string() << "\n";
		      
		      if ( oclosest->stop <= seed->start )
			{
			  //std::cout << " olpa: gone past , breakingh\n";
			  break;
			}
		      
		      interval_t o( oclosest->start > seed->start ? oclosest->start : seed->start ,
				    oclosest->stop < seed->stop  ? oclosest->stop : seed->stop );
		      
		      overlaps.insert( o );		  
		    }
		  
		  const int n_olap = overlaps.size();
		  
		  double t_olap = 0;
		  
		  std::set<interval_t>::const_iterator oo = overlaps.begin();
		  while ( oo != overlaps.end() )
		    {
		      t_olap += oo->duration_sec();
		      ++oo;
		    }
		  
		  const double p_olap = t_olap / seed->duration_sec();
		  
		  sav_n.push_back( n_olap );
		  sav_t.push_back( t_olap );
		  sav_p.push_back( p_olap );
		  sav_a.push_back( n_olap > 0 );
		  
		  
		  //
		  // Verbose output?
		  //
		  
		  if ( verbose )
		    {
		      std::cout << " olap = " << bb->first << " " << aa->first << " = " << overlaps.size() << "\n";
		      
		    }
		  
		  ++seed;
		}
	      
	      //
	      // Now summarize outputs
	      //
	      
	      // mean per seed interval

	      // average proportion of seed overlapped by other 
	      if ( ! sav_p.empty() ) {
	      writer.value( "P" , MiscMath::mean( sav_p ) );
	      //writer.value( "P_MD" , MiscMath::median( sav_p ) );

	      // mean time-of-overlap 
	      writer.value( "T" , MiscMath::mean( sav_t ) );
	      //writer.value( "T_MD" , MiscMath::median( sav_t ) );

	      // mean number of other events that overlap the seed
	      writer.value( "N" , MiscMath::mean( sav_n ) );
	      //writer.value( "N_MD" , MiscMath::median( sav_n ) );
              }
	      
	      if ( sav_d.size() > 0 )
		{
		  // mean closest distance (time in seconds) 
		  writer.value( "D" , MiscMath::mean( sav_d ) );
		  // mean absolute closest distance (time in seconds) 
		  writer.value( "DABS" , MiscMath::mean( sav_dabs ) );
		}
	      // number of events within-range for distance calculation
	      writer.value( "D_N", (int)sav_d.size() );

	      // proportion of seeds with /any/ overlap by the other 
	      if ( ! sav_p.empty() ) {
	      writer.value( "A" , MiscMath::mean( sav_a ) );
	      
	      // grand totals
	      writer.value( "TOT_N" , MiscMath::sum( sav_n ) );
	      writer.value( "TOT_T" , MiscMath::sum( sav_t ) );
              }

              // offset-seed matches either the full label or (by-instance) its class
              const bool offset_this_seed = do_offset &&
                ( ! offset_seed_subset
                  || offset_seeds.count( aa->first )
                  || offset_seeds.count( label2class[ aa->first ] ) );

              if ( offset_this_seed )
                for ( size_t wi = 0; wi < offset_windows.size(); ++wi )
                  {
                    const auto & win = offset_windows[wi];
                    double observed = 0, exposure = 0, expected = 0;
                    for ( const auto & seeds : anchors[aa->first] )
                      {
                        const int k = seeds.first;
                        const auto & targets = anchors[bb->first][k];
                        const uint64_t begin = background[k].start, end = background[k].stop;
                        double segment_exposure = 0;
                        for ( uint64_t seed : seeds.second )
                          {
                            // Integer timepoints keep decimal boundary anchors exact.
                            const auto shifted = [seed]( double seconds ) {
                              const int64_t d = std::llround( seconds * globals::tp_1sec );
                              if ( d < 0 ) return seed < uint64_t(-d) ? uint64_t(0) : seed - uint64_t(-d);
                              const uint64_t mx = std::numeric_limits<uint64_t>::max();
                              return mx - seed < uint64_t(d) ? mx : seed + uint64_t(d);
                            };
                            const uint64_t lo = std::max( begin, shifted( win.first ) );
                            const uint64_t hi = std::min( end, shifted( win.second ) );
                            if ( hi <= lo ) continue;
                            segment_exposure += (hi - lo) / (double)globals::tp_1sec;
                            observed += std::lower_bound( targets.begin(), targets.end(), hi )
                                      - std::lower_bound( targets.begin(), targets.end(), lo );
                          }
                        exposure += segment_exposure;
                        expected += targets.size() / ((end - begin) / (double)globals::tp_1sec) * segment_exposure;
                      }
                    writer.level( offset_centres[wi], "OFFSET" );
                    writer.value( "INT", "[" + Helper::dbl2str(win.first) + "," + Helper::dbl2str(win.second) + ")" );
                    writer.value( "N_OBS", observed );
                    writer.value( "EXPOSURE", exposure );
                    writer.value( "N_EXP_RATE", expected );
                    if ( exposure > 0 ) writer.value( "RATE", observed / exposure );
                    if ( exposure > 0 && expected > 0 ) writer.value( "ENRICHMENT", observed / expected );
                    writer.unlevel( "OFFSET" );
                  }
	      
	      ++aa;
	    }
	  writer.unlevel( "SEED" );
	  
	  ++bb;
	}
      writer.unlevel( globals::annot_strat );

      ++ch;
    }

  if ( within_channel )
    writer.unlevel( globals::signal_strat );
}



// uint64_t s2a_interp( const std::vector<double> * d ,     // angles (0-360)
// 		     const std::vector<uint64_t> * tp ,  // time-points
// 		     const int i ,  // first point *after* target T
// 		     const double t ) // target
// {

//   // typically: e.g. if t = 90
//   //     i-1   89.7
//   //     T     90.0
//   //     i     90.2
//   // i.e. this spans the range
  
//   // however,

//   // scenario1: possible at 0 we wrapped around phase: (e.g. T = 0)
//   //   i-1    359.8
//   //   T        0.0
//   //   i        0.2
  
//   // scenario2: unlikely, but possible target is high
//   //   i-1    349.8
//   //   T      350.0
//   //   i      2.1

//   // so, test whether 
//   const bool scenario1 = (*d)[i-1] > t ;
//   const bool scenario2 = (*d)[i] < t ; 
  
//   // scenario1 : reduce first by 360
//   // scenario2 : increase second by 360

//   if ( scenario1 && scenario2 ) // should not happen
//     Helper::halt( "internal logic error in s2a_interp()" );
  
//   const double first  = scenario1 ? (*d)[i-1] - 360.0 : (*d)[i-1] ;
//   const double second = scenario2 ? (*d)[i] + 360.0 : (*d)[i] ;

//   if ( first > t || first > second || t > second )
//     Helper::halt( "internal logic error in s2a_interp()" );

//   // get proportional scaling
//   const double p = ( t - first ) / ( second - first );

//   // return an adjusted tp (i.e. no longer aligned with a sample point per se)
//   const uint64_t d1 = (*tp)[i] - (*tp)[i-1];
//   const uint64_t retval = (*tp)[i-1] + p * d1;
//   return retval;
// }


uint64_t s2a_interp(const std::vector<double>* d,
                    const std::vector<uint64_t>* tp,
                    int i,
                    double t)
{
  const double a = (*d)[i-1];
  const double b = (*d)[i];

  // with unwrapped phases, we expect local monotonic increase.
  if (!(a <= t && t <= b) || b == a)
    Helper::halt("internal logic error in s2a_interp()");

  const double p = (t - a) / (b - a);

  const double dt = double((*tp)[i] - (*tp)[i-1]);
  const double out = double((*tp)[i-1]) + p * dt;

  return (uint64_t) llround(out);
}
