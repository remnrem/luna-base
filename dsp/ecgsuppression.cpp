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

#include "ecgsuppression.h"

#include "param.h"
#include "resample.h"
#include "edf/edf.h"
#include "edf/slice.h"
#include "fir.h"
#include "dsp/spline.h"
#include "spectral/welch.h"
#include "dsp/hr-track.h"
#include "dsp/hrv-diag.h"
#include "dsp/rpeak-refine.h"
#include "dsp/ecg-sqi.h"
#include <memory>
#include <climits>
#include <utility>
#include "fftw/fftwrap.h"

#include "eval.h"
#include "helper/helper.h"
#include "helper/logger.h"
#include "db/db.h"

#include <iomanip>
#include <cmath>
#include <map>

extern writer_t writer;

extern logger_t logger;

namespace
{

struct rpeak_candidate_score_t
{
  int n_valid_rr;
  double frac_valid_rr;
  double rr_robust_var;
  int removed_lockout;
  double mean_anchor_abs;
  double mean_dom;
};

rpeaks_t make_candidate_peaks( const std::vector<int> & locs ,
			       const std::vector<uint64_t> * tp ,
			       const std::vector<double> & bpf ,
			       int * removed_lockout )
{
  rpeaks_t peaks;
  const int n = locs.size();
  peaks.R_t.resize( n );
  peaks.R_i.resize( n );

  for (int i=0; i<n; i++)
    {
      peaks.R_t[i] = (*tp)[ locs[i] ];
      peaks.R_i[i] = locs[i];
    }

  const int removed = peaks.lockout( 0.3 , bpf );
  peaks.npks = peaks.R_t.size();
  if ( removed_lockout != NULL ) *removed_lockout = removed;
  return peaks;
}

rpeak_candidate_score_t score_candidate_peaks( const rpeaks_t & peaks ,
					       const std::vector<double> & bpf ,
					       const std::map<int,double> & dom_by_index ,
					       double rr_lwr ,
					       double rr_upr ,
					       int removed_lockout )
{
  rpeak_candidate_score_t score;
  score.n_valid_rr = 0;
  score.frac_valid_rr = 0;
  score.rr_robust_var = 1e12;
  score.removed_lockout = removed_lockout;
  score.mean_anchor_abs = 0;
  score.mean_dom = 0;

  const int np = peaks.R_t.size();
  if ( np == 0 ) return score;

  for (int i=0; i<np; i++)
    {
      score.mean_anchor_abs += std::abs( bpf[ peaks.R_i[i] ] );
      std::map<int,double>::const_iterator dd = dom_by_index.find( peaks.R_i[i] );
      if ( dd != dom_by_index.end() ) score.mean_dom += dd->second;
    }
  score.mean_anchor_abs /= (double)np;
  score.mean_dom /= (double)np;

  std::vector<double> valid_rr;
  for (int i=1; i<np; i++)
    {
      const double rr = globals::tp_duration * ( peaks.R_t[i] - peaks.R_t[i-1] );
      if ( rr >= rr_lwr && rr <= rr_upr ) valid_rr.push_back( rr );
    }

  score.n_valid_rr = valid_rr.size();
  if ( np > 1 ) score.frac_valid_rr = score.n_valid_rr / (double)( np - 1 );
  if ( valid_rr.size() >= 2 ) score.rr_robust_var = MiscMath::sdev_robust( valid_rr );

  return score;
}

bool better_candidate_score( const rpeak_candidate_score_t & lhs ,
			     const rpeak_candidate_score_t & rhs )
{
  if ( lhs.n_valid_rr != rhs.n_valid_rr ) return lhs.n_valid_rr > rhs.n_valid_rr;

  const double frac_eps = 1e-6;
  if ( std::abs( lhs.frac_valid_rr - rhs.frac_valid_rr ) > frac_eps )
    return lhs.frac_valid_rr > rhs.frac_valid_rr;

  const double rr_eps = 1e-6;
  if ( std::abs( lhs.rr_robust_var - rhs.rr_robust_var ) > rr_eps )
    return lhs.rr_robust_var < rhs.rr_robust_var;

  if ( lhs.removed_lockout != rhs.removed_lockout )
    return lhs.removed_lockout < rhs.removed_lockout;

  const double dom_eps = 1e-6;
  if ( std::abs( lhs.mean_dom - rhs.mean_dom ) > dom_eps )
    return lhs.mean_dom > rhs.mean_dom;

  return lhs.mean_anchor_abs >= rhs.mean_anchor_abs;
}

}

// assumes broad range of 'normal' sleeping heart beat is 40-100 

std::vector<uint64_t> rpeaks_t::beats( interval_t & interval ) const
{  
  std::vector<uint64_t> ret;
  for (int i=0;i<R_t.size();i++)
    {
      if ( R_t[i] > interval.stop ) break;
      if ( R_t[i] >= interval.start ) ret.push_back( R_t[i] );
    }
  return ret;
}

double rpeaks_t::bpm( interval_t & interval , double lwr , double upr ) 
{
  
  std::set<int> trk;
  double b = 0;
  double s = interval.duration() * globals::tp_duration ;
  for (int i=0;i<R_t.size();i++)
    {
      if ( R_t[i] > interval.stop ) break;
      if ( R_t[i] >= interval.start ) { trk.insert(i); ++b; }      
    }  


  double ret = (b/s)*60.0;
  
  // zero-out bad epochs
  
  if ( lwr != 0 )
    {
      if ( ret < lwr || ret > upr )
	{
	  std::vector<uint64_t> c;
	  std::vector<uint64_t> ci;
	  for (int i=0;i<R_t.size();i++)
	    if ( trk.find( i ) == trk.end() ) 
	      {
		c.push_back( R_t[i] );
		ci.push_back( R_i[i] );
	      }
	  R_t = c;
	  R_i = ci;
	  
	}
    }

  // return BPM
  return ret;

}

int rpeaks_t::clean( double mn , double mx ) 
{
  
  uint64_t tpmin = mn * globals::tp_1sec;
  uint64_t tpmax = mx * globals::tp_1sec;

  if ( R_t.size() < 2 ) return 0;

  std::set<int> trk;

  const int n = R_t.size()-1;

  for (int i=1;i<n;i++)
    {
      double t12 = ( R_t[i] - R_t[i-1] ) * globals::tp_duration;
      double t23 = ( R_t[i+1] - R_t[i] ) * globals::tp_duration;
      
      if ( t12 < mn )
	{
	  trk.insert(i-1);
	  trk.insert(i);	  
	}
      
      if ( t23 < mn )
	{
	  trk.insert(i);
	  trk.insert(i+1);	  
	}
      
      // isolated beat ; just remove middle one
      if ( t12 > mx && t23 > mx )
	{
	  trk.insert(i);	  
	}
      
    }
  
  if ( trk.size() )
    {
      std::vector<uint64_t> c;
      std::vector<uint64_t> ci;
      for (int i=0; i<R_t.size(); i++)
	if ( trk.find(i) == trk.end() ) 
	  {
	    c.push_back( R_t[i] );
	    ci.push_back( R_i[i] );
	  }
      R_t = c;
      R_i = ci;
    }
  
  // report number of removed beats
  //  std::cout << "DET removed beats = " << trk.size() << "\n";
  return trk.size();
}

int rpeaks_t::lockout( double mn , const std::vector<double> & score )
{
  if ( R_t.size() < 2 ) return 0;

  const uint64_t tpmin = mn * globals::tp_1sec;
  const bool has_indices = R_i.size() == R_t.size() && score.size() != 0;

  std::vector<uint64_t> kept_t;
  std::vector<uint64_t> kept_i;

  kept_t.reserve( R_t.size() );
  if ( has_indices ) kept_i.reserve( R_i.size() );

  int removed = 0;
  int start = 0;
  while ( start < R_t.size() )
    {
      int stop = start + 1;
      while ( stop < R_t.size() && R_t[ stop ] - R_t[ start ] < tpmin ) ++stop;

      int best = start;
      if ( has_indices )
        {
          double best_score = std::abs( score[ R_i[ start ] ] );
          for (int i=start+1; i<stop; i++)
            {
              double candidate_score = std::abs( score[ R_i[i] ] );
              if ( candidate_score >= best_score )
                {
                  best = i;
                  best_score = candidate_score;
                }
            }
        }

      kept_t.push_back( R_t[ best ] );
      if ( has_indices ) kept_i.push_back( R_i[ best ] );
      removed += stop - start - 1;
      start = stop;
    }

  R_t = kept_t;
  if ( has_indices ) R_i = kept_i;
  npks = R_t.size();

  return removed;
}

	 

void dsptools::ecgsuppression( edf_t & edf , param_t & param )
{
 
  // do not update signal (but remove epochs w/out ECG)
  // i.e. this is just for methods comparisons, in practice
  
  bool nosuppression = param.has( "no-suppress" ) ;
  
  // EEG channels (to be modified)
  std::string signal_label = param.requires( "sig" );
  signal_list_t signals = edf.header.signal_list( signal_label );    
  const int ns = signals.size();
  
  // if not specified, SR is set to the first channel
  int sr = param.has( "sr" ) ? param.requires_int( "sr" ) : 0 ;
  if ( sr == 0 ) sr = edf.header.sampling_freq( signals(0) ) ;
  
  logger << " setting SR to " << sr << "\n";
  

  // default is to leave EEG in ECG-bad epochs 'as is'
  const bool mask_bad_epochs = param.has( "mask-bad-epochs" );
  
  //
  // ECG channel
  //

  std::string ecg_label = param.requires("ecg");

  int ecg_n = edf.header.signal( ecg_label );

  if ( ecg_n == -1 ) 
    {
      logger << "could not find ECG (label " << ecg_label << "), skipping ECG suppression\n";
      return;
    }

  //
  // check SR for each channel
  //
  
  for (int s=0;s<ns;s++)
    {
      if ( edf.header.is_annotation_channel( signals(s) ) ) continue;

      if ( edf.header.sampling_freq( signals(s) ) != sr ) 
	resample_channel( edf, signals(s) , sr );

    }

  // and for ECG...
  if ( edf.header.sampling_freq( ecg_n ) != sr ) 
    resample_channel( edf, ecg_n , sr );
  
  
  //
  // pull entire trace (assumes continuous/contiguous data)
  //
  
  interval_t interval = edf.timeline.wholetrace();
  
  
  //
  // ECG
  //
  
  slice_t slice1( edf , ecg_n , interval );    
  const std::vector<double> * ecg = slice1.pdata();
  const std::vector<uint64_t> * tp = slice1.ptimepoints();  

  //  logger << "  pulled " << tp->size() << " samples\n";

  //
  // find ECG peaks
  //
  
  rpeaks_t peaks = mpeakdetect( edf , ecg , tp , sr );

  logger << "  detected R peaks\n";

  //
  // clean beats
  //
  
  int removed = peaks.clean( 0.3 , 2 );  

  //  logger << "  removed " << removed << " bad beats\n";
  
  
  //
  // find bad ECG epochs (i.e. calculate implied HR)
  //
  
  int ne = edf.timeline.set_epoch( 30 , 30 );
  
  std::vector<double> epoch_bpm;
  std::map<int,double> epoch2bpm;
  
  int removed_epochs = 0;
  while ( 1 ) 
    {
      
      int epoch = edf.timeline.next_epoch();      
      
      if ( epoch == -1 ) break;
      
      interval_t interval = edf.timeline.epoch( epoch );
      
      double bpm = peaks.bpm( interval , 40 , 100 );

      epoch2bpm[ epoch ] = bpm;

      if ( bpm > 40 && bpm < 100 ) 
	epoch_bpm.push_back( bpm );
      else 
	{
	  
	  // mask that epoch?
	  if ( mask_bad_epochs ) 
	    edf.timeline.set_epoch_mask( epoch );
	  else
	    {
	      // else, just remove all R peaks from that epoch, i.e. so no correction is made
	      
	    }
	  ++removed_epochs;
	}
      
      
            
    }


  //
  // Also remove outliers (note, above, we exclude non-biological values <40, >100 from calculations)
  //
  
  double mean_bpm = MiscMath::mean( epoch_bpm );
  double sd_bpm = MiscMath::sdev( epoch_bpm , mean_bpm );

  double lwr95 = mean_bpm - 2 * sd_bpm;
  double upr95 = mean_bpm + 2 * sd_bpm;
  
  writer.value( "BPM" , mean_bpm );
  writer.value( "BPM_L95" , lwr95 );
  writer.value( "BPM_U95" , upr95 );
  
  //
  // Output for each epoch
  //

  for (int epoch=0; epoch<ne; epoch++)
    {
      
      if ( epoch2bpm[ epoch ] < lwr95 || epoch2bpm[ epoch ] > upr95 ) 
	{
	  if ( ! edf.timeline.masked( epoch ) ) ++removed_epochs;
	  edf.timeline.set_epoch_mask( epoch );
	}
      
      writer.epoch( edf.timeline.display_epoch( epoch ) );
      writer.value( "BPM" , epoch2bpm[ epoch ] );
      writer.value( "BPM_MASK" , edf.timeline.masked( epoch ) ? 1 : 0  );
      
    }
  writer.unepoch();
  writer.value( "BPM_N_REMOVED" , removed_epochs );
  writer.value( "BPM_PCT_REMOVED" , removed_epochs/(double)ne );


  //
  // process each signal
  //

  for (int s = 0 ; s < ns ; s++ )
    {

      // skip annotations channels
      if ( edf.header.is_annotation_channel( signals(s) ) ) continue;

      // skip ECG if that is included
      if ( signals.label(s) == ecg_label ) continue;

      //
      // Output stratified by signal
      //

      writer.level( signals.label(s) , globals::signal_strat );
      
      // get average waverform/adjust EEG
      slice_t slice( edf , signals(s) , interval );    
      std::vector<double> * sig  = slice.nonconst_pdata();
      
      if ( ecg->size() != sig->size() ) 
	Helper::halt( "internal error, signals different length in coherence()");


      //
      // Mean centre signal first
      //
      
      MiscMath::centre( sig );
      
      
      //
      // Build up average profile around peak
      //
      
      const int npeaks = peaks.R_t.size();
      
      // i.e. averaged signal is only up to 2.0 seconds max
      const int mxdur = 2 * sr; 
      const int pnts_200ms = 0.2 * sr;
      
      // matrix is R/C time-points/beats
      // i.e. so we will average for each time-point, over all beats
      
      std::vector<std::vector<double> > mat( mxdur );
      for (int i=0;i<npeaks-1;i++)
	{
	  uint64_t p = peaks.R_i[i];
	  if ( p < pnts_200ms ) continue;	  
	  uint64_t p1 = p - pnts_200ms;
	  uint64_t p2 = peaks.R_i[i+1] - pnts_200ms;
	  
	  // ensure no larger than 2 seconds
	  if ( p2 - p1 >= mxdur ) p2 = p1 + mxdur - 1;	  
	  int c = 0;
	  for (int j=p1;j<=p2;j++) 
	    mat[c++].push_back( (*sig)[j] );	    
	  
	}
      
           
      
      //
      // Get average artifact matrix (i.e. in EEG signals) 
      //
      
      std::vector<double> art( mat.size() , 0 );
      
      double art_rms = 0;

      for (int i=0;i<mat.size();i++)
	{
	  
	  double denom = mat[i].size() / (double)npeaks;
	  
	  double m = MiscMath::mean( mat[i] );
	  
	  art[i] = m * denom;
	  
	  //
	  // Output correction matrix
	  //

	  writer.level( i , "SP" );
	  writer.value( "ART" , art[i] );

	  art_rms += art[i] * art[i];
	  
	}

      writer.unlevel( "SP" );

      // RMS of mean artifact signature, i.e. a simple index
      // of the extent of cardiac contamination

      art_rms /= (double)mat.size();
      art_rms = sqrt( art_rms );
      writer.value( "ART_RMS" , art_rms );

      
    
      // 
      // Subtract out around peaks (will leave non-peaks untouced, but 
      // really aberrant epochs should have been masked out anyway)
      //

      std::vector<double> nsig = *sig;

      for (int i=0;i<npeaks-1;i++)
	{
	  uint64_t p = peaks.R_i[i];
	  if ( p < pnts_200ms ) continue;	  
	  uint64_t p1 = p - pnts_200ms;
	  uint64_t p2 = peaks.R_i[i+1] - pnts_200ms;

	  // ensure no larger than 2 seconds
	  if ( p2 - p1 >= mxdur ) p2 = p1 + mxdur - 1;	  
	  int c = 0;
	  for (int j=p1;j<=p2;j++) 
	    nsig[j] -= art[c++];
	}
      
      //
      // Put EEG signal back
      //

      if ( ! nosuppression )
	{
	  logger << " updating ECG-corrected signal " << signals.label(s) << "\n";
	  edf.update_signal( signals(s) , &nsig );      
	}


      //
      // Next signal
      //

    }
  
  writer.unlevel( globals::signal_strat );
  
}



rpeaks_t dsptools::mpeakdetect2( const std::vector<double> * d ,
				 const std::vector<uint64_t> * tp ,
				 int Fs ,
				 const rpeak_opt_t & opt ,
				 std::vector<double> * qrs_amplitudes ,
				 std::vector<double> * filtered_trace )
{
  
  const int n = d->size();
  
  if ( tp->size() != n )
    Helper::halt("error in mpeakdetect2");
  
  rpeaks_t peaks;
  
  // bandpass 5 - 15 Hz
  std::vector<double> ripple( 1, opt.ripple ); // 40dB
  std::vector<double> tw( 1, opt.tw ); // transition width...can flex  
  std::vector<double> bpf = dsptools::apply_fir( *d , Fs , fir_t::BAND_PASS ,
						 1, // Kaiser window
						 ripple , tw , // ripple, TW
						 opt.flwr , opt.fupr , // f1, f2
						 0 , fir_t::HAMMING , true ) ; // use FFT
  
  // t0    t1     t2     ...
  // X0    X1     X2     ...
  // .     d1-d0  d2-d1  ...

  // differentiate and sqr data
  std::vector<double> sq( n );
  sq[0] = 0;
  for (int i=1;i<n;i++) 
    sq[i] = ( bpf[i] - bpf[i-1] ) * ( bpf[i] - bpf[i-1] );

  // moving window integration:
  //  default to 7 points, higher for higher SRs
  const int ds = Fs > 256 ? 7 * Fs / (double)256  : 7 ; 
  std::vector<double> ss( n , 0 );
  for (int i=0; i<n; i++)
    for (int j=0; j < ( ds > i ? i : ds ) ; j++ )
      ss[i] += sq[i-j];
  
  // median filter size 9
  ss = MiscMath::median_filter( ss , opt.median_filter_window );
  
  std::vector<interval_t> regions;

  const bool only_positives = true;
  
  std::vector<int> pks = MiscMath::smoothedZ( ss ,
					      Fs * opt.lag_sec,
					      opt.th,
					      opt.influence,
					      Fs * opt.mindur_sec,
					      opt.max,
					      opt.th2,
					      Fs * opt.mindur2_sec,
					      only_positives,
					      &regions);  

  // within each region, look to the local QRS window to get min/max
  std::vector<int> maxloc, minloc;
  std::vector<double> maxval, minval;
  
  const int npks = regions.size();
  const int eval_half_window = opt.eval_window_sec * Fs;
  
  // get extrema within a tightened local search window to avoid T-wave contamination
  for (int i=0;i<regions.size();i++)
    {

      int p1 = regions[i].start;
      int p2 = regions[i].stop - 1 ; // --> to closed [p1,p2]
      if ( p2 < p1 ) p2 = p1;

      // centre on the dominant BPF amplitude peak rather than the geometric
      // midpoint or the energy peak.  The 5-20 Hz bandpass attenuates T-waves
      // (mostly <5 Hz) so the largest |bpf| within the region is reliably the
      // QRS feature (R-peak or inverted trough), giving correct placement for
      // both symmetric and asymmetric waveforms without a leftward bias.
      int pc = p1;
      for (int j = p1+1; j <= p2; j++)
        if ( std::abs(bpf[j]) > std::abs(bpf[pc]) ) pc = j;
      int q1 = pc - eval_half_window;
      int q2 = pc + eval_half_window;
      if ( q1 < p1 ) q1 = p1;
      if ( q2 > p2 ) q2 = p2;
      if ( q2 < q1 ) { q1 = p1; q2 = p2; }
      
      double mx = bpf[q1];
      int mxi = q1;

      double mn = bpf[q1];
      int mni = q1;
      
      for (int j=q1+1;j<=q2;j++) 
	{
	  
	  if ( bpf[j] > mx ) 
	    {
	      mx = bpf[j];
	      mxi = j;
	    }
	  
	  if ( bpf[j] < mn ) 
	    {
	      mn = bpf[j];
	      mni = j;
	    }
	}
      
      maxloc.push_back( mxi );
      maxval.push_back( mx );
      
      minloc.push_back( mni );
	      minval.push_back( mn );
	    }

  std::vector<int> posloc = maxloc;
  std::vector<int> negloc = minloc;

  std::map<int,double> pos_dom_by_index;
  std::map<int,double> neg_dom_by_index;

  int order_neg = 0;
  int dom_neg = 0;
  int dom_confident = 0;

  for (int i=0; i<npks; i++)
    {
      if ( minloc[i] < maxloc[i] ) ++order_neg;

      const double apos = std::abs( maxval[i] );
      const double aneg = std::abs( minval[i] );
      const double denom = apos + aneg + 1e-12;
      const double dom = ( apos - aneg ) / denom;

      pos_dom_by_index[ maxloc[i] ] = dom;
      neg_dom_by_index[ minloc[i] ] = -dom;

      if ( std::abs( dom ) >= opt.polarity_margin )
        {
          ++dom_confident;
          if ( dom < 0 ) ++dom_neg;
        }
    }

  const double order_inv = npks ? order_neg / (double)npks : 0.5;
  const double p_inverted = dom_confident ? dom_neg / (double)dom_confident : order_inv;
  const double polarity_conf =
    npks ? ( dom_confident / (double)npks ) * ( 2.0 * std::abs( p_inverted - 0.5 ) ) : 0.0;

  int pos_removed = 0 , neg_removed = 0;
  rpeaks_t pos_peaks = make_candidate_peaks( posloc , tp , bpf , &pos_removed );
  rpeaks_t neg_peaks = make_candidate_peaks( negloc , tp , bpf , &neg_removed );

  rpeak_candidate_score_t pos_score =
    score_candidate_peaks( pos_peaks , bpf , pos_dom_by_index ,
                           opt.rr_eval_lwr , opt.rr_eval_upr , pos_removed );
  rpeak_candidate_score_t neg_score =
    score_candidate_peaks( neg_peaks , bpf , neg_dom_by_index ,
                           opt.rr_eval_lwr , opt.rr_eval_upr , neg_removed );

  const bool neg_is_better = better_candidate_score( neg_score , pos_score );

  // When amplitude evidence is confident, trust it over RR-based scoring.
  // RR regularity can be fooled by Q-wave positions (similar inter-beat
  // spacing to true R-peaks) and never reaches the mean_dom tiebreaker.
  // Only fall back to RR scoring when polarity_conf is low.
  const bool amp_inverted = p_inverted > 0.5;
  const bool choose_inverted = opt.force_polarity ? opt.force_inverted
                             : ( polarity_conf >= opt.polarity_conf_threshold ? amp_inverted
                                                                              : neg_is_better );
  peaks = choose_inverted ? neg_peaks : pos_peaks;

  //
  // Optional post-detection checks (off by default; see dsp/rpeak-refine.h)
  //

  if ( opt.narrow_max > 0 || opt.twave_slope > 0 )
    {
      const rpeak_refine_stats_t rs = rpeak_refine( peaks , *d , bpf , Fs , opt );
      logger << "  R-peak checks: dropped " << rs.n_narrow << " narrow spikes"
	     << ( opt.narrow_max > 0 ? "" : " (rp-narrow off)" )
	     << ", " << rs.n_twave << " T-waves"
	     << ( opt.twave_slope > 0 ? "" : " (rp-twave off)" ) << "\n";
    }
  
  //
  // Output
  //

  peaks.npks = peaks.R_t.size();
  peaks.p_inverted = p_inverted;
  peaks.p_order_inverted = order_inv;
  peaks.polarity_conf = polarity_conf;
  peaks.inverted = choose_inverted;

  // SQI uses the detector band-pass magnitude at the final retained peaks.
  if ( qrs_amplitudes != NULL )
    {
      qrs_amplitudes->resize( peaks.R_i.size() );
      for ( size_t i = 0 ; i < peaks.R_i.size() ; ++i )
	(*qrs_amplitudes)[i] = std::fabs( bpf[ peaks.R_i[i] ] );
    }

  if ( filtered_trace != NULL ) *filtered_trace = std::move( bpf );

  if ( ! opt.force_polarity && npks && polarity_conf < 0.25 )
    logger << "  warning: ECG polarity ambiguous (P_INV=" << p_inverted
           << ", ORDER_INV=" << order_inv
           << ", POLARITY_CONF=" << polarity_conf << ")\n";
    
  return peaks;

  
}



rpeaks_t dsptools::mpeakdetect( const edf_t & edf , 
				const std::vector<double> * d , 
				const std::vector<uint64_t> * tp , 				
				int Fs , 
				const std::vector<double> * eeg , 
				bool * force )
{
  
  const int n = d->size();

  if ( tp->size() != n ) Helper::halt("error in mpeakdetect");

  rpeaks_t peaks;
  
  // mean-center ECG
  std::vector<double> x = MiscMath::centre( *d );
  
  // band-pass filter: 0.5-40Hz 

  logger << "  filtering ECG...\n";
  std::vector<double> ripple( 1, 0.01 ); // 40dB
  std::vector<double> tw( 1, 2 ); // transition width...can flex  
  std::vector<double> bpf = dsptools::apply_fir( x , Fs , fir_t::BAND_PASS ,
						 1, // Kaiser window
						 ripple , tw , // ripple, TW
						 0.5 , 40 ) ;  // f1, f2

  
  // differentiate and sqr data
  std::vector<double> sq( n - 1 );
  for (int i=0;i<n-1;i++) 
    sq[i] = ( bpf[i+1] - bpf[i] ) * ( bpf[i+1] - bpf[i] );
  
  // integrate over 7 points (i.e. sum) - but expanded for higher SRs  
  const int ds = Fs > 256 ? 7 * Fs / (double)256  : 7 ; 
  
  std::vector<double> ss( n - 1 , 0 );
  for (int i=0; i < n-1; i++)
    for (int j = 0 ; j < ds ; j++ )
      if ( i-j >= 0 ) ss[i] += sq[i-j];
  
  // median filter, window size of 10
  std::vector<double> mf = MiscMath::median_filter( ss , 10 );
  
  // remove filter delay
  int delay = ceil( ds / 2.0 );
  
  // i.e. skip first 'delay-1' elements
  std::vector<double> mdfint;
  for (int i=delay-1;i<ss.size();i++)
    mdfint.push_back( ss[i] );
  
  //  std::cout << " delay = " << delay << " " << mdfint.size() << " " << tp->size() << "\n";

  
  //
  // segment search 'sq'
  //
  
  int len = mdfint.size();
  
  // avoid issues, calculate max within each 30s EPOCH, taking median max value
  // over epochs
  int e30 = Fs * 30;

  // note, as we dropped some samples, need to ensure we count all
  // thus e <= ne below
  int ne = len / e30;
  
  std::vector<double> maxvals;
  for (int e = 0; e <= ne ; e++)
    {
      int s1 = e * e30;
      int s2 = s1 + e30 - 1 ;
      double max_h = 0;
      for (int i = s1; i <= s2 ; i++ ) { 
	if ( i < len ) 
	  if ( mdfint[i] > max_h ) max_h = mdfint[i];
      }
      maxvals.push_back( max_h );
    }

  double max_h = median_destroy( &maxvals[0] , maxvals.size() );
  double thresh = 0.2;  
  double th = max_h * thresh;

  // get segments
  std::vector<int> left;
  std::vector<int> right;
  bool inregion = false;
  for (int i=0;i<mdfint.size();i++)
    {
      const bool pk = mdfint[i] > th ;
      if ( pk && ! inregion ) left.push_back(i);
      if ( inregion && !pk ) right.push_back(i);
      inregion = pk;
    }
  if ( inregion ) right.push_back( mdfint.size()-1 );

  std::vector<int> maxloc, minloc;
  std::vector<double> maxval, minval;

  // get max point within each segment
  for (int i=0;i<left.size();i++)
    {

      int p1 = left[i];
      int p2 = right[i];
      
      // sanity check on size of region?
      double mx = bpf[p1];
      int mxi = p1;

      double mn = bpf[p1];
      int mni = p1;
      
      for (int j=p1;j<=p2;j++) 
	{

	  if ( bpf[j] > mx ) 
	    {
	      mx = bpf[j];
	      mxi = j;
	    }
	  
	  if ( bpf[j] < mn ) 
	    {
	      mn = bpf[j];
	      mni = j;
	    }
	}
      
      maxloc.push_back( mxi );
      maxval.push_back( mx );

      minloc.push_back( mni );
      minval.push_back( mn );
    }

  // check for lead inversion
  //  --> do minima precede maxima more often than not?
    
  int inv1 = 0;
  for (int i=0;i<minloc.size();i++)
    if ( minloc[ i ] < maxloc[ i ] ) ++inv1;
  const double p_inverted = inv1 / (double)minloc.size();  
  const bool inverted = p_inverted > 0.5 ; 
  
  // Or, swap in user-forced value (option not for general use...)
  //  if ( force != NULL ) inverted = *force;
  
  std::vector<uint64_t> R_t;  
  std::vector<uint64_t> R_i;    

  std::vector<uint64_t> t_R; // mirror... 
  std::vector<uint64_t> i_R; 
  
  for (int i=0;i<maxloc.size();i++)
    {
      uint64_t ht = (*tp)[ inverted ? minloc[i] : maxloc[i] ] ;
      R_t.push_back( ht );
      R_i.push_back( inverted ? minloc[i] : maxloc[i] );

      uint64_t th = (*tp)[ inverted ? maxloc[i] : minloc[i] ] ;
      t_R.push_back( th );
      i_R.push_back( inverted ? maxloc[i] : minloc[i] );
      
    }
  

  //
  // take the one with the smallest HRV  (threshold at 2)
  //
  
  // const int nb = R_i.size();
  
  // const uint64_t two_sec = globals::tp_1sec + globals::tp_1sec; 
  // const uint64_t point3_sec = 0.3 * globals::tp_1sec;
  
  // std::vector<double> v1, v2;
  // for (int i=1;i<nb;i++)
  //   {
  //     double i1 = R_t[i] - R_t[i-1];
  //     if ( i1 > point3_sec && i1 < two_sec ) v1.push_back( i1 * globals::tp_duration );

  //     double i2 = t_R[i] - t_R[i-1];
  //     if ( i2 > point3_sec && i2 < two_sec ) v2.push_back( i2 * globals::tp_duration ); 
  //   }
  // double var1 = MiscMath::variance( v1 );
  // double var2 = MiscMath::variance( v2 );

  //
  // Output
  //

  writer.value( "P_INV" , p_inverted );
  writer.value( "ECG_INVERTED" , inverted );

  
  // writer.value( "ECG_VAR1" , var1 );
  // writer.value( "ECG_VAR2" , var2 );
  // writer.value( "ECG_VAR_FLIPPED" , var1 < var2 ? 0 : 1 );
  
  //
  // Based on variance if inter-beat intervals, select the orientation that
  // minimizes this value
  //
  
  if ( p_inverted )
    {
      peaks.R_t = t_R;
      peaks.R_i = i_R;
    }
  else
    {
      peaks.R_t = R_t;
      peaks.R_i = R_i;
    }

  // total time
  double mx = (*tp)[ tp->size() - 1 ];

  peaks.npks = peaks.R_t.size();
  peaks.p_inverted = p_inverted;
  peaks.p_order_inverted = p_inverted;
  peaks.polarity_conf = 2.0 * std::abs( p_inverted - 0.5 );
  peaks.inverted = inverted;
  
  return peaks;
  
}


void dsptools::bpm( edf_t & edf , param_t & param )
{

  std::string ecg_label = param.requires("ecg");
  int ecg_n = edf.header.signal( ecg_label );
  if ( ecg_n == -1 ) 
    {
      logger << "could not find ECG (label " << ecg_label << "), skipping ECG suppression\n";     
      return;
    }


  //
  // Sample rate
  //

  int sr = edf.header.sampling_freq( ecg_n );


  //
  // Pull entire trace 
  //
  
  interval_t interval = edf.timeline.wholetrace();
  
  //
  // ECG
  //
  
  slice_t slice1( edf , ecg_n , interval );    
  const std::vector<double> * ecg = slice1.pdata();
  const std::vector<uint64_t> * tp = slice1.ptimepoints();  

  //
  // find ECG peaks
  //

  rpeaks_t peaks = mpeakdetect( edf , ecg , tp , sr );

  
  //
  // clean beats
  //
  
  int removed = peaks.clean( 0.3 , 2 );  
    
  //
  // find bad ECG epochs w.r.t inferred HR
  //
  
  int ne = edf.timeline.set_epoch( 30 , 30 );
  
  std::vector<double> epoch_bpm;
  std::map<int,double> epoch2bpm;
  
  int removed_epochs = 0;
  while ( 1 ) 
    {
      
      int epoch = edf.timeline.next_epoch();      
      
      if ( epoch == -1 ) break;
      
      interval_t interval = edf.timeline.epoch( epoch );
      
      double bpm = peaks.bpm( interval , 40 , 100 );
      
      epoch2bpm[ epoch ] = bpm;

      if ( bpm > 40 && bpm < 100 ) 
	epoch_bpm.push_back( bpm );
      else 
	{
	  edf.timeline.set_epoch_mask( epoch );
	  ++removed_epochs;
	}
            
    }


  //
  // Remove statistical outliers
  //
  
  double mean_bpm = MiscMath::mean( epoch_bpm );
  double sd_bpm = MiscMath::sdev( epoch_bpm , mean_bpm );

  writer.value( "BPM" , mean_bpm );

  double lwr95 = mean_bpm - 2 * sd_bpm;
  double upr95 = mean_bpm + 2 * sd_bpm;

  writer.value( "BPM_L95" , lwr95 );
  writer.value( "BPM_U95" , upr95 );

  double bpm2 = 0 ; 
  int cnt2 = 0;
  
  for (int epoch=0; epoch<ne; epoch++)
    {
      
      if ( epoch2bpm[ epoch ] < lwr95 || epoch2bpm[ epoch ] > upr95 ) 
	{
	  if ( ! edf.timeline.masked( epoch ) ) ++removed_epochs;
	  edf.timeline.set_epoch_mask( epoch );
	}
      
      bpm2 += epoch2bpm[ epoch ] ;
      ++cnt2;
      
      writer.epoch( edf.timeline.display_epoch( epoch ) );
      writer.value( "BPM_MASK" , edf.timeline.masked( epoch ) ? 1 : 0 );
      writer.value( "BPM" , epoch2bpm[ epoch ] );

    }
  writer.unepoch();

  if ( cnt2 != 0 ) 
    writer.value( "BPM2" , bpm2 / (double)cnt2 );
  
}





//
// HRV metrics (time-domain and frequency domain)
//


struct hrv_opt_t {
  bool freq_domain;
  bool time_domain;
  double rr_lwr;
  double rr_upr;
  int welch_nsamples;

  // for annotations
  edf_t * edf;
  bool annot_stratify;
  bool inst_stratify;
  std::vector<annot_t*> annots;

  // for (cleaned) RR interval annots if non-NULL
  annot_t * annot;
  std::string chlabel;
  
};


void dsptools::hrv( edf_t & edf , param_t & param )
{
    
  //
  // Options
  //

  
  const bool annotate_r = param.has( "add-annot" );
  const bool annotate_rr = param.has( "add-annot-rr" );
  const bool annotate_r_ch = param.has( "add-annot-ch" );
  const bool annotate_rr_ch = param.has( "add-annot-rr-ch" );
  const bool annotate_ch = annotate_r_ch || annotate_rr_ch;
  const bool annotate = annotate_r || annotate_rr || annotate_ch;
  
  std::string alabel = "Rpk";
  std::string alabel_rr = "RRint";
  
  if ( annotate )
    {
      if ( annotate_ch ) {
	alabel = param.empty( "add-annot-ch" ) ? "Rpk" :param.value( "add-annot-ch" ) ;
	alabel_rr = param.empty( "add-annot-rr-ch" ) ? "RRint" :param.value( "add-annot-rr-ch" ) ;
      }
      else { 
	alabel = param.empty( "add-annot" ) ? "Rpk" :param.value( "add-annot" ) ;
	alabel_rr = param.empty( "add-annot-rr" ) ? "RRint" :param.value( "add-annot-rr" ) ;
      }
    }

  
  //
  // R-peak detection options
  //

  rpeak_opt_t ropt;
  
  if ( param.has( "rp-lag" ) ) ropt.lag_sec = param.requires_dbl( "rp-lag" );
  if ( param.has( "rp-infl" ) ) ropt.influence = param.requires_dbl( "rp-infl" );
  if ( param.has( "rp-th" ) ) ropt.th = param.requires_dbl( "rp-th" );
  if ( param.has( "rp-th2" ) ) ropt.th2 = param.requires_dbl( "rp-th2" );
  if ( param.has( "rp-max" ) ) ropt.max = param.requires_dbl( "rp-max" );
  if ( param.has( "rp-dur" ) ) ropt.mindur_sec = param.requires_dbl( "rp-dur" );
  if ( param.has( "rp-dur2" ) ) ropt.mindur2_sec = param.requires_dbl( "rp-dur2" );

  if ( param.has( "rp-ripple" ) ) ropt.ripple = param.requires_dbl( "rp-ripple" );
  if ( param.has( "rp-tw" ) ) ropt.tw = param.requires_dbl( "rp-tw" );
  if ( param.has( "rp-flwr" ) ) ropt.flwr = param.requires_dbl( "rp-flwr" );
  if ( param.has( "rp-fupr" ) ) ropt.fupr = param.requires_dbl( "rp-fupr" );
  if ( param.has( "rp-w" ) ) ropt.median_filter_window = param.requires_dbl( "rp-w" );
  if ( param.has( "rp-eval" ) ) ropt.eval_window_sec = param.requires_dbl( "rp-eval" );
  if ( param.has( "rp-polarity-margin" ) ) ropt.polarity_margin = param.requires_dbl( "rp-polarity-margin" );
  if ( param.has( "rp-rr-lwr" ) ) ropt.rr_eval_lwr = param.requires_dbl( "rp-rr-lwr" );
  if ( param.has( "rp-rr-upr" ) ) ropt.rr_eval_upr = param.requires_dbl( "rp-rr-upr" );
  if ( param.has( "rp-invert" ) ) { ropt.force_polarity = true; ropt.force_inverted = param.yesno( "rp-invert" ); }
  // optional post-detection checks (dsp/rpeak-refine.h); a bare option takes the default value
  if ( param.has( "rp-narrow" ) ) ropt.narrow_max = param.empty( "rp-narrow" ) ? 0.01 : param.requires_dbl( "rp-narrow" );
  if ( param.has( "rp-twave" ) ) ropt.twave_slope = param.empty( "rp-twave" ) ? 0.5 : param.requires_dbl( "rp-twave" );
  if ( param.has( "rp-twave-rr" ) ) ropt.twave_rr = param.requires_dbl( "rp-twave-rr" );
        
  
  //
  // HRV/RR analysis options
  //

  hrv_opt_t opt;

  opt.edf = &edf;
  opt.annot = NULL;
  
  opt.freq_domain = param.has( "freq-domain" ) ? param.yesno( "freq-domain" ) : true ;
  opt.time_domain = param.has( "time-domain" ) ? param.yesno( "time-domain" ) : true ; 
  opt.rr_lwr = param.has( "lwr" ) ? param.requires_dbl( "lwr" ) : 0.3;
  opt.rr_upr = param.has( "upr" ) ? param.requires_dbl( "upr" ) : 2;
  opt.welch_nsamples = param.has( "ns" ) ? param.requires_int( "ns" ) : 512 ;

  //
  // Optional: add a heart-rate track (and bad-region annotation) on the
  // shared derived-track grid (see dsp/hr-track.h). This only reads the
  // detected R-peaks; signals/annotations are added after all channels are
  // processed, so the HRV analyses above and below are unaffected.
  //

  // Development diagnostics: annotate RR and waveform patterns for visual review.
  const bool emit_diag = param.has( "emit-diag" );
  hrv_diag_opt_t dopt;
  if ( emit_diag )
    {
      if ( ! param.empty( "emit-diag" ) ) dopt.prefix = param.value( "emit-diag" );
      dopt.rr_lwr = opt.rr_lwr;
      dopt.rr_upr = opt.rr_upr;
    }

  // ECG signal-quality index (dsp/ecg-sqi.h): whole-trace and per-epoch summaries
  const bool best_lead = param.has( "best-lead" ) ? ( param.empty( "best-lead" ) || param.yesno( "best-lead" ) ) : false;
  // (sqi-annot-dx is a synonym for sqi-annot)
  const bool sqi_annot = param.has( "sqi-annot" )
    || ( param.has( "sqi-annot-dx" ) && ( param.empty( "sqi-annot-dx" ) || param.yesno( "sqi-annot-dx" ) ) );
  const bool do_sqi = best_lead || sqi_annot || ( param.has( "sqi" ) ? ( param.empty( "sqi" ) || param.yesno( "sqi" ) ) : false );
  // annotation names are <prefix>BAD, <prefix>BAD_NOISE, <prefix>IRREG, etc; sqi-annot=ECG_BAD
  // (the older form, giving the full name) is the same as sqi-annot=ECG_
  std::string sqi_prefix = param.has( "sqi-annot" ) && ! param.empty( "sqi-annot" ) ? param.value( "sqi-annot" ) : "ECG_";
  if ( sqi_prefix.size() >= 3 && sqi_prefix.compare( sqi_prefix.size() - 3 , 3 , "BAD" ) == 0 )
    sqi_prefix.erase( sqi_prefix.size() - 3 );
  const std::string sqi_label = sqi_prefix + "BAD";
  ecg_sqi_opt_t qopt;
  if ( param.has( "sqi-snr" ) ) qopt.snr_min = param.requires_dbl( "sqi-snr" );
  if ( param.has( "sqi-shape" ) ) qopt.shape_min = param.requires_dbl( "sqi-shape" );
  qopt.rr_lwr = opt.rr_lwr;
  qopt.rr_upr = opt.rr_upr;
  const double sqi_ok = param.has( "sqi-ok" ) ? param.requires_dbl( "sqi-ok" ) : 0.9;
  if ( ! ( sqi_ok > 0 && sqi_ok <= 1 ) ) Helper::halt( "sqi-ok must be greater than 0 and no more than 1" );
  annot_t * sqi_bad_annot = sqi_annot ? edf.annotations->add( sqi_label ) : NULL;

  // one class per reason that RR time is not clean
  std::vector<std::pair<ecg_sqi_status_t,annot_t*> > sqi_dx_annots;
  annot_t * sqi_not_ecg_annot = sqi_annot ? edf.annotations->add( sqi_label + "_NOT_ECG" ) : NULL;
  if ( sqi_annot )
    {
      sqi_dx_annots.push_back( std::make_pair( SQI_IS_FLAT , edf.annotations->add( sqi_label + "_FLAT" ) ) );
      sqi_dx_annots.push_back( std::make_pair( SQI_IS_CLIP , edf.annotations->add( sqi_label + "_CLIP" ) ) );
      sqi_dx_annots.push_back( std::make_pair( SQI_IS_NOISE , edf.annotations->add( sqi_label + "_NOISE" ) ) );
      sqi_dx_annots.push_back( std::make_pair( SQI_IS_RR , edf.annotations->add( sqi_prefix + "IRREG" ) ) );
    }

  auto write_sqi = [&]( const ecg_sqi_sum_t & q , bool not_ecg ) {
    writer.value( "SQI_DUR" , q.dur );
    writer.value( "SQI_NB" , q.nbeats );
    if ( q.snr >= 0 )
      {
	writer.value( "SQI_SNR" , q.snr );
	writer.value( "SQI_SNR10" , q.snr10 );
      }
    if ( q.wander >= 0 ) writer.value( "SQI_WANDER" , q.wander );
    // SQI_CLEAN + SQI_BAD + SQI_IRREG + SQI_OTHER = 1; if not an ECG, all is bad
    writer.value( "SQI_CLEAN" , not_ecg ? 0 : q.clean );
    writer.value( "SQI_BAD" , not_ecg ? 1 : q.bad() );
    writer.value( "SQI_IRREG" , not_ecg ? 0 : q.lost[ SQI_IS_RR ] );
    writer.value( "SQI_OTHER" , not_ecg ? 0 : q.lost[ SQI_IS_OTHER ] );
    if ( q.shape > -1 ) writer.value( "SQI_SHAPE" , q.shape );
    writer.value( "SQI_DX" , q.dx( sqi_ok , not_ecg ) );
    writer.value( "SQI_BAD_FLAT" , q.lost[ SQI_IS_FLAT ] );
    writer.value( "SQI_BAD_CLIP" , q.lost[ SQI_IS_CLIP ] );
    writer.value( "SQI_BAD_NOISE" , q.lost[ SQI_IS_NOISE ] );
  };

  auto make_sqi = [&]( int slot , const std::vector<double> & ecg , const std::vector<uint64_t> & tp ,
		       int sr , const rpeaks_t & pk , const std::vector<double> & qrs_amplitudes ,
		       const std::vector<double> & filtered ) {
    const double pmin = edf.header.physical_min[ slot ] , pmax = edf.header.physical_max[ slot ];
    const double drange = edf.header.digital_max[ slot ] - edf.header.digital_min[ slot ];
    const double unit = drange > 0 ? ( pmax - pmin ) / drange : 0;
    return std::unique_ptr<ecg_sqi_t>( new ecg_sqi_t( ecg , tp , sr , pk , qrs_amplitudes , pmin , pmax , unit , qopt ,
						       ecg_sqi_t::beat_shapes( filtered , pk , sr , qopt ) ) );
  };

  const bool add_track = param.has( "add" );
  const std::string add_prefix = add_track && ! param.empty( "add" ) ? param.value( "add" ) : "";
  const bool add_cov = param.has( "add-cov" ) ? ( param.empty( "add-cov" ) || param.yesno( "add-cov" ) ) : false;
  const std::string add_bad = param.has( "add-bad" ) ? param.value( "add-bad" ) : "HR_BAD";
  hr_track_opt_t topt;
  track_grid_t tgrid;
  if ( add_track )
    {
      const double add_inc = param.has( "add-inc" ) ? param.requires_dbl( "add-inc" ) : 0.25;
      if ( add_inc <= 0 ) Helper::halt( "HRV add-inc must be positive" );
      // low-pass: by default set per channel from the median heart rate (see
      // hr_track_t::lp_used), capped at the track's Nyquist; add-lp/add-tw override
      topt.lp = param.has( "add-lp" ) ? param.requires_dbl( "add-lp" ) : 0;
      topt.tw = param.has( "add-tw" ) ? param.requires_dbl( "add-tw" ) : 0;
      topt.ripple = 0.01;
      topt.fs_fine = hr_track_t::fine_rate( add_inc );
      if ( topt.fs_fine == 0 ) Helper::halt( "HRV add-inc: no internal sampling rate fits " + Helper::dbl2str( add_inc ) + "s" );
      if ( param.has( "add-tw" ) && ! param.has( "add-lp" ) ) Helper::halt( "HRV add-tw requires add-lp" );
      if ( topt.lp > 0 )
	{
	  const double tw = topt.tw > 0 ? topt.tw : 0.5 * topt.lp;
	  if ( tw >= 2 * topt.lp ) Helper::halt( "HRV add-lp/add-tw: need add-tw < 2 x add-lp" );
	  if ( topt.lp + tw / 2.0 > topt.fs_fine / 2.0 )
	    Helper::halt( "HRV add-lp + add-tw/2 must be below " + Helper::dbl2str( topt.fs_fine / 2.0 ) + " Hz" );
	  if ( topt.lp + tw / 2.0 > 0.5 / add_inc + 1e-9 )
	    logger << "  warning: HRV add-lp + add-tw/2 (" << topt.lp + tw / 2.0
		   << " Hz) is above the track's Nyquist (" << 0.5 / add_inc << " Hz): faster HR changes will alias\n";
	}
      else if ( param.has( "add-lp" ) ) Helper::halt( "HRV add-lp must be positive" );
      topt.rr_lwr = opt.rr_lwr;
      topt.rr_upr = opt.rr_upr;
      // add-rel=lwr,upr : RR / local-median limits (0,0 disables)
      topt.rel_lwr = 0.55; topt.rel_upr = 1.75;
      if ( param.has( "add-rel" ) )
	{
	  std::vector<double> r = param.dblvector( "add-rel" );
	  if ( r.size() != 2 ) Helper::halt( "HRV add-rel expects two values: lwr,upr (e.g. add-rel=0.55,1.75)" );
	  topt.rel_lwr = r[0]; topt.rel_upr = r[1];
	}
      topt.rel_n = param.has( "add-rel-n" ) ? param.requires_int( "add-rel-n" ) : 5;
      topt.max_gap = param.has( "add-max-gap" ) ? param.requires_dbl( "add-max-gap" ) : 5.0;
      topt.guard = param.has( "add-guard" ) ? param.requires_dbl( "add-guard" ) : 2.0;
      topt.cov_win = param.has( "add-cov-win" ) ? param.requires_dbl( "add-cov-win" ) : 10.0;
      if ( topt.cov_win <= 0 ) Helper::halt( "HRV add-cov-win must be positive" );
      topt.min_cov = param.has( "add-min-cov" ) ? param.requires_dbl( "add-min-cov" ) : 0.5;
      const std::string interp = param.has( "add-interp" ) ? param.value( "add-interp" ) : "spline";
      if ( interp != "step" && interp != "spline" ) Helper::halt( "HRV add-interp must be spline or step" );
      topt.interp = interp == "spline" ? INTERP_SPLINE : INTERP_STEP;
      tgrid = track_grid_t::make( edf , (uint64_t)std::llround( add_inc * globals::tp_1sec ) , "HRV" , "add-inc" );
    }
  std::vector<std::string> track_labels;
  std::vector<hr_track_t> tracks;
  
  //
  // Get time-domain HRV values stratified by annot
  //

  opt.annot_stratify = param.has( "annot" );

  opt.inst_stratify = param.has( "by-instance" );
  
  const std::vector<std::string> annot_labels = param.strvector( "annot" );
  for (int a=0; a<annot_labels.size(); a++)
    {
      annot_t * annot = edf.annotations->find( annot_labels[a] );
      if ( annot != NULL ) opt.annots.push_back( annot );
    }
    

  //
  // Pre-processing for annot-stratified analyses
  //  --> a list of all annots/instance pairs (. if not instance)
  //

  std::map<std::pair<std::string,std::string> , std::set<interval_t> > atypes;
  
  if ( opt.annot_stratify )
    {
      // iterate over each annotation
      for (int a=0; a<opt.annots.size(); a++)
	{
	  annot_t * annot = opt.annots[a] ;
	  const std::string label = annot->name;	  
	  // iterate over all events
	  annot_map_t::const_iterator ii = annot->interval_events.begin();
	  while ( ii != annot->interval_events.end() )
	    {
	      const instance_idx_t & idx = ii->first;
	      const std::pair<std::string,std::string> key(  annot->name, opt.inst_stratify ? idx.id : "." );
	      atypes[ key ].insert( idx.interval );		  
	      ++ii;
	    }	  
	}

      // enumerate
      logger << "  stratifying analyses by " << atypes.size() << " annotation types\n";
      std::map<std::pair<std::string,std::string> , std::set<interval_t> >::const_iterator aa = atypes.begin();
      while ( aa != atypes.end() )
	{
	  logger << "   --> " << aa->first.first <<
	    ( opt.inst_stratify ? "/" + aa->first.second : "" ) << " "
		 << " n = " << aa->second.size() << " intervals\n";
	  ++aa;
	}
    }


  //
  // Do by epochs or no?
  //

  const bool by_epoch = edf.timeline.epoched();
  
  const bool epoch_output = by_epoch && param.has( "epoch" );

  if ( param.has( "epoch" ) && ! by_epoch )
    Helper::halt( "data are not epoched yet" );

  
  //
  // ECG signals
  //
  
  const std::string signal_label = param.requires( "sig" );

  const bool NO_ANNOTS = true; 

  signal_list_t signals = edf.header.signal_list( signal_label , NO_ANNOTS );

  const int ns = signals.size();

  if ( ns == 0 ) return ;

  
  //
  // Optional: pick the lead with the most clean RR time (SQI_CLEAN); only it is analysed
  //

  int chosen = -1;
  rpeaks_t chosen_peaks{};
  std::vector<double> qrs_amplitudes;
  std::vector<double> chosen_filtered;
  std::unique_ptr<slice_t> chosen_slice;
  std::unique_ptr<ecg_sqi_t> chosen_sqi;
  ecg_sqi_sum_t chosen_summary;
  if ( best_lead && ns > 1 )
    {
      double best = -1;
      std::vector<double> lead_clean( ns );
      std::vector<double> lead_amplitudes;
      for (int s=0; s<ns; s++)
	{
	  auto sl = std::make_unique<slice_t>( edf , signals(s) , edf.timeline.wholetrace() );
	  const int sr = edf.header.sampling_freq( signals(s) );
	  std::vector<double> filtered;
	  rpeaks_t peaks = mpeakdetect2( sl->pdata() , sl->ptimepoints() , sr , ropt , &lead_amplitudes ,
					 &filtered );
	  auto sqi = make_sqi( signals(s) , *sl->pdata() , *sl->ptimepoints() , sr , peaks , lead_amplitudes , filtered );
	  const ecg_sqi_sum_t q = sqi->summarize( 0 , UINT64_MAX );
	  lead_clean[s] = sqi->not_ecg( q ) ? 0 : q.clean;
	  if ( lead_clean[s] > best )
	    {
	      best = lead_clean[s];
	      chosen = s;
	      chosen_peaks = std::move( peaks );
	      chosen_filtered = std::move( filtered );
	      // SQI keeps a reference to its slice's timepoints.
	      chosen_sqi = std::move( sqi );
	      chosen_slice = std::move( sl );
	      chosen_summary = q;
	    }
	}
      logger << "  best-lead: " << signals.label( chosen ) << " (clean RR time:";
      for (int s=0; s<ns; s++)
	{
	  logger << " " << signals.label(s) << "=" << lead_clean[s];
	  writer.level( signals.label(s) , globals::signal_strat );
	  writer.value( "SQI_LEAD_CLEAN" , lead_clean[s] );
	  writer.value( "SQI_LEAD_SEL" , s == chosen ? 1 : 0 );
	}
      logger << ")\n";
      writer.unlevel( globals::signal_strat );
    }

  //
  // Get each ECG signal
  //

  for (int s=0; s<ns; s++)
    {

      if ( chosen >= 0 && s != chosen ) continue;
      
      writer.level( signals.label(s) , globals::signal_strat );
      
      const int sr = edf.header.sampling_freq( signals(s) );

      // Detect R-peaks once over the full retained trace for this channel.
      // Re-running the detector independently in each epoch creates boundary
      // artifacts because the filter/threshold state resets on every window.
      auto whole_slice = chosen >= 0 ? std::move( chosen_slice )
	: std::make_unique<slice_t>( edf , signals(s) , edf.timeline.wholetrace() );
      const std::vector<double> * whole_ecg = whole_slice->pdata();
      const std::vector<uint64_t> * whole_tp = whole_slice->ptimepoints();
      std::vector<double> filtered = std::move( chosen_filtered );
      const rpeaks_t whole_peaks = chosen >= 0 ? std::move( chosen_peaks )
	: mpeakdetect2( whole_ecg , whole_tp , sr , ropt , do_sqi ? &qrs_amplitudes : NULL ,
			emit_diag || do_sqi ? &filtered : NULL );

      std::unique_ptr<ecg_sqi_t> sqi;
      ecg_sqi_sum_t whole_sqi;
      bool not_ecg = false;
      int sqi_bad_n = 0;
      double sqi_bad_sec = 0 , sqi_bad_pct = 0;
      if ( do_sqi )
	{
	  if ( chosen >= 0 )
	    {
	      sqi = std::move( chosen_sqi );
	      whole_sqi = chosen_summary;
	    }
	  else
	    {
	      sqi = make_sqi( signals(s) , *whole_ecg , *whole_tp , sr , whole_peaks , qrs_amplitudes , filtered );
	      whole_sqi = sqi->summarize( 0 , UINT64_MAX );
	    }
	  const ecg_sqi_sum_t & q = whole_sqi;
	  not_ecg = sqi->not_ecg( q );
	  logger << "  ECG quality (" << signals.label(s) << "): median SNR "
		 << ( q.snr >= 0 ? Helper::dbl2str( q.snr , 1 ) : std::string( "NA (sample rate too low)" ) )
		 << "; time clean " << Helper::dbl2str( not_ecg ? 0 : q.clean , 3 )
		 << ", bad " << Helper::dbl2str( not_ecg ? 1 : q.bad() , 3 )
		 << " (noise " << Helper::dbl2str( q.lost[ SQI_IS_NOISE ] , 3 )
		 << ", clip " << Helper::dbl2str( q.lost[ SQI_IS_CLIP ] , 3 )
		 << ", flat " << Helper::dbl2str( q.lost[ SQI_IS_FLAT ] , 3 )
		 << "), irregular " << Helper::dbl2str( not_ecg ? 0 : q.lost[ SQI_IS_RR ] , 3 )
		 << ", SQI_DX " << q.dx( sqi_ok , not_ecg ) << "\n";
	  if ( not_ecg )
	    logger << "  warning: " << signals.label(s) << " may not be an ECG: detected beats lack a consistent shape (SQI_SHAPE="
		   << Helper::dbl2str( q.shape , 2 ) << ")\n";
	  if ( sqi_bad_annot != NULL )
	    {
	      // if not an ECG, then all of the channel is bad
	      const std::vector<interval_t> bad = not_ecg ? sqi->segments() : sqi->bad();
	      sqi_bad_n = bad.size();
	      for ( const auto & b : bad )
		{
		  sqi_bad_annot->add( "." , b , signals.label(s) );
		  sqi_bad_sec += b.duration_sec();
		}
	      sqi_bad_pct = q.dur > 0 ? 100.0 * sqi_bad_sec / q.dur : 0.0;
	      logger << "   " << sqi_bad_n << " " << sqi_label << " intervals ("
		     << Helper::dbl2str( sqi_bad_sec , 1 ) << " s, "
		     << Helper::dbl2str( sqi_bad_pct , 2 ) << "% of retained time)\n";

	      // reasons that time is not clean, incl. irregular RR (not part of the above)
	      for ( const auto & a : sqi_dx_annots )
		{
		  if ( not_ecg && a.first == SQI_IS_RR ) continue;
		  const std::vector<interval_t> v = sqi->intervals( a.first );
		  for ( const auto & b : v ) a.second->add( "." , b , signals.label(s) );
		  if ( ! v.empty() )
		    logger << "   " << v.size() << " " << a.second->name << " intervals ("
			   << Helper::dbl2str( 100 * q.lost[ a.first ] , 2 ) << "% of retained time)\n";
		}
	      if ( not_ecg )
		for ( const auto & b : bad ) sqi_not_ecg_annot->add( "." , b , signals.label(s) );
	    }
	}

      if ( add_track )
	{
	  track_labels.push_back( signals.label(s) );
	  tracks.push_back( hr_track_t( whole_peaks.R_t , tgrid , topt ) );
	}

      if ( emit_diag )
	hrv_diag_t( edf , signals.label(s) , filtered , *whole_tp , sr , whole_peaks , dopt ).report();

      //
      // Add annotations?
      //

      annot_t * r_annot = NULL;
      annot_t * rr_annot = NULL;
      
      if ( annotate_ch ) {
	if ( annotate_r_ch )
	  r_annot = edf.annotations->add( alabel + "_"  + signals.label(s) );
	if ( annotate_rr_ch )
	  rr_annot = edf.annotations->add( alabel_rr + "_"  + signals.label(s) );
      }
      else if ( annotate ) 
	{
	  if ( annotate_r )
	    r_annot = edf.annotations->add( alabel );
	  if ( annotate_rr )
	    rr_annot = edf.annotations->add( alabel_rr );
	}
      
      //
      // Optionally, track all all rpeaks for second-round annot-stratified
      // analyses
      //

      std::set<uint64_t> tps;
      if ( opt.annot_stratify )
        for (int i=0; i<whole_peaks.R_t.size(); i++)
          tps.insert( whole_peaks.R_t[i] );

      if ( r_annot != NULL )
        {
          const int npeaks = whole_peaks.R_t.size();
          for (int i=0; i<npeaks; i++)
            r_annot->add( "." , interval_t( whole_peaks.R_t[i] , whole_peaks.R_t[i] ) ,
                          signals.label(s) );
        }

      // For RR annotations
      opt.annot = rr_annot;
      opt.chlabel = signals.label(s);
      
      //
      // Iterate over epochs
      //
      
      const int ne = by_epoch ? edf.timeline.first_epoch() : 1 ; 

      std::vector<hrv_res_t> results;
	
      while ( 1 )
	{
	  
	  int epoch = by_epoch ? edf.timeline.next_epoch() : 1 ; 

	  if ( epoch == -1 ) break;

	  interval_t interval = by_epoch ? edf.timeline.epoch( epoch ) : edf.timeline.wholetrace(); 

	  if ( by_epoch ) 
	    writer.epoch( edf.timeline.display_epoch( epoch ) );

	  rpeaks_t peaks;
	  if ( by_epoch )
	    {
	      for (int i=0; i<whole_peaks.R_t.size(); i++)
		{
		  if ( whole_peaks.R_t[i] < interval.start ) continue;
		  if ( whole_peaks.R_t[i] > interval.stop ) break;
		  peaks.R_t.push_back( whole_peaks.R_t[i] );
		  if ( whole_peaks.R_i.size() == whole_peaks.R_t.size() )
		    peaks.R_i.push_back( whole_peaks.R_i[i] );
		}
	      peaks.npks = peaks.R_t.size();
	      peaks.p_inverted = whole_peaks.p_inverted;
	      peaks.p_order_inverted = whole_peaks.p_order_inverted;
	      peaks.polarity_conf = whole_peaks.polarity_conf;
	      peaks.inverted = whole_peaks.inverted;
	    }
	  else
	    peaks = whole_peaks;
	  
	  
	  //
	  // Derive and resample RR intervals
	  //
	  
	  rr_intervals_t rr( peaks , opt );

	  //
	  // Store/report epochwise results
	  //
	  
	  if ( by_epoch )
	    {
	      if ( rr.res.NP > 0 )
		{
		  results.push_back( rr.res );
		  if ( epoch_output )
		    rr.res.write( opt );
		}
	      if ( sqi && epoch_output )
		write_sqi( sqi->summarize( interval.start , interval.stop ) , not_ecg );
	    }
	  else
	    {
	      // write whole-trace results
	      rr.res.write( opt );
	    }
	  
	  
	  //
	  // Next epoch
	  //
	  
	  if ( ! by_epoch ) break;
	  
	}


      //
      // Summarize over epochs
      //
      
      if ( by_epoch )
	{
	  writer.unepoch();

	  if ( results.empty() )
	    {
	      logger << "  warning: no valid epochs for HRV summary\n";
	    }
	  else
	    {
	      hrv_res_t means = hrv_res_t::summarize( results );
	      means.write( opt );
	    }
	}

      // Keep whole-trace SQI and annotation totals with the channel summary.
      if ( sqi )
	write_sqi( whole_sqi , not_ecg );
      if ( sqi_bad_annot != NULL )
	{
	  writer.value( "SQI_BAD_N" , sqi_bad_n );
	  writer.value( "SQI_BAD_SEC" , sqi_bad_sec );
	}

      //
      // Second round : annotation-stratified analyses
      //

      if ( opt.annot_stratify )
	{

	  // 1) we have a list of all annots/intervals here
	  // std::map<std::pair<std::string,std::string> , std::set<interval_t> > atypes;
	  
	  // 2) we've stored all mask-aware rpeaks in tps

	  //  - intersect this with annotation events to make
	  //    new subsetted rpeaks_t objects to pass to
	  //    rr_intervals_t - for time-domain analyses only
	  //    as these will contain gaps
	  //  - we can remove those RR intervals rather than mean
	  //    impute now, if only doing time-domain stuff(?)

	  
	  hrv_opt_t opt2 = opt;
	  opt2.freq_domain = false;
	  opt2.annot = NULL;
	  
	  std::map<std::pair<std::string,std::string> , std::set<interval_t> >::const_iterator aa = atypes.begin();
	  while ( aa != atypes.end() )
	    {
	      // get subset of peaks : i.e. only tps that fall within an interval
	      //   tps        = std::set<uint64_t>
	      //   aa->second = std::set<interval_t>

	      rpeaks_t peaks2 = rpeaks_t::intersect( tps , aa->second );
	      peaks2.p_inverted = whole_peaks.p_inverted;
	      peaks2.p_order_inverted = whole_peaks.p_order_inverted;
	      peaks2.polarity_conf = whole_peaks.polarity_conf;
	      peaks2.inverted = whole_peaks.inverted;

	      //
	      // ~not enough data?
	      //
	      
	      if ( peaks2.R_t.size() < 10 )
		{ ++aa;
		  continue;
		}
	      
	      //
	      // Handle outputs
	      //
	      
	      writer.level( aa->first.first , globals::annot_strat );

	      if ( opt.inst_stratify )
		writer.level( aa->first.second , globals::annot_instance_strat );

	      //
	      // HRV analysis: 
	      //

	      rr_intervals_t rr( peaks2 , opt2 );
	      
	      rr.res.write( opt, true );

	      //
	      // Next annot class
	      //
	      
	      ++aa;
	    }
	  
	  writer.unlevel( globals::annot_strat );

	  if ( opt.inst_stratify )
	    writer.unlevel( globals::annot_instance_strat );
	  
	}

      
      //
      // Next channel
      //
    }

  writer.unlevel( globals::signal_strat );

  //
  // Add heart-rate tracks and bad-region annotations
  //

  if ( add_track )
    {
      annot_t * bad_annot = add_bad == "" || add_bad == "F" ? NULL : edf.annotations->add( add_bad );
      for (size_t k=0; k<tracks.size(); k++)
	{
	  const hr_track_t & t = tracks[k];
	  const std::string lab = add_prefix + track_labels[k] + "_HR";
	  edf.add_signal( lab , -tgrid.spr , t.hr );
	  if ( add_cov )
	    edf.add_signal( add_prefix + track_labels[k] + "_COV" , -tgrid.spr , t.cov , 0 , 1 , 0 , 32767 );
	  if ( bad_annot != NULL )
	    for (const auto & b : t.bad)
	      bad_annot->add( "." , b , track_labels[k] );

	  const int ninv = t.n_rr_range + t.n_rr_rel + t.n_rr_guard;
	  const std::string interp_label = topt.interp == INTERP_SPLINE ? "spline" : "step";
	  logger << "  added " << lab << ( add_cov ? " (and _COV)" : "" ) << " at " << tgrid.rate_hz() << " Hz ("
		 << tgrid.n << " samples, " << interp_label << ")\n"
		 << "   zero-phase low-pass: -6 dB at " << t.lp_used << " Hz, flat to " << t.lp_used - t.tw_used / 2.0
		 << " Hz, stop-band (40 dB) from " << t.lp_used + t.tw_used / 2.0 << " Hz ("
		 << ( topt.lp > 0 ? std::string( "add-lp" )
		      : t.capped ? "capped at the track's Nyquist: breathing-rate (RSA) swings attenuated"
		      : "from median HR " + Helper::dbl2str( t.median_hr , 1 ) + " bpm" )
		 << "); " << t.n_taps << " taps at " << topt.fs_fine << " Hz (" << ( t.n_taps - 1 ) / (double)topt.fs_fine << " s span)\n"
		 << "   " << t.n_beats << " R-peaks (" << t.n_extra << " dropped as extra beats), " << ninv << " of " << t.n_rr << " RR intervals invalid ("
		 << t.n_rr_range << " out of range, " << t.n_rr_rel << " vs local median, " << t.n_rr_guard << " next to long gaps)\n"
		 << "   longest uncovered stretch " << t.longest_gap_sec << "s; "
		 << t.bad_sec << "s flagged" << ( bad_annot != NULL ? " as " + add_bad : "" )
		 << " (" << t.bad.size() << " intervals, " << t.n_bad_samples << " samples with coverage < "
		 << topt.min_cov << " over " << topt.cov_win << " s)\n";
	}
    }

}


rr_intervals_t::rr_intervals_t( const rpeaks_t & pks ,
				const hrv_opt_t & opt )
{

  // given a set of peaks, get RR intervals (in ms units)
  //   RR[i] = R[i+1] - R[i]  
  
  // first, excluding any intervals that are too large or too small and
  // replace w/ the mean of the remaining intervals

  t.clear();
  tp.clear();
  rr.clear();
  
  const int np = pks.R_t.size();

  if ( np < 10 ) return;
  
  for (int i=0; i<np-1; i++)
    {
      const double rr1 = globals::tp_duration * ( pks.R_t[i+1] - pks.R_t[i] );
      if ( rr1 >= opt.rr_lwr && rr1 <= opt.rr_upr ) rr.push_back( rr1 );
    }
  
  const int len_valid = rr.size();
  const double prop_imputed = 1.0 - ( len_valid / (double)(np-1) );

  if ( len_valid < 10 ) 
    {
      logger << "  warning: epoch with <10 NN-intervals detected, skipping\n";
      return;
    }
  
  const double mean_rr = MiscMath::mean( rr );
  
  // go back and make a more continuous time series but putting mean
  //  RR in for unrealistic values i.e. this will reduce HRV
  //  presumably a bit, but should allow for spanning very gaps
  //  (i.e. over minutes)
  
  t.clear();
  rr.clear();
  tp.clear();
  imputed.clear();

  for (int i=1; i<np; i++)
    {
      const double rr1 = globals::tp_duration * ( pks.R_t[i] - pks.R_t[i-1] );
      tp.push_back(  pks.R_t[i] );

      if ( rr1 >= opt.rr_lwr && rr1 <= opt.rr_upr )
	{
	  rr.push_back( 1000.0 * rr1 );
	  t.push_back( i == 1 ? 0 : t[i-2] + rr1 );
	  imputed.push_back( false );
	}
      else
	{
	  rr.push_back( 1000.0 * mean_rr );
	  t.push_back( i == 1 ? 0 : t[i-2] + mean_rr );
	  imputed.push_back( true );
	}
    }

  

  //
  // Add R-R intervals as annotation?  
  //

  if ( opt.annot != NULL )
    {
      for (int i=0; i<np-1; i++)
	opt.annot->add( "." , interval_t( pks.R_t[i], pks.R_t[i+1] ) , opt.chlabel );
    }
  
  //
  // Time-domain stats
  //

  res.NP = res.NP_TOT = pks.npks;
  
  // if not enough points in this epoch
  if ( pks.npks < 10 ) return;   
  
  res.P_INV = pks.p_inverted;
  res.ORDER_INV = pks.p_order_inverted;
  res.POLARITY_CONF = pks.polarity_conf;
  res.INV = pks.inverted;
  
  res.RR = 1000.0 * mean_rr;
  res.HR = 60 / mean_rr;
  res.IMPUTED = prop_imputed;


  if ( opt.freq_domain )
    {
  
      //
      // Cubic spline
      //
      
      // t will now start at 0 and proceed w/out
      // major gaps (in seconds)
      
      tk::spline spline;
      spline.set_points( t, rr );
      
      const int    hrv_sr  = 4;
      
      const double tmax = t[ t.size() - 1 ];    
      const double tinc = 1.0 / (double)hrv_sr;
      
      std::vector<double> rri;
      std::vector<double> ti;
      for (double tt = 0 ; tt <= tmax ; tt += tinc )
	{
	  ti.push_back( tt ); 
	  rri.push_back( spline(tt) );
	}
      
      // resample intervals to create a uniform grid:
      //  cubic spline, 4 Hz  
      //  welch using e.g. 512 sample segment length 
      //  but reduce if segment too short (i.e. not enough RR intervals) 

      const int total_points    = rri.size();  
      const int segment_points  = opt.welch_nsamples > rri.size() ? rri.size() : opt.welch_nsamples ; // segment_sec * sr;
      const int noverlap_points = segment_points / 2 ; // overlap_sec * sr;
      
      const double segment_sec  = segment_points / (double)hrv_sr ; 
      const double overlap_sec  = segment_sec / 2.0 ; 
      
      int noverlap_segments = floor( ( total_points - noverlap_points) 
				     / (double)( segment_points - noverlap_points ) );      
      
      window_function_t window_function = WINDOW_TUKEY50;

      // remove mean
      double rri_mean = MiscMath::mean( rri );
      for (int i=0; i<rri.size(); i++)
	rri[i] -= rri_mean;      
            
      // for (int i=0; i<ti.size(); i++)
      // 	std::cout << "rr" << "\t"
      //  		  << ti[i] << "\t"
      //  		  << rri[i] << "\n";
      
      // Welch
      PWELCH pwelch( rri ,
		     hrv_sr , 
		     segment_sec ,
		     noverlap_segments ,
		     window_function );
      
      bin_t bin( 0 , 0.5 , 1 );
      bin.bin( pwelch.freq , pwelch.psd );
      
      bool bad = false;
      for ( int i = 0 ; i < bin.bfa.size() ; i++ )
	{
	  if ( bin.bspec[i] <= 0 )
	    {
	      bad  = true;		       
	      bin.bspec[i] = 1e-4 ; // set to -40dB as a fudge		   
	    }
	}
      
      // for ( int i = 0 ; i < bin.bfa.size() ; i++ )
      //  	std::cout << "HRV\t"
      //  		  << bin.bfa[i] << "\t" 
      //  		  << bin.bspec[i] << "\t"
      //  		  << 10*log10( bin.bspec[i] ) << "\n";
      
      // 7) Power ratios
      //  ULF	< 0.0033	Uncertain
      
      //  VLF	0.0033–0.04	Circadian/metabolic
      //    rhythms with periods between 25 and 300 secs
      
      //  LF	0.04–0.15	Sympathetic + parasympathetic
      //   rhythms with periods between 7 and 25 s and is affected by breathing from ~3 to 9 bpm
      //   within a 5 min sample, 12–45 complete periods of oscillation
      
      //  HF	0.15–0.4	Parasympathetic (vagal)
      //   breathing from 9 to 24 bpm
      
      //  LF/HF ratio	--	Autonomic balance index
      //   ratio between sympathetic nervous system (SNS) and
      //   parasympathetic nervous system (PNS) activity (under controlled conditions)

      //  Total power:
      //     sum of the energy in the ULF, VLF, LF, and HF bands for 24 h
      //     VLF, LF, and HF bands for short-term recordings


      double vlf = 0 , lf = 0 , hf = 0;
      int n_vlf = 0 , n_lf = 0 , n_hf = 0;
      int lf_peak = 0 , hf_peak = 0;
      double lf_max = 0  , hf_max = 0;

      // uniform freq. but still, just take mean..
      // [ to swap w/ triangulation in any case.]
      std::vector<double> vlf_fd, lf_fd, hf_fd;
      
      for ( int i = 1 ; i < bin.bfa.size() ; i++ )
	{
	  
	  // if ( bin.bfa[i] >= 0.0033 && bin.bfa[i] < 0.04 )
	  //   {
	  //     vlf += bin.bspec[i];
	  //     if ( i != 0 ) 
	  // 	vlf_fd.push_back( bin.bfa[i] - bin.bfa[i-1] );
	  //     ++n_vlf;
	  //   }

	  if ( bin.bfa[i] >= 0.04 && bin.bfa[i] < 0.15 )
	    {
	      lf += bin.bspec[i];
	      ++n_lf;
	      if ( bin.bspec[i] > lf_max ) {
		lf_max = bin.bspec[i];
		lf_peak = i;
	      }
	      lf_fd.push_back( bin.bfa[i] - bin.bfa[i-1] );
	    }
	  else if ( bin.bfa[i] >= 0.15 && bin.bfa[i] < 0.4 )
	    {
	      hf += bin.bspec[i];
	      ++n_hf;
	      if ( bin.bspec[i]	> hf_max ) {
		hf_max = bin.bspec[i];
                hf_peak = i;
	      }
	      hf_fd.push_back( bin.bfa[i] - bin.bfa[i-1] );
	    }	  
	}

      //vlf *= MiscMath::mean( vlf_fd );
      if ( lf_fd.size() > 0 ) 
	lf *= MiscMath::mean( lf_fd );
      if ( hf_fd.size() > 0 ) 
	hf *= MiscMath::mean( hf_fd );


      // store
      res.LF = lf;
      res.LF_N = lf / ( lf + hf );
      res.LF_PK = bin.bfa[ lf_peak ] ;
      res.HF = hf;
      res.HF_N = hf / ( lf + hf );
      res.HF_PK = bin.bfa[ hf_peak ] ;
      res.LF2HF = lf / hf ;
      
    }
   
  // req.
  // Accept range:  300 ms ≤ RR ≤ 2000 ms   (i.e., 30–200 bpm)
  // Some studies are stricter:  400 ms ≤ RR ≤ 1600 ms  (i.e., 37.5–150 bpm)
  // drop these prior to interpolation

  
  //

  // HRV on different time-scales
  // 24 h
  // short-term (~5 min),
  // ultra-short-term (<5 min)

  // NN - 'normal' RR intervals (i.e. as above) 
  //
  // Time domain HRV metrics
  //

  // SDNN: Standard deviation of NN intervals
  // SDANN: Standard deviation of the average NN intervals for each 5 min segment of a 24 h HRV recording
  // SDNNI: Mean of the standard deviations of all the NN intervals for each 5 min segment of a 24 h HRV recording
  // pNN50: Percentage of successive RR intervals that differ by more than 50 ms


  // RMSSD: Root mean square of successive RR interval differences
  //   Reflects Parasympathetic Activity
  //   RMSSD is sensitive to short-term variations in heart rate and is primarily influenced by the parasympathetic nervous system.
  //  Indicator of Recovery and Stress:
  //   Higher RMSSD values generally indicate better recovery and lower stress levels,
  //   while lower values may suggest stress or fatigue.


  const int npks = rr.size();

  // SDNN: SD over non-imputed intervals only
  std::vector<double> nn;
  for (int i=0; i<npks; i++)
    if ( ! imputed[i] ) nn.push_back( rr[i] );

  res.SDNN   = nn.size() > 1 ? MiscMath::sdev( nn ) : 0;
  res.SDNN_R = nn.size() > 1 ? MiscMath::sdev_robust( nn ) : 0;

  // RMSSD / pNN50: successive differences only where both intervals are non-imputed
  res.pNN50 = 0;
  res.RMSSD = 0;
  std::vector<double> diffs;
  for (int i=1; i<npks; i++)
    {
      if ( imputed[i] || imputed[i-1] ) continue;
      const double df = fabs( rr[i] - rr[i-1] );
      if ( df > 50 ) ++res.pNN50;
      res.RMSSD += df*df;
      diffs.push_back( df );
    }

  const int ndiffs = diffs.size();
  if ( ndiffs > 0 )
    {
      res.RMSSD   = sqrt( res.RMSSD / (double)ndiffs );
      res.RMSSD_R = MiscMath::sdev_robust( diffs );
      res.pNN50  /= (double)ndiffs;
    }

    
}


hrv_res_t hrv_res_t::summarize( const std::vector<hrv_res_t> & x )
{
  const int n = x.size();
  hrv_res_t res;
  if ( n == 0 ) return res;

  // Each epoch uses the polarity selected once for the whole channel.
  res.INV = x.front().INV;

  // total NP across epochs (used as weight denominator)
  double total_np = 0;
  for (int i=0; i<n; i++) total_np += x[i].NP;

  for (int i=0; i<n; i++)
    {
      // NP and NP_TOT: simple sum (reported separately)
      res.NP     += x[i].NP;
      res.NP_TOT += x[i].NP_TOT;

      // Numeric metrics are weighted by each epoch's NP.
      const double w = total_np > 0 ? x[i].NP / total_np : 1.0 / (double)n;
      res.IMPUTED      += w * x[i].IMPUTED;
      res.P_INV        += w * x[i].P_INV;
      res.ORDER_INV    += w * x[i].ORDER_INV;
      res.POLARITY_CONF += w * x[i].POLARITY_CONF;
      res.RR           += w * x[i].RR;
      res.HR           += w * x[i].HR;
      res.SDNN         += w * x[i].SDNN;
      res.SDNN_R       += w * x[i].SDNN_R;
      res.RMSSD        += w * x[i].RMSSD;
      res.RMSSD_R      += w * x[i].RMSSD_R;
      res.pNN50        += w * x[i].pNN50;
      res.LF           += w * x[i].LF;
      res.HF           += w * x[i].HF;
      res.LF_PK        += w * x[i].LF_PK;
      res.HF_PK        += w * x[i].HF_PK;
    }

  // NP: report mean peaks per epoch
  res.NP /= (double)n;
  // NP_TOT: keep as total (not divided)

  // derive ratios from averaged components, not by averaging per-epoch ratios
  res.LF_N  = ( res.LF + res.HF ) > 0 ? res.LF / ( res.LF + res.HF ) : 0;
  res.HF_N  = ( res.LF + res.HF ) > 0 ? res.HF / ( res.LF + res.HF ) : 0;
  res.LF2HF = res.HF > 0 ? res.LF / res.HF : 0;


  // **assumes** that all strata have the same # 
  // std::map<std::string,double> strat_RR;
  // std::map<std::string,double> strat_SDNN_R;
  // std::map<std::string,double> strat_RMSSD_R;
  // std::map<std::string,double> strat_pNN50;
  
  return res;
}

  
void hrv_res_t::write( const hrv_opt_t & opt, const bool reduced ) const
{
  // reduced == T for annot-stratifed analyses:
  //   i.e. we'll drop freq. domain and some other metrics
  
  if ( ! reduced ) {  
    writer.value( "IMPUTED" , IMPUTED);
    writer.value( "P_INV" , P_INV);
    writer.value( "ORDER_INV" , ORDER_INV);
    writer.value( "POLARITY_CONF" , POLARITY_CONF);
    writer.value( "INV" , INV);
  }
  
  writer.value( "NP" , NP);

  // only for epoch-summarized view
  if ( NP_TOT > NP ) 
    writer.value( "NP_TOT" , NP_TOT);  

  writer.value( "RR" , RR );
  writer.value( "HR" , HR );

  if ( opt.time_domain ) { 
    writer.value( "SDNN" ,SDNN );
    writer.value( "SDNN_R" ,SDNN_R );
    writer.value( "RMSSD" ,RMSSD );
    writer.value( "RMSSD_R" ,RMSSD_R );
    writer.value( "pNN50" ,pNN50 );
  }
  
  if ( ! reduced )
    {
      if ( opt.freq_domain )
	{
	  writer.value( "LF" ,LF );
	  writer.value( "HF" ,HF );
	  
	  if ( HF + LF > 0 ) { 
	    writer.value( "LF_N" ,LF_N );
	    writer.value( "HF_N" ,HF_N );
	  }
	  
	  if ( LF > 0 ) 
	    writer.value( "LF_PK" ,LF_PK );
	  
	  if ( HF > 0 ) {
	    writer.value( "HF_PK" ,HF_PK );
	    writer.value( "LF2HF" ,LF2HF );
	  }
	}
    }
  
}


rpeaks_t rpeaks_t::intersect( const std::set<uint64_t> & x ,
			      const std::set<interval_t> & y )
{
  rpeaks_t res;
  for (const auto& interval : y) {
    auto it = x.lower_bound(interval.start);  
    while (it != x.end() && *it < interval.stop) {
      res.R_t.push_back( *it );
      ++it;
    }
  }
  res.npks = res.R_t.size();
  res.p_inverted = 0.5;
  res.p_order_inverted = 0.5;
  res.polarity_conf = 0.0;
  res.inverted = false;
  return res;
}

 
