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

#include "dsp/track-grid.h"
#include "spectral/welch.h"
#include "spectral/psd-aperiodic.h"
#include <optional>
#include "edf/edf.h"
#include "param.h"
#include "annot/annot.h"
#include "helper/helper.h"
#include "helper/logger.h"
#include "db/db.h"
#include "fftw/fftwrap.h"
#include "dsp/mse.h"
#include "dynamics/qdynam.h"
#include "fftw/bandaid.h"

extern writer_t writer;
extern logger_t logger;


annot_t * spectral_power( edf_t & edf , 
			  const std::string & signal_label , 
			  param_t & param )
{

  
  // Report full spectrum as well as band power
  const bool show_spectrum = param.has( "spectrum" ) || param.has("epoch-spectrum" );

  // do not report bands
  const bool bands = param.has( "band" ) ? param.yesno( "band" ) : true ; 
  
  // Report dB scale ?
  const bool dB = param.has( "dB" );
  
  // Min required SR to report
  const double min_sr = param.has( "min-sr" ) ? param.requires_dbl( "min-sr" ) : 50 ;

  // Mean center data first? 
  const bool mean_centre_epoch = param.has( "center" ) || param.has( "centre" )
    || param.has( "mean-center" ) || param.has( "mean-centre" );
    
  // detrend signal first?
  const bool remove_linear_trend = param.has( "detrend" );

  if ( mean_centre_epoch && remove_linear_trend )
    Helper::halt( "cannot specify both mean-center and detrend" );

  
  // Spectrum bin width (0 means no binning, default)

  //double bin_width = param.has( "bin" ) ? param.requires_dbl( "bin" ) : 0;
  const double bin_fac = param.has( "fac" ) ? param.requires_int( "fac" ) : 1;

  // Band power per-epoch
  const bool show_epoch = param.has( "epoch" ) || param.has("epoch-spectrum" );
  
  // report variance of PSD across epochs (SD)
  const bool aggregate_psd_sd       = param.has( "sd" );
  const double aggregate_psd_th     = param.has( "th" ) ? param.requires_dbl( "th" ) : 0 ; 
  const bool aggregate_psd_med      = param.has( "median" );

  // get kurtosis of band power (raw - kurt3, or excess kurtosis - kurt )  
  const bool calc_kurt  = param.has( "kurt" ) || param.has( "kurtosis" )
    || param.has( "kurt3" ) || param.has( "kurtosis3" ) ;

  const double kurt_adj = param.has( "kurt3" ) || param.has( "kurtosis3" ) ? +3 : 0 ; 

  // output ratios of band power values
  const bool calc_ratio = param.has( "ratio" );
  if ( calc_ratio && param.empty( "ratio" ) )
    Helper::halt( "cannot have empty ratio arg" );
  // ratio=ALPHA/BETA,THETA/DELTA,...
  const std::string ratios = calc_ratio ? param.value( "ratio" ) : "" ;
  const int ratio_plus1 = param.has( "ratio1" );

  // special EEG-slowing metric
  //    slow / ( slow + delta )  SOF : slow oscillation fraction
  //    delta / alpha            DAR : https://pubmed.ncbi.nlm.nih.gov/26251106/
  //    theta / alpha            TAR : https://www.nature.com/articles/s41598-022-21951-5
  //    theta / beta             TBR : 
  //    (delta + theta) / (alpha + beta)    GSI (global slowing index) , e.g. https://link.springer.com/article/10.1007/s11517-020-02280-z 

  const bool calc_slowing = param.has( "slowing" );
  
  // Characterize dynamics: of all epoch-level stats created, get the H1, H2, H3, linear and exponential trend
  // Hjorth stats just consider all points concatenated
  // trend lines are based on observed E numbers 

  const bool calc_dynamics = param.has( "dynamics" ) || param.has( "dynam" );  
  qdynam_t qd;
  if ( calc_dynamics ) qd.init( edf , param );

    
  // Verbose output: full spectrum per epoch

  const bool show_epoch_spectrum = param.has( "epoch-spectrum" );


  //
  // add new signals
  //  --> prefix_CH_N ... where N = 1,2,3, that correspond to Fs in range                                              
  //  --> note, PSD analysis is always done epochwise, which means that this
  //            should be run w/ small (e.g. 4 sec) epoch size and inc 2,
  //    i.e. then the time-series will be "per-epoch" which means 0.5 Hz SR
  //         for the new channel, etc
  //

  const bool new_sigs = param.has( "add" ) || param.has( "add-spectrum" );
  
  const bool new_sigs_relpow = param.has( "add-relpower" );

  if ( new_sigs_relpow && dB ) 
    Helper::halt( "cannot combine add-relpower and dB" );
  
  const bool new_spec_sigs = param.has( "add-spectrum" );
  
  const std::string new_sig_prefix = ( new_sigs && param.empty("add" ) ) ? "" : param.value( "add" ) ;

  std::set<std::string> new_sigs_skip_bands;
  if ( new_sigs && param.has( "skip-bands" ) )
    new_sigs_skip_bands = param.strset( "skip-bands" );
  
  // some extra requirements if adding a new signal
  //  new channels are emitted once per epoch step, i.e. at 1/inc Hz, with
  //  add_spr samples per EDF record: the record duration must be a whole
  //  multiple of the epoch increment (use RECORD-SIZE beforehand otherwise)
  int add_spr = 0;
  int add_expected = 0, add_obs = 0, add_pad1 = 0, add_pad2 = 0;
  if ( new_sigs )
    {

      if ( edf.timeline.generic_epochs() )
	Helper::halt( "can not have generic epochs with 'add'" );
      
      // note: a (uniform) EPOCH offset is allowed: on a continuous recording it simply
      // shifts all epochs, and the padding below is derived from the actual epoch centres

      // shared derived-track grid (dsp/track-grid.h): continuous recording, and the EDF
      // record duration a whole multiple of the epoch step; sample j at origin + j * inc

      const uint64_t inc_tp = edf.timeline.epoch_increment_tp();
      const track_grid_t grid = track_grid_t::make( edf , inc_tp , "PSD" , "EPOCH inc" );
      add_spr = grid.spr;

      //
      // Alignment: sample j of a new track sits at origin + j * inc. Place each epoch's
      // value at its centre, so epoch k (centre c_k = c_0 + k * inc) becomes sample
      // pad1 + k, where pad1 = ( c_0 - origin ) / inc must be a whole number. Checked in
      // integer timepoints (doubled, so that half-length centres are exact), and up front,
      // before any signal is processed.
      //

      const int ne_total = edf.timeline.num_total_epochs();
      if ( ne_total < 1 )
	Helper::halt( "PSD add requires at least one epoch" );
      if ( edf.timeline.num_epochs() != ne_total )
	Helper::halt( "PSD add requires all epochs to be unmasked (tracks are aligned by epoch position)" );

      const uint64_t origin = grid.origin;
      const uint64_t len_tp = (uint64_t)std::llround( edf.timeline.epoch_len_tp() ); // standard epochs: exact
      const uint64_t start0 = edf.timeline.epoch( 0 ).start;
      if ( start0 < origin )
	Helper::halt( "internal error: PSD add, first epoch starts before the recording" );
      const uint64_t c0x2 = 2 * ( start0 - origin ) + len_tp;   // twice the first centre
      const uint64_t incx2 = 2 * inc_tp;

      if ( c0x2 % incx2 != 0 )
	{
	  // smallest offset >= 0 such that ( offset + len/2 ) is a multiple of inc
	  const uint64_t need_x2 = ( incx2 - ( len_tp % incx2 ) ) % incx2;
	  const std::string suggestion = need_x2 % 2 == 0
	    ? "use EPOCH dur=" + Helper::dbl2str( edf.timeline.epoch_length() ) + " inc=" + Helper::dbl2str( edf.timeline.epoch_inc() )
	      + " offset=" + Helper::dbl2str( ( need_x2 / 2 ) / (double)globals::tp_1sec )
	    : "change the EPOCH dur or inc";
	  Helper::halt( "PSD add: epoch centres (first at " + Helper::dbl2str( ( c0x2 / 2.0 ) / globals::tp_1sec )
			+ "s) do not fall on the 1/inc sample grid (every " + Helper::dbl2str( edf.timeline.epoch_inc() )
			+ "s), so tracks would be misaligned: " + suggestion );
	}

      add_expected = grid.n;
      add_obs = ne_total;
      add_pad1 = c0x2 / incx2;
      add_pad2 = add_expected - add_obs - add_pad1;
      if ( add_pad2 < 0 )
	Helper::halt( "PSD add: " + Helper::int2str( add_obs ) + " epochs starting at sample " + Helper::int2str( add_pad1 )
		      + " do not fit in the " + Helper::int2str( add_expected ) + " samples of the new tracks" );

      logger << "  adding channels at " << 1.0 / edf.timeline.epoch_inc() << " Hz (one sample per "
	     << edf.timeline.epoch_inc() << "s epoch step, " << add_spr << " per EDF record),"
	     << " centred on epochs (" << add_pad1 << " leading, " << add_pad2 << " trailing padded samples)\n";
    }

  
  //
  // for PSD, if adding a new signal (based on EPOCH-level outputs)
  // we cannot have any gaps - i.e. to make life easier with uniform
  // SR of the new signals ;  we can relax this later, but for now
  // the work flow (for infraslow osc. analysis) would be to run
  // round 1 on continuous signal, then epoch (e.g. by stage)
  // then run second FFT; there, the EPOCH'ing will take care of
  // the lengths of segments, if use e.g. EPOCH annot=N2 ... i.e.
  // the epoch size will be extended as appropriate; note: we might want
  // to add an option for weighed average by window /epoch length in that case
  // as those will not all be equal
  //

  
  
  // peak diagnostics
  const bool peak_diagnostics = param.has( "peaks" )
    || param.has( "epoch-peaks" ) || param.has( "peaks-epoch" )
    || param.has( "peaks-verbose") || param.has( "peaks-frq" ) ;
  const int peak_median_filter_n = param.has( "peaks-window" ) ? param.requires_int( "peaks-window" ) : 11 ; 
  const bool verbose_peaks = param.has( "peaks-verbose" );
  const bool peak_per_epoch = param.has( "epoch-peaks" ) || param.has( "peaks-epoch" );
  std::vector<double> peak_range(2); peak_range[0] = 0 ; peak_range[1] = 99999;
  if ( param.has( "peaks-frq" ) ) peak_range = param.dblvector( "peaks-frq" );
  if ( peak_range.size() != 2 || peak_range[0] >= peak_range[1] ) Helper::halt( "expecting peaks-frq=lwr,upr with lwr < upr, but found: " + param.value( "peaks-frq" ) );

  //
  // spectral slope
  //

  const bool spectral_slope = param.has( "slope" );
  const std::vector<double> slope_range = param.dblvector( "slope" );
  const bool spectral_slope_show_epoch = param.has( "epoch-slope" ) || param.has( "slope-epoch" );
 
  if ( spectral_slope )
    {
      if ( slope_range.size() != 2 ||  
	   slope_range[0] >= slope_range[1] ||
	   slope_range[0] <= 0 ||
	   slope_range[1] <= 0 )
	Helper::halt( "expecting slope=lwr,upr with 0 < lwr < upr, but found: " + param.value( "slope" ) );
    }

  // outlier threshold to remove individual PSD points when calculating a single slope
  const double slope_outlier = param.has( "slope-th" ) ? param.requires_dbl( "slope-th" ) : 3 ;

  // threshold to reove epochs when summarizing slopes over all epochs 
  const double slope_th2     = param.has( "slope-th2" ) ? param.requires_dbl( "slope-th2" ) : 3 ;
             
  // truncate spectra
  double min_power = param.has( "min" ) ? param.requires_dbl( "min" ) : 0.5 ;
  double max_power = param.has( "max" ) ? param.requires_dbl( "max" ) : 25 ;

  // check that slope=X,Y or peaks=X,Y does not necessitate and expanded range
  if ( slope_range.size() == 2 ) 
    {
      if ( min_power > slope_range[0] ) min_power = slope_range[0];
      if ( max_power < slope_range[1] ) max_power = slope_range[1];
    }

  if ( param.has( "peaks-frq" ) )
    {
      if ( min_power > peak_range[0] ) min_power = peak_range[0];
      if ( max_power < peak_range[1] ) max_power = peak_range[1];
    }

  // Calculate MSE
  const bool calc_mse = param.has( "mse" ); 

  //
  // cache PSD for other analyses (e.g. PSC, ASYMM)
  //
  
  const bool cache_data = param.has( "cache" );
  
  const std::string cache_name = cache_data ? param.requires( "cache" ) : "" ;
  
  const bool cache_epochs = param.has( "cache-epochs" );
  
  const bool cache_bands = param.has( "cache-bands" ) ? param.yesno( "cache-bands" ) : true ;
  
  const bool cache_spectrum = param.has( "cache-spectra" ) ? param.yesno( "cache-spectra" ) : false ;
  
  if ( ( cache_epochs || cache_epochs || cache_spectrum ) && ! cache_data ) 
    Helper::halt( "must specify cache=name with cache-epochs, cache-bands or cache-spectra" );
  
  cache_t<double> * cache = NULL ; 

  if ( cache_data )
    cache = edf.timeline.cache.find_num( cache_name );

  // i.e. to only make cache values
  const bool suppress_output = param.has( "silent" );
 
	  
  //
  // Alter PWELCH sliding window parameters
  //

  double fft_segment_size = param.has( "segment-sec" ) 
    ? param.requires_dbl( "segment-sec" ) : 4 ;

  // allow both versions for MTM and backwards compatibility
  double fft_segment_overlap = 2;
  if ( param.has( "segment-inc" ) )
    fft_segment_overlap = param.requires_dbl( "segment-inc" );
  else if ( param.has( "segment-overlap" ) )
    fft_segment_overlap = param.requires_dbl( "segment-overlap" ); 


  //
  // If adding a signal, require that we set segment size/inc to equal epoch size/inc
  //

  if ( new_sigs )
    {

      fft_segment_size = edf.timeline.epoch_length();
      fft_segment_overlap = 0;
      logger << "  with 'add', using epoch duration to set segment-sec=" << fft_segment_size << " and forcing segement-inc=0\n";
    }  
  
  
  //
  // Option to average adjacent points in the power spectra (default = T)
  //
  
  const bool average_adj = param.has( "average-adj" ) ;

  
  //
  // Window function
  //
  
  window_function_t window_function = WINDOW_TUKEY50;	   
  if      ( param.has( "no-window" ) ) window_function = WINDOW_NONE;
  else if ( param.has( "hann" ) ) window_function = WINDOW_HANN;
  else if ( param.has( "hamming" ) ) window_function = WINDOW_HAMMING;
  else if ( param.has( "tukey50" ) ) window_function = WINDOW_TUKEY50;

  //
  // Median vs mean to get eppch PSD (i.e. averaging over segments in Welch)
  //

  const bool use_seg_median = param.has( "segment-median" );

  //
  // Return intra-segment CVs and associated stats
  //

  const bool calc_seg_sd = param.has( "segment-sd" );
  
  //
  // Use nextpow2 for NFFT
  //

  const bool use_nextpow2 = param.has( "pow2" );

  //
  // change power band definitions on-the-fly
  //

  bandaid_t bandaid;

  bandaid.define_bands( param );
  
  
  //
  // Attach signals
  //
  
  signal_list_t signals = edf.header.signal_list( signal_label );  
  
  const int ns = signals.size();

  
  //
  // Obtain sampling freqs (Hz)
  //
  
  std::vector<double> Fs = edf.header.sampling_freq( signals );
  
  //
  // Set first epoch
  //
  
  edf.timeline.first_epoch();
    

  //
  // Check segment lengths (i.e. epoch sizes are fixed)
  //
  
  if ( ! edf.timeline.generic_epochs() )
    {
      if ( edf.timeline.epoch_length() <= ( fft_segment_size + fft_segment_overlap ) )
	{
	  fft_segment_overlap = 0;
	  fft_segment_size = edf.timeline.epoch_length();
	}
    }

  
  //
  // Initiate output
  //
  

  bool epoch_level_output = show_epoch || show_epoch_spectrum || peak_per_epoch || spectral_slope_show_epoch ;

  
  
  //
  // Get each signal
  //
  
  logger << "  calculating PSD from " << min_power << " to " << max_power << " for " << ns << " signals\n"; 

  // Read all selected channels together for a full pass over standard epochs.
  // Masked and generic epoch requests can use the store's lazy slice path.
  if ( edf.uses_dense_sample_store() && ! edf.timeline.generic_epochs() &&
       ! edf.timeline.is_epoch_mask_set() && edf.timeline.num_epochs() > 0 )
    {
      std::vector<int> selected;
      for ( int s = 0; s < ns; ++s )
        if ( edf.header.is_data_channel( signals(s) ) && Fs[s] >= min_sr )
          selected.push_back( signals(s) );
      edf.pack_samples( selected );
    }

  std::optional<psd_aperiodic_t> aperiodic_config;
  bool logged_band_map = false;
  std::vector<double> slice_scratch;
  for (int s = 0 ; s < ns; s++ )
    {
      
      //
      // only consider data tracks
      //
      
      if ( edf.header.is_annotation_channel( signals(s) ) ) 
	continue;

      //
      // bad SR ( require at least 50 Hz)
      //

      if ( Fs[s] < min_sr ) continue;

	      //
	      // reset bandaid
	      //

	      bandaid.init();

	      // only emit band-level outputs if SR can represent all configured bands
	      double max_band_upr = 0;
	      for (std::vector<frequency_band_t>::const_iterator bi = bandaid.bands.begin();
		   bi != bandaid.bands.end(); ++bi)
		{
		  if ( globals::freq_band.find( *bi ) != globals::freq_band.end() )
		    {
		      const double upr = globals::freq_band[ *bi ].second;
		      if ( upr > max_band_upr ) max_band_upr = upr;
		    }
		}
	      const bool bands_defined = bands && ( max_band_upr == 0 || Fs[s] >= 2 * max_band_upr );
      if ( !aperiodic_config ) aperiodic_config.emplace(param, min_power, max_power);
      if ( new_sigs && bands_defined && ! logged_band_map )
        {
          int index = 0;
          for (const auto band : bandaid.bands)
            {
              const auto name = globals::band(band);
              if ( new_sigs_skip_bands.count(name) ) continue;
              const auto range = globals::freq_band[band];
              logger << (index ? ", " : "  PSD band tracks: ")
                     << "B" << ++index << " " << name << " (" << range.first << "-" << range.second << " Hz)";
            }
          if ( index ) logger << "\n";
          logged_band_map = true;
        }

      if ( param.has("aperiodic") || new_sigs ) logger << "  CH " << signals.label(s) << "\n";
	      if ( bands && ! bands_defined )
		logger << "  skipping band-level output for " << signals.label(s)
		       << ": SR=" << Fs[s] << "Hz insufficient for configured bands up to "
		       << max_band_upr << "Hz\n";
      
      //
      // Stratify output by channel
      //

      writer.level( signals.label(s) , globals::signal_strat );

      psd_aperiodic_t aperiodic = *aperiodic_config;
      
      
      //
      // get high, low and total power.
      //
      
      int total_epochs = 0;  
      
      // store frequencies from epoch-level analysis
      std::vector<double> freqs;

      // for calc dynam (old version; can be refactored out
      // but still used for now as we add PSD epoch-pow
      // at end) 
      std::vector<int> epochs;

      // track F results      
      std::map<int,std::vector<double> > track_freq;
      std::map<int,std::vector<double> > track_freq_logged;
      
      std::map<int,std::vector<double> > track_segcv;
    
      // store spectral slope per epoch for this channel?
      std::vector<double> slopes;
      std::vector<double> slopes_intercept;
      std::vector<double> slopes_rsq;
      
      //
      // Set first epoch
      //
      
      edf.timeline.first_epoch();


      //
      // for each each epoch 
      //
      
      while ( 1 ) 
	{
	  
	  int epoch = edf.timeline.next_epoch();      
	  
	  if ( epoch == -1 ) break;
	  
	  interval_t interval = edf.timeline.epoch( epoch );
	  
         
	  //
	  // Need to check segment length?
	  //

	  if ( edf.timeline.generic_epochs() )
	    {
	      // here, all epochs need to have the same segment length, so will skip here
	      // if the epoch is too short
	      //if ( edf.timeline.epoch_length() < ( fft_segment_size + fft_segment_overlap ) )
	      if ( edf.timeline.epoch_length() < fft_segment_size )
		{
		  logger << "  *** skipping epoch " << interval.as_string() << ", too short given segment-sec\n";
		  continue;
		}
	    }
	  

	  //
	  // okay to process
	  //

	  ++total_epochs;
	  
	  //
	  // stratify output by epoch?
	  //

	  if ( epoch_level_output )
	    writer.epoch( edf.timeline.display_epoch( epoch ) );
	  
	  //
	  // Get data
	  //

          size_t count = 0;
          const double * d = edf.sample_view( signals(s), interval, slice_scratch, count );
          if ( mean_centre_epoch || remove_linear_trend )
            {
              if ( count == 0 )
                slice_scratch.clear();
              else if ( d != slice_scratch.data() )
                slice_scratch.assign( d, d + count );
              if ( mean_centre_epoch ) MiscMath::centre( &slice_scratch );
              else MiscMath::detrend( &slice_scratch );
              d = slice_scratch.data();
            }

	   //
	   // pwelch() to obtain full PSD
	   //
	   
	   const double overlap_sec = fft_segment_overlap;
	   const double segment_sec  = fft_segment_size;
	   
	   const int total_points = count;
	   const int segment_points = std::lround( segment_sec * Fs[s] );
	   const int noverlap_points  = std::lround( overlap_sec * Fs[s] );
	   if ( segment_points < 2 )
	     {
	       logger << "  *** skipping epoch " << interval.as_string()
		      << ", segment-sec too short for SR=" << Fs[s] << "Hz (need >=2 points)\n";
	       continue;
	     }
	   if ( segment_points <= noverlap_points )
	     Helper::halt( "PSD requires segment-inc/overlap to be less than segment-sec" );
	   
	   // implied number of segments
	   int noverlap_segments = floor( ( total_points - noverlap_points) 
					  / (double)( segment_points - noverlap_points ) );
	   if ( noverlap_segments < 1 ) noverlap_segments = 1;
	   	   
 	   // logger << "total_points = " << total_points << "\n";
 	   // logger << "nooverlap_segments = " << noverlap_segments << "\n";
 	   // logger << "noverlap_points = " << noverlap_points << "\n";
 	   // logger << "segment_points = " << segment_points << "\n\n";
	   	   
	   PWELCH pwelch( d , total_points ,
			  Fs[s] , 
			  segment_sec , 
			  noverlap_segments , 
			  window_function , 
			  use_seg_median,
			  calc_seg_sd,
			  average_adj ,
			  use_nextpow2 );

	   aperiodic.epoch( pwelch.freq, pwelch.psd, bands_defined, d, total_points, signals.label(s),
	                    edf.timeline.display_epoch(epoch), interval.start_sec(), interval.stop_sec() );
	   
	   bandaid.track_bands_per_epoch( pwelch.psdsum( SLOW ),
					  pwelch.psdsum( DELTA ),
					  pwelch.psdsum( THETA ),
					  pwelch.psdsum( ALPHA ),
					  pwelch.psdsum( SIGMA ),
					  pwelch.psdsum( LOW_SIGMA ),
					  pwelch.psdsum( HIGH_SIGMA ),
					  pwelch.psdsum( BETA ),
					  pwelch.psdsum( GAMMA ),
					  pwelch.psdsum( DENOM ) );
	   
	   // double this_slowwave   = pwelch.psdsum( SLOW )  ;      /// globals::band_width( SLOW );
	   // double this_delta      = pwelch.psdsum( DELTA ) ;      /// globals::band_width( DELTA );
	   //  double this_theta      = pwelch.psdsum( THETA ) ;      /// globals::band_width( THETA );
	   //  double this_alpha      = pwelch.psdsum( ALPHA ) ;      /// globals::band_width( ALPHA );
	   //  double this_sigma      = pwelch.psdsum( SIGMA ) ;      /// globals::band_width( SIGMA );
	   //  double this_low_sigma  = pwelch.psdsum( LOW_SIGMA ) ;  /// globals::band_width( LOW_SIGMA );
	   //  double this_high_sigma = pwelch.psdsum( HIGH_SIGMA ) ; /// globals::band_width( HIGH_SIGMA );
	   //  double this_beta       = pwelch.psdsum( BETA )  ;      /// globals::band_width( BETA );
	   //  double this_gamma      = pwelch.psdsum( GAMMA ) ;      /// globals::band_width( GAMMA );]
	   //  double this_total      = pwelch.psdsum( DENOM ) ;      /// globals::band_width( DENOM );

	   
	   
	   //
	   // track epoch numbers (for dynam_t) -- use display number -1 (so 0-based)
	   //
	   
	   epochs.push_back(  edf.timeline.display_epoch( epoch ) - 1  );

	   //
	   // Epoch-level output
	   //

	   
	   if ( show_epoch || ( cache_epochs && cache_bands ) )
	     {
		       if ( bands_defined && bandaid.total > 0 )
		 {
		   writer.level( globals::band( SLOW ) , globals::band_strat );
		   if ( show_epoch && ! suppress_output ) {
		     writer.value( "PSD" , dB ? 10*log10( bandaid.slow ) : bandaid.slow  );
		     writer.value( "RELPSD" , bandaid.slow / bandaid.total );
		   }
		   if ( cache_data && cache_epochs && cache_bands )
		     cache->add( ckey_t( "PSD" , writer.faclvl() ) , dB ? 10*log10( bandaid.slow ) : bandaid.slow );
		   
		   writer.level( globals::band( DELTA ) , globals::band_strat );
		   if ( show_epoch && ! suppress_output ) {
		     writer.value( "PSD" , dB ? 10*log10( bandaid.delta ) : bandaid.delta );
		     writer.value( "RELPSD" , bandaid.delta / bandaid.total );
		   }
		   if ( cache_data && cache_epochs && cache_bands )
		     cache->add( ckey_t( "PSD" , writer.faclvl() ) , dB ? 10*log10( bandaid.delta ) : bandaid.delta );
		   
		   writer.level( globals::band( THETA ) , globals::band_strat );
		   if ( show_epoch && ! suppress_output ) {
		     writer.value( "PSD" , dB ? 10*log10( bandaid.theta ) : bandaid.theta  );
		     writer.value( "RELPSD" , bandaid.theta / bandaid.total );
		   }
		   if ( cache_data && cache_epochs && cache_bands )
		     cache->add( ckey_t( "PSD" , writer.faclvl() ) , dB ? 10*log10( bandaid.theta ) : bandaid.theta );
		   
		   writer.level( globals::band( ALPHA ) , globals::band_strat );
		   if ( show_epoch && ! suppress_output ) {
		     writer.value( "PSD" , dB ? 10*log10( bandaid.alpha ) : bandaid.alpha );
		     writer.value( "RELPSD" , bandaid.alpha / bandaid.total );
		   }
		   if ( cache_data && cache_epochs && cache_bands )
		     cache->add( ckey_t( "PSD" , writer.faclvl() ) , dB ? 10*log10( bandaid.alpha ) : bandaid.alpha );
		   
		   writer.level( globals::band( SIGMA ) , globals::band_strat );
		   if ( show_epoch && ! suppress_output ) {
		     writer.value( "PSD" , dB ? 10*log10( bandaid.sigma ) : bandaid.sigma );
		     writer.value( "RELPSD" , bandaid.sigma / bandaid.total );
		   }
		   if ( cache_data && cache_epochs && cache_bands )
		     cache->add( ckey_t( "PSD" , writer.faclvl() ) , dB ? 10*log10( bandaid.sigma ) : bandaid.sigma );
		   
		   writer.level( globals::band( LOW_SIGMA ) , globals::band_strat );
		   if ( show_epoch && ! suppress_output ) {
		     writer.value( "PSD" , dB ? 10*log10( bandaid.low_sigma ) : bandaid.low_sigma );
		     writer.value( "RELPSD" , bandaid.low_sigma / bandaid.total );
		   }
		   if ( cache_data && cache_epochs && cache_bands )
		     cache->add( ckey_t( "PSD" , writer.faclvl() ) , dB ? 10*log10( bandaid.low_sigma ) : bandaid.low_sigma );
		   
		   writer.level( globals::band( HIGH_SIGMA ) , globals::band_strat );
		   if ( show_epoch && ! suppress_output ) {
		     writer.value( "PSD" , dB ? 10*log10( bandaid.high_sigma ) : bandaid.high_sigma );
		     writer.value( "RELPSD" , bandaid.high_sigma / bandaid.total );
		   }
		   if ( cache_data && cache_epochs && cache_bands )
		     cache->add( ckey_t( "PSD" , writer.faclvl() ) , dB ? 10*log10( bandaid.high_sigma ) : bandaid.high_sigma );
		   

		   writer.level( globals::band( BETA ) , globals::band_strat );
		   if ( show_epoch && ! suppress_output ) {
		     writer.value( "PSD" , dB ? 10*log10( bandaid.beta ) : bandaid.beta  );
		     writer.value( "RELPSD" , bandaid.beta / bandaid.total );
		   }
		   if ( cache_data && cache_epochs && cache_bands )
		     cache->add( ckey_t( "PSD" , writer.faclvl() ) , dB ? 10*log10( bandaid.beta ) : bandaid.beta );
		   
		   writer.level( globals::band( GAMMA ) , globals::band_strat );
		   if ( show_epoch && ! suppress_output ) {		     
		     writer.value( "PSD" , dB ? 10*log10( bandaid.gamma ) : bandaid.gamma );
		     writer.value( "RELPSD" , bandaid.gamma / bandaid.total );
		   }
		   if ( cache_data && cache_epochs && cache_bands )
		     cache->add( ckey_t( "PSD" , writer.faclvl() ) , dB ? 10*log10( bandaid.gamma ) : bandaid.gamma );
		   
		   writer.level( globals::band( DENOM ) , globals::band_strat );
		   if ( show_epoch && ! suppress_output ) {
		     writer.value( "PSD" , dB ? 10*log10( bandaid.total ) : bandaid.total );				   
		   }
		   if ( cache_data && cache_epochs && cache_bands )
		     cache->add( ckey_t( "PSD" , writer.faclvl() ) , dB ? 10*log10( bandaid.total ) : bandaid.total );
		   
		   writer.unlevel( globals::band_strat );
		 }
		       else if ( bands_defined && cache_data && cache_epochs && cache_bands && ! dB )
		 {
	       // need to enter 0 in this case for cache
	       //  nb. only doing this in non-dB mode (i.e. for ASYMM)
	       writer.level( globals::band( SLOW ) , globals::band_strat );
	       cache->add( ckey_t( "PSD" , writer.faclvl() ) , 0 );
	       
	       writer.level( globals::band( DELTA ) , globals::band_strat );
	       cache->add( ckey_t( "PSD" , writer.faclvl() ) , 0 );
	       
	       writer.level( globals::band( THETA ) , globals::band_strat );
	       cache->add( ckey_t( "PSD" , writer.faclvl() ) , 0 );
	       
	       writer.level( globals::band( ALPHA ) , globals::band_strat );
	       cache->add( ckey_t( "PSD" , writer.faclvl() ) , 0 );
	       
	       writer.level( globals::band( SIGMA ) , globals::band_strat );
	       cache->add( ckey_t( "PSD" , writer.faclvl() ) , 0 );
	       
	       writer.level( globals::band( LOW_SIGMA ) , globals::band_strat );
	       cache->add( ckey_t( "PSD" , writer.faclvl() ) , 0 );

	       writer.level( globals::band( HIGH_SIGMA ) , globals::band_strat );
	       cache->add( ckey_t( "PSD" , writer.faclvl() ) , 0 );

	       writer.level( globals::band( BETA ) , globals::band_strat );
	       cache->add( ckey_t( "PSD" , writer.faclvl() ) , 0 );
	       
	       writer.level( globals::band( GAMMA ) , globals::band_strat );
	       cache->add( ckey_t( "PSD" , writer.faclvl() ) , 0 );
	       
	       writer.level( globals::band( DENOM ) , globals::band_strat );
	       cache->add( ckey_t( "PSD" , writer.faclvl() ) , 0 );
	       
	       writer.unlevel( globals::band_strat );
	       
		 }
	     }
      

	   //
	   // EEG slowing ratios per epoch
	   //

	   if ( show_epoch && calc_slowing )
	     {
	       if ( bands_defined && bandaid.total > 0 )
		 {
		   writer.value( "SOF" , bandaid.slow / ( ratio_plus1 + bandaid.slow + bandaid.delta ) );
		   writer.value( "DAR" , bandaid.delta / ( ratio_plus1 + bandaid.alpha ) );
		   writer.value( "TAR" , bandaid.theta / ( ratio_plus1 + bandaid.alpha ) );
		   writer.value( "TBR" , bandaid.theta / ( ratio_plus1 + bandaid.beta ) );
		   writer.value( "GSI" , ( bandaid.delta + bandaid.theta ) / ( ratio_plus1 + bandaid.alpha + bandaid.beta ) );		   
		 }
	     }
	   
	   
	   //
	   // track over entire spectrum (track on first encounter)
	   //
	   
	   if( freqs.size() == 0 ) 
	     {
	       freqs = pwelch.freq;
	     }
	   
	   
	   if ( freqs.size() == pwelch.psd.size() )
	     {
	       
	       //
	       // accumulate for entire night means; store as dB and raw
	       //
	       
	       if ( show_spectrum || spectral_slope || new_sigs )
		 for (int f=0;f<pwelch.psd.size();f++)
		   {
		     track_freq[ f ].push_back( pwelch.psd[f] );
		     // only track if power > 0
		     if ( pwelch.psd[f] > 0 ) 
		       track_freq_logged[ f ].push_back( 10*log10( pwelch.psd[f] ) );
		   }
	       

	       //
	       // Segment-level stats?
	       //

	       if ( calc_seg_sd ) 
		 for (int f=0;f<pwelch.psd.size();f++)
		   {		   
		     if ( pwelch.psd[f] > 0 ) 
		       track_segcv[ f ].push_back( pwelch.psdsd[f] );
		   }
	       

	       //
	       // epoch-level output?
	       //
	       
	       
	       if ( show_epoch_spectrum || ( cache_epochs && cache_spectrum ) )
		 {		 
		   
		   std::vector<double> f0;
		   
		   // using bin_t 	      
		   bin_t bin( min_power , max_power , bin_fac );
		   bin.bin( freqs , pwelch.psd );
		   
		   bin_t binsd( min_power , max_power , bin_fac );
		   if ( calc_seg_sd )
		     binsd.bin( freqs, pwelch.psdsd );
		   
		   
		   for ( int i = 0 ; i < bin.bfa.size() ; i++ )
		     {		     
		       f0.push_back( ( bin.bfa[i] + bin.bfb[i] ) / 2.0 );		       
		       writer.level( f0[ f0.size()-1 ] , globals::freq_strat );
		       
		       //writer.level( bin.bfa[i] , globals::freq_strat );
		       if ( show_epoch_spectrum && ! suppress_output ) 
			 if ( bin.bspec[i] > 0 || ! dB ) 
			   writer.value( "PSD" , dB? 10*log10( bin.bspec[i] ) : bin.bspec[i] );
		       
		       // cache epoch-level PSD?
		       if ( cache_epochs && cache_spectrum )
			 cache->add( ckey_t( "PSD" , writer.faclvl() ) , dB? 10*log10( bin.bspec[i] ) : bin.bspec[i] );
		       
		       if ( show_epoch_spectrum &&  ! suppress_output ) 
			 if ( bin.nominal[i] != "" )
			   writer.value( "INT" , bin.nominal[i] );

		       // CV?
		       if ( show_epoch_spectrum && ! suppress_output )
			 if ( calc_seg_sd )
			   writer.value( "CV" , binsd.bspec[i] );

		     }
		   writer.unlevel( globals::freq_strat );
		 }

	       
	       //
	       // epoch-level peakedness
	       //
	       
	       if ( peak_per_epoch )
		 {
		   peakedness( pwelch.psd , pwelch.freq , peak_median_filter_n , peak_range , false );
		 }

	       //
	       // epoch-level spectral slope?
	       //

	       if ( spectral_slope ) 
		 {		   
		   
		   double es1 = 0 , intercept = 0 , rsq = 0 ;
		   
		   bool okay = spectral_slope_helper( pwelch.psd ,
						      pwelch.freq ,
						      slope_range ,
						      slope_outlier ,
						      spectral_slope_show_epoch , 
						      &es1 , NULL, &intercept, &rsq );
		   
		   if ( okay )
		     {
		       slopes.push_back( es1 );
		       slopes_intercept.push_back( intercept );
		       slopes_rsq.push_back( rsq );

		       // store for dynamics?
		       if ( calc_dynamics )
			 {
			   // here, last entry in epochs[] will contain the correct (disp-epoch -1 )
			   // value, so add
			   qd.add( writer.faclvl_notime() , "SPEC_SLOPE" , epochs[ epochs.size() - 1 ] , es1 );
			   qd.add( writer.faclvl_notime() , "SPEC_INTERCEPT" , epochs[ epochs.size() - 1 ] , intercept );
			 }
		     }
		 }
	       
	     }
	   else
	     logger << " *** warning:: skipped a segment: different NFFT/internal problem ... \n";
	   
      
	   //
	   // end of epoch-level strata
	   //

	   if ( epoch_level_output )
	     writer.unepoch();
	   
	   //
	   // next epoch
	   //

	}
      
      
      //
      // Output
      //
      
      const int n = freqs.size();      

      bool okay = total_epochs > 0 ;

      aperiodic.summary( bands_defined );
      
      if ( ! suppress_output )       
	writer.value( "NE" , total_epochs );
      
      //
      // report full spectrum, or calculate statistics based on the full 
      // spectrum
      //

      if ( okay && ( show_spectrum || peak_diagnostics || spectral_slope ) ) 
	{	  
	      	  
	  //
	  // get mean power across epochs
	  //
	  
	  if ( track_freq.size() != freqs.size() ) 
	    {
	      std::cerr << "track_freq = " << track_freq.size() << " vs freqs = " << freqs.size() << "\n";
	      Helper::halt( "internal error psd_t" );
	    }
	  
	  std::vector<double> means, medians, sds;
	  
	  std::vector<double> cv_means, cv_medians, cv_sds; 

	  int ne_valid = dB ? track_freq_logged[0].size() : track_freq[0].size();
	  int ne_min = ne_valid;
	
	  for (int f=0;f<n;f++) 
	    {
	      
	      //	      std::cout << " F = " << f << "\n";

	      // wanting to get stats of dB or raw?
	      const std::vector<double> & yy = dB ? track_freq_logged[f] : track_freq[f] ;
	      
	      // any outlier removal of epochs?  	      
	      std::vector<double> xx = aggregate_psd_th > 0 && ne_valid > 2 ? 
		MiscMath::outliers( &yy , aggregate_psd_th ) : yy ; 
	      
	      // track min size
	      if ( xx.size() < ne_min ) 
		ne_min = xx.size();
	      
	      const double epoch_mean = MiscMath::mean( xx ) ;
	      const double epoch_sd   = MiscMath::sdev( xx ) ; 
	      	      
	      means.push_back( epoch_mean );
	      
	      if ( aggregate_psd_sd && xx.size() > 2 )
		sds.push_back( epoch_sd ) ;
	      
	      if ( aggregate_psd_med && xx.size() > 2 )
		medians.push_back(  MiscMath::median( xx ) );

	      // segment CV tracking?
	      
	      if ( calc_seg_sd )
		{
		  const std::vector<double> & yy = track_segcv[f];
		  
		  // any outlier removal of epochs?  	      
		  std::vector<double> xx = aggregate_psd_th > 0 && ne_valid > 2 ? 
		    MiscMath::outliers( &yy , aggregate_psd_th ) : yy ; 

		  //		  std::cout << " xx s = " << xx.size() << "\n";

		  cv_means.push_back( MiscMath::mean( xx ) );
		  
		  if ( xx.size() > 2 )
		    cv_sds.push_back( MiscMath::sdev( xx ) );
		  
		  if ( xx.size() > 2 )
		    cv_medians.push_back(  MiscMath::median( xx ) );	      

		} 

	    }
	
	  bin_t bin( min_power , max_power , bin_fac );	  
	  bin.bin( freqs , means );
	  //	  std::cout << " frq means " << freqs.size() << " " << means.size() <<"\n";

	  bin_t bin_med( min_power , max_power , bin_fac );	  
	  if ( aggregate_psd_med && ne_min > 2 )
	    bin_med.bin( freqs , medians );

	  bin_t bin_sds( min_power , max_power , bin_fac );	  
	  if ( aggregate_psd_sd && ne_min > 2 ) 
	    bin_sds.bin( freqs , sds );

	  // segment CV
	  bin_t cv_bin( min_power , max_power , bin_fac );
          bin_t cv_bin_med( min_power , max_power , bin_fac );
          bin_t cv_bin_sds( min_power , max_power , bin_fac );
	  
	  if ( calc_seg_sd )
	    {

	      // std::cout <<"freqs " << freqs.size() << " " << " " << cv_means.size() << " " << cv_medians.size() 
	      //  		<< " " << cv_sds.size() << "\n";
	      
	      cv_bin.bin( freqs , cv_means );
	      
	      if ( ne_min > 2 )
		cv_bin_med.bin( freqs , cv_medians );
	      
	      if ( ne_min > 2 )
		cv_bin_sds.bin( freqs , cv_sds );

	    }
	  
	  //
	  // Get total power
	  //

	  double tot_pow_denom = 0; 
	  for ( int i = 0 ; i < bin.bfa.size() ; i++ )
	    tot_pow_denom += dB ? pow( 10 , bin.bspec[i]/10.0) : bin.bspec[i] ;
	  
	  
	  //
	  // Output raw and relative power spectra
	  //

	  std::vector<double> f0;

	  for ( int i = 0 ; i < bin.bfa.size() ; i++ ) 
	    {
	  
	      f0.push_back( ( bin.bfa[i] + bin.bfb[i] ) / 2.0 );
	      
	      double x = bin.bspec[i] ;
	      
	      if ( show_spectrum ) 
		{
		  writer.level( ( bin.bfa[i] + bin.bfb[i] ) / 2.0 , globals::freq_strat );
		  //writer.level( bin.bfa[i] , globals::freq_strat );
		  
		  // these stats will aleady be dB-scaled if requested
		  if ( ! suppress_output )
		    {
		      writer.value( "PSD" , x );
		      
		      // if dB scaled, return difference between logs
		      // if ( dB ) 
		      // 	writer.value( "RELPSD" , pow(10, x/10) / tot_pow_denom );
		      // else
		      // 	writer.value( "RELPSD" , x / tot_pow_denom );
  
		      if ( aggregate_psd_med && ne_min > 2 )
			writer.value( "PSD_MD" , bin_med.bspec[i]  );
		      
		      if ( aggregate_psd_sd && ne_min > 2 )
			{
			  writer.value( "PSD_SD" , bin_sds.bspec[i]  );

			  // also give CV assuming log-normal distribution
			  if ( dB ) 
			    {
			      // need SD on natural log scale
			      // bin_sds.bspec[i] is on 10 * log10( X ) scale
			      const double lnsd = log( 10.0 ) * bin_sds.bspec[i] / 10.0 ;
			      const double cv = sqrt( exp( lnsd ) - 1.0 ) ; 
			      writer.value( "PSD_CV" , cv );
			    }
			}
		      

		      if ( calc_seg_sd )
			{
			  writer.value( "SEGCV_MN" , cv_bin.bspec[i]  );
			  writer.value( "SEGCV_MD" , cv_bin_med.bspec[i]  );
			  writer.value( "SEGCV_SD" , cv_bin_sds.bspec[i]  );
			}

		      if ( bin.nominal[i] != "" )
			writer.value( "INT" , bin.nominal[i] );
		    }
		}
	      
	    }
	  
	  if ( show_spectrum )
	    writer.unlevel( globals::freq_strat );
	  
	  
	  std::vector<double> raw_mean_psd = bin.bspec;
	  
	  // kludge... urgh
	  if ( dB ) 
	    {	      
	      for (int i=0; i<raw_mean_psd.size(); i++) 
		raw_mean_psd[i] = pow( 10 , raw_mean_psd[i]/10.0) ;	      
	    }
	  
	  //
	  // Report metrics on the PSD: expecting a raw PSD
	  //
	  
	  if ( peak_diagnostics )
	    peakedness( raw_mean_psd , f0 , peak_median_filter_n , peak_range , verbose_peaks ); 

	  
	  //
	  // spectral slope? (expecting a raw PSD) 
	  //
	
	  if ( spectral_slope ) 
	    {		   
	      spectral_slope_helper( raw_mean_psd , 
				     f0 , 
				     slope_range , 
				     slope_outlier );
	    }
	  
	  
	}

      
      //
      // output spectral slope based on distribution of epoch-level slopes?
      //

      if ( spectral_slope && ! suppress_output ) 
	{
	  if ( slopes.size() > 2 )
	    {

	      // slope
	      std::vector<double> s2 = MiscMath::outliers( &slopes , slope_th2 );
	      if ( s2.size() != 0 ) 
		{
		  double s_mean = MiscMath::mean( s2 );
		  double s_med  = MiscMath::median( s2 );
		  double s_sd   = MiscMath::sdev( s2 , s_mean );		  
		  writer.value( "SPEC_SLOPE_MN" , s_mean );
		  writer.value( "SPEC_SLOPE_MD" , s_med );
		  writer.value( "SPEC_SLOPE_SD" , s_sd );		  
		}
	      
	      // intercept
	      std::vector<double> i2 = MiscMath::outliers( &slopes_intercept , slope_th2 );
	      if ( i2.size() != 0 ) 
		{
		  double i_mean = MiscMath::mean( i2 );
		  double i_med  = MiscMath::median( i2 );
		  double i_sd   = MiscMath::sdev( i2 , i_mean );
		  writer.value( "SPEC_INTERCEPT_MN" , i_mean );
		  writer.value( "SPEC_INTERCEPT_MD" , i_med );
		  writer.value( "SPEC_INTERCEPT_SD" , i_sd );
		}

	      // R-sq
	      std::vector<double> rsq2 = MiscMath::outliers( &slopes_rsq , slope_th2 );
	      if ( rsq2.size() != 0 )
		{
		  double rsq_mean = MiscMath::mean( rsq2 );
		  double rsq_med  = MiscMath::median( rsq2 );	      
		  writer.value( "SPEC_RSQ_MN" , rsq_mean );
		  writer.value( "SPEC_RSQ_MD" , rsq_med );
		}

	    }
	}

      //
      // mean total power
      //

      double mean_total_power = MiscMath::mean( bandaid.track_band[ DENOM ] );
      

      //
      // by band 
      //      

	      if ( bands_defined )
	{
	  std::vector<frequency_band_t>::const_iterator bi = bandaid.bands.begin();
	  while ( bi != bandaid.bands.end() )
	    {	   
	      
	      if ( okay ) 
		{
		  double p = MiscMath::mean( bandaid.track_band[ *bi ] );
		  writer.level( globals::band( *bi ) , globals::band_strat );
		  
		  if ( ! suppress_output ) {		
		    writer.value( "PSD" , dB ? 10*log10(p) : p  );
		    writer.value( "RELPSD" , p / mean_total_power );
		  }
		  
		}
	      
	      ++bi;
	    }
	  
	  writer.unlevel( globals::band_strat );
	}
          
      
      //
      // Dynamics? here, given we've stored the epoch-level results anyway,
      // just do all here
      //
      
      
      if ( calc_dynamics )
	{
	  
	  //
	  // band power 
	  //
	  
		  if ( bands_defined )
	    {
	      
	      std::map<frequency_band_t,std::vector<double> >::const_iterator ii = bandaid.track_band.begin();
	      
	      while ( ii != bandaid.track_band.end() )
		{	      
		  writer.level( globals::band( ii->first ) , globals::band_strat );
		  
		  const std::vector<double> & edata = ii->second;

		  const std::map<std::string,std::string> faclvl = writer.faclvl_notime();
		  
		  for (int i=0; i<edata.size(); i++)
		    qd.add( faclvl , "PSD" , epochs[i] , 10 * log10( edata[i] ) ); 
		  
		  ++ii;
		}
	      
	      writer.unlevel( globals::band_strat ); 
	    }
	  

	  //
	  // full spectra?
	  //
	  
	  if ( show_spectrum )
	    {

	      
	      std::map<int,std::vector<double> >::const_iterator ii = track_freq.begin();
	      
	      while ( ii != track_freq.end() )
		{

		  if ( freqs[ ii->first ] < min_power )  { ++ii; continue; } 
		  if ( freqs[ ii->first ] > max_power )  { ++ii; continue; } 
		  
		  writer.level( freqs[ ii->first ] , globals::freq_strat );		  
		  
		  const std::vector<double> & edata = ii->second;
		  
                  const std::map<std::string,std::string> faclvl = writer.faclvl_notime();
		  
                  for (int i=0; i<edata.size(); i++)
                    qd.add( faclvl , "PSD" , epochs[i] , 10 * log10( edata[i] ) );
		  
		  ++ii;
		  
		}
	      
	      writer.unlevel( globals::freq_strat );
	      
	    }
	  
	}
      
      
      //
      // Output a new signal?
      //

      if ( new_sigs )
	{
	 
	  
	  // alignment and padding were fixed up front (see 'add' checks)
	  const int expected = add_expected , obs = add_obs , pad1 = add_pad1 , pad2 = add_pad2 ;
	  if ( edf.timeline.num_epochs() != obs )
	    Helper::halt( "internal error: PSD add, epoch count changed during processing" );

	  const int added_aperiodic = aperiodic.add( edf, signals.label(s), obs, expected, pad1, pad2, add_spr );
	  int added_bands = 0;
	  int added_spectrum = 0;
	  double first_added_freq = 0, last_added_freq = 0;

	  // but given SR of 1/(epoch-inc), we will typically have fewer (i.e. at the end of the recording,
	  // we might miss 1 sample with epoch len = 4s, epoch step = 2s
	  // just zero-pad these final points
	  
	  //
	  // band power
	  //

		  if ( bands_defined )
	    {
	      
	      // are we storing relative power? 
	      std::vector<double> denom( obs , 0 );  // total denom per interval

	      if ( new_sigs_relpow )
		{
		  
		  std::vector<frequency_band_t>::const_iterator bi = bandaid.bands.begin();
		  while ( bi != bandaid.bands.end() )
		    {	   		  
		      
		      // skip?
		      if ( new_sigs_skip_bands.find( globals::band( *bi ) ) != new_sigs_skip_bands.end() )
			{
			  ++bi;
			  continue;
			}
		      
		      std::vector<double> vec = bandaid.track_band[ *bi ];
		           	      
		      // accumulate: note, this ignores if bands are overlapping or incomplete
		      // no zero-padding here either - that is done last (jsut before insert into edf)
		      for (int i=0; i<vec.size(); i++)
			denom[ i ] += vec[i] ; 
		      
		      ++bi;
		    }

		}
	      
	      //
	      // construct and add channels
	      //

	      int bidx=1;
	      
	      std::vector<frequency_band_t>::const_iterator bi = bandaid.bands.begin();
	      while ( bi != bandaid.bands.end() )
		{	   
		  
		  std::vector<double> vec = bandaid.track_band[ *bi ];
		  
		  // skip?
		  if ( new_sigs_skip_bands.find( globals::band( *bi ) ) != new_sigs_skip_bands.end() )
		    {
		      ++bi;
		      continue;
		    }
		  
		  // log scale?
		  // if ( dB )
		  //   for (int i=0; i<vec.size(); i++)
		  //     vec[i] = vec[i] > 0 ? 10 * log10( vec[i] ) : -999;
		  const double eps = 1e-12; 
		  if (dB)
		    for (double &v : vec)
		      v = 10.0 * std::log10(std::max(v, eps));
 		
		  // use relpow?
		  if ( new_sigs_relpow )
		    {
		      for (int i=0; i<vec.size(); i++)
			if ( denom[ i ] > 0 ) 
			  vec[i] /= denom[ i ];		      
		    }

		  
		  // zero-pad as needed
		  vec.insert( vec.begin(), pad1 , 0 );
		  for (int j=0;j<pad2;j++) vec.push_back( 0 );
		  
		  // label
		  const std::string slab = new_sig_prefix + signals.label(s) + "_B" + Helper::int2str( bidx );
		  
		  // add signal at 1/inc Hz (negative = samples per EDF record)
		  edf.add_signal( slab , -add_spr , vec );
		  
		  ++bidx;
		  ++bi;
		}
	      
	      added_bands = bidx - 1;

	    }

		  
	  //
	  // spectrum-based channels?
	  //

	  if ( new_spec_sigs )
	    {
	      
	      // add channels
	      std::map<int,std::vector<double> >::const_iterator ii = track_freq.begin();
	      
	      while ( ii != track_freq.end() )
		{
		  
		  if ( freqs[ ii->first ] > max_power )  { ++ii; continue; }
		  
		  std::vector<double> vec = ii->second;
		  
		  if ( dB ) 
		    for (int i=0; i<vec.size(); i++)
		      vec[i] = vec[i] > 0 ? 10 * log10( vec[i] ) : -999;

		  // zero-pad as needed
		  vec.insert( vec.begin(), pad1 , 0 );
		  for (int j=0;j<pad2;j++) vec.push_back( 0 );
		  
		  // label
		  const std::string slab = new_sig_prefix + signals.label(s) + "_F" + Helper::int2str( ii->first ) ;
		  
		  // add signal at 1/inc Hz (negative = samples per EDF record)
		  edf.add_signal( slab , -add_spr , vec );
		  
                  if ( !added_spectrum ) first_added_freq = freqs[ii->first];
                  last_added_freq = freqs[ii->first];
                  ++added_spectrum;
		  ++ii;
		  
		}
	    }
	  
          if ( added_aperiodic || added_bands || added_spectrum )
            {
              logger << "    Added at " << 1.0 / edf.timeline.epoch_inc() << " Hz";
              if ( added_bands ) logger << " | " << added_bands << " band tracks";
              if ( added_aperiodic )
                logger << " | " << added_aperiodic - 2 << " aperiodic/excess tracks + 2 quality tracks";
              if ( added_spectrum )
                logger << " | " << added_spectrum << " spectral tracks ("
                       << first_added_freq << "-" << last_added_freq << " Hz)";
              if ( pad1 || pad2 )
                logger << " | " << obs << " -> " << expected << " samples ("
                       << pad1 << " leading, " << pad2 << " trailing zeros)";
              logger << "\n";
            }

	}
      

      //
      // Multi-scale entropy
      //
      

      if ( calc_mse )
	{
	  
	  int mse_lwr_scale = 1;
	  int mse_upr_scale = 10;
	  int mse_inc_scale = 2;
	  int mse_m = 2;
	  double mse_r = 0.15;

	  mse_t mse( mse_lwr_scale , mse_upr_scale , mse_inc_scale ,
		     mse_m , mse_r );

	  
	  std::map<frequency_band_t,std::vector<double> >::const_iterator ii = bandaid.track_band.begin();

	  while ( ii != bandaid.track_band.end() )
	    {
	      
	      writer.level( globals::band( ii->first ) , globals::band_strat );
	      
	      std::map<int,double> mses = mse.calc( ii->second );
	      
	      std::map<int,double>::const_iterator jj = mses.begin();
	      while ( jj != mses.end() )
		{
		  writer.level( jj->first , "SCALE" );
		  writer.value( "MSE" , jj->second );
		  ++jj;
		}
	      writer.unlevel( "SCALE" );
	      ++ii;
	    }
	  writer.unlevel( globals::band_strat );
	}
     
      //
      // Band-power ratios 
      //
      
	      if ( bands_defined && calc_ratio )
	{
	  // ratio=ALPHA/BETA,THETA/DELTA,...

	  std::vector<std::string> r = Helper::parse( Helper::toupper( ratios ) , ',' );
	  
	  bool done_any = false; 
	  
	  std::vector<std::string>::const_iterator rr = r.begin();
	  while ( rr != r.end() )
	    {
	      // A/B
	      std::vector<std::string> tok = Helper::parse( *rr , '/' );
	      if ( tok.size() != 2 ) Helper::halt( "bad format for PSD ratio: " + *rr );
	      	      
	      frequency_band_t b1 = globals::band( tok[0] );
	      frequency_band_t b2 = globals::band( tok[1] );

	      // calculate both mean of epoch-ratios,
	      // as well as ratio of means of epoch-power
	      // optionally (ratio1) add +1 to denom, so it is always defined

	      if ( b1 != UNKNOWN_BAND && b2 != UNKNOWN_BAND )
		{
		  const std::vector<double> & p1 = bandaid.track_band[ b1 ];
		  const std::vector<double> & p2 = bandaid.track_band[ b2 ];

		  if ( p1.size() != p2.size() ) Helper::halt( "internal error" );

		  std::vector<double> rat;
		  double pw1 = 0 , pw2 = 0;
		  for (int i=0;i<p1.size(); i++)
		    {
		      rat.push_back( p1[i] / ( ratio_plus1 + p2[i] ) );
		      pw1 += p1[i];
		      pw2 += p2[i];
		    }

		  if ( rat.size() > 0 )
		    {
		      const double rmean = MiscMath::mean( rat );
		      const double rmedian = MiscMath::median( rat );
		      writer.level( tok[0] , "B1" );
		      writer.level( tok[1] , "B2" );
		      writer.value( "RATIO" , rmean );
		      writer.value( "RATIO_MN" , pw1 / ( ratio_plus1 + pw2 ) );
		      writer.value( "RATIO_MD" , rmedian );		  
		      done_any = true;
		    }
		}
	      ++rr;
	    }
	  
	  if ( done_any )
	    {
	      writer.unlevel( "B2" );
	      writer.unlevel( "B1" );
	    }
	  
	}


      //
      // EEG slowing metrics (band ratios) 
      //

	      if ( bands_defined && calc_slowing )
	{

	  // calculate both mean of epoch-ratios,
	  // as well as ratio of means of epoch-power
	  
	  const std::vector<double> & p_slow  = bandaid.track_band[ SLOW ];
	  const std::vector<double> & p_delta = bandaid.track_band[ DELTA ];
	  const std::vector<double> & p_theta = bandaid.track_band[ THETA ];
	  const std::vector<double> & p_alpha = bandaid.track_band[ ALPHA ];
	  const std::vector<double> & p_beta  = bandaid.track_band[ BETA ];
	  
	  std::vector<double> rat1, rat2, rat3, rat4, rat5;

	  double s_slow = 0 , s_delta = 0 , s_theta = 0 , s_alpha = 0 , s_beta = 0 ;
	  double s_slowdelta = 0 , s_deltatheta = 0 , s_alphabeta = 0 ; 
	  
	  const int nn = p_slow.size();
	  
	  for (int i=0; i<nn; i++)
	    {
	      
	      rat1.push_back( p_slow[i] / ( ratio_plus1 + p_slow[i] + p_delta[i] ) );
	      rat2.push_back( p_delta[i] / ( ratio_plus1 + p_alpha[i] ) ) ;
	      rat3.push_back( p_theta[i] / ( ratio_plus1 + p_alpha[i] ) ) ;
	      rat4.push_back( p_theta[i] / ( ratio_plus1 + p_beta[i] ) ) ;
	      rat5.push_back( ( p_delta[i] + p_theta[i] ) / ( ratio_plus1 + p_alpha[i] + p_beta[i] ) ) ; 

	      s_slow += p_slow[i];
	      s_delta += p_delta[i];
	      s_theta += p_theta[i];
	      s_alpha += p_alpha[i];
	      s_beta += p_beta[i];

	      s_slowdelta += p_slow[i] + p_delta[i];
	      s_deltatheta += p_delta[i] + p_theta[i];
	      s_alphabeta += p_alpha[i] + p_beta[i];

	    }

	  
	  if ( nn > 0 )
	    {
	      const double m_rat1 = MiscMath::mean( rat1 );
	      const double m_rat2 = MiscMath::mean( rat2 );
	      const double m_rat3 = MiscMath::mean( rat3 );
	      const double m_rat4 = MiscMath::mean( rat4 );
	      const double m_rat5 = MiscMath::mean( rat5 );

	      // mean of ratios
	      writer.value( "SOF" , MiscMath::mean( rat1 ) );
	      writer.value( "DAR" , MiscMath::mean( rat2 ) );
	      writer.value( "TAR" , MiscMath::mean( rat3 ) );
	      writer.value( "TBR" , MiscMath::mean( rat4 ) );
	      writer.value( "GSI" , MiscMath::mean( rat5 ) );

	      // ratio of means (except no +1 in denom option)
	      writer.value( "SOF_T" , s_slow / ( s_slow + s_delta ) );
	      writer.value( "DAR_T" , s_delta / s_alpha ) ;
	      writer.value( "TAR_T" , s_theta / s_alpha ) ;
	      writer.value( "TBR_T" , s_theta / s_beta );
	      writer.value( "GSI_T" , ( s_slow + s_delta ) / ( s_alpha + s_beta ) ) ;

	      // median of ratios
	      writer.value( "SOF_MD" , MiscMath::median( rat1 ) );
	      writer.value( "DAR_MD" , MiscMath::median( rat2 ) );
	      writer.value( "TAR_MD" , MiscMath::median( rat3 ) );
	      writer.value( "TBR_MD" , MiscMath::median( rat4 ) );
	      writer.value( "GSI_MD" , MiscMath::median( rat5 ) );
	      
	    }
	}
      
      //
      // Band-power kurtosis  (redundant now...) 
      //

	      if ( bands_defined && calc_kurt )
	{	  
	  std::map<frequency_band_t,std::vector<double> >::const_iterator ii = bandaid.track_band.begin();	  
	  while ( ii != bandaid.track_band.end() )
	    {	      
	      writer.level( globals::band( ii->first ) , globals::band_strat );	      
	      // get kurtosis of dB-scaled values
	      //  track_band is always raw values
	      double k = MiscMath::kurtosis( MiscMath::dB( ii->second ) ) + kurt_adj ;
	      writer.value( "KURT" , k );
	      ++ii;
	    }
	  writer.unlevel( globals::band_strat );
	}


      
      //
      // next signal
      //
    } 


  writer.unlevel( globals::signal_strat ); 
      

  //
  // report on all/any dynamics that we've accumulated above
  //

  if ( calc_dynamics )
    qd.proc_all();

  // ignore return annot_t * 
  return NULL;

}

