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

#include "spectral/irasa.h"
#include "param.h"
#include "edf/edf.h"
#include "edf/slice.h"
#include "dsp/resample.h"
#include "fftw/fftwrap.h"
#include "fftw/bandaid.h"
#include "dynamics/qdynam.h"

#include "helper/helper.h"
#include "intervals/intervals.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <exception>
#include <thread>
#include "db/db.h"

extern writer_t writer;
extern logger_t logger;


void irasa_wrapper( edf_t & edf , param_t & param )
{

  //
  // Get signals
  //

  signal_list_t signals = edf.header.signal_list( param.requires( "sig" ) );
  
  if ( signals.size() == 0 ) return;

  const int ns = signals.size();
  
  std::vector<double> Fs = edf.header.sampling_freq( signals );
  
  //
  // Analysis parameters
  //

  const bool silent = param.has( "silent" );

  const double h_min = param.has( "h-min" ) ? param.requires_dbl( "h-min" ) : 1.05;
  const double h_max = param.has( "h-max" ) ? param.requires_dbl( "h-max" ) : 1.95;
  const int    h_cnt = param.has( "h-cnt" ) ? param.requires_dbl( "h-cnt" )
    : ( param.has( "h-steps" ) ? param.requires_dbl( "h-steps" ) : 19 );
  
  const double f_lwr = param.has( "lwr" ) ? param.requires_dbl( "lwr" )
    : ( param.has( "min" ) ? param.requires_dbl( "min" ) : 1 );
  const double f_upr = param.has( "upr" ) ? param.requires_dbl( "upr" )
    : ( param.has( "max" ) ? param.requires_dbl( "max" ) : 30 );
  
  const bool average_adj = false;
  const double segment_sec = param.has( "segment-sec" ) ? param.requires_dbl( "segment-sec" ) : 4 ;
  const double overlap_sec = param.has( "segment-overlap" ) ?  param.requires_dbl( "segment-overlap" ) : 2 ;

  const bool calc_dynamics = param.has( "dynam" );

  // compute the h (up/down-sampled) versions in parallel
  const int threads = param.has( "threads" ) ? param.requires_int( "threads" ) : 1;
  if ( threads < 1 ) Helper::halt( "threads must be >= 1, but found: " + Helper::int2str( (int)threads ) );
  
  const bool logout = param.has( "dB" );
  const bool epoch_lvl_output = param.has( "epoch" );

  // Match PSD: report the standard bands unless explicitly disabled, and
  // apply its standard per-command band-definition overrides.
  const bool band_output = param.has( "band" ) ? param.yesno( "band" ) : true;
  bandaid_t band_settings;
  band_settings.define_bands( param );
  double max_band_upr = 0;
  int n_complete_bands = 0;
  for (std::vector<frequency_band_t>::const_iterator bi = band_settings.bands.begin();
       bi != band_settings.bands.end(); ++bi)
    if ( globals::freq_band.find( *bi ) != globals::freq_band.end()
         && globals::freq_band[ *bi ].first >= f_lwr
         && globals::freq_band[ *bi ].second <= f_upr )
      {
	++n_complete_bands;
	if ( globals::freq_band[ *bi ].second > max_band_upr )
	  max_band_upr = globals::freq_band[ *bi ].second;
	}
  
  window_function_t window_function = WINDOW_HAMMING;	   
  if      ( param.has( "no-window" ) ) window_function = WINDOW_NONE;
  else if ( param.has( "hann" ) ) window_function = WINDOW_HANN;
  else if ( param.has( "hamming" ) ) window_function = WINDOW_HAMMING;
  else if ( param.has( "tukey50" ) ) window_function = WINDOW_TUKEY50;
  
  const bool segment_median = ! param.yesno( "segment-mean" );
  const bool epoch_median = ! param.yesno( "epoch-mean" ); 
  
  const int converter = param.has( "fast" ) ? SRC_LINEAR : SRC_SINC_FASTEST ;

  std::vector<double> slope_range(2);
  slope_range[0] = f_lwr;
  slope_range[1] = f_upr;
  const double slope_outlier = 2 ; 

  const double fmin = f_lwr / h_max;
  const double fmax = f_upr * h_max;

  

  logger << "  specified frequency range is " << f_lwr << " - " << f_upr << " Hz\n";
  logger << "  full evaluated frequency range given h_max = " << h_max
	 << " is " << fmin << " - " << fmax << " Hz\n";

  bool problem = false;
  for (int s=0; s<ns; s++)
    {
      if ( edf.header.is_annotation_channel( signals(s) ) ) continue;

      if ( fmax > Fs[s] / 2.0 )
	{
	  logger << "  for " << signals.label(s) << ", Nyquist = " << Fs[s] / 2.0
		 << " Hz is less than implied upper evaluated of " << h_max << " * " << f_upr << " = " << fmax << " Hz\n";
	  problem = true;
	}
      
    }

  if ( problem )
    logger << "  *** warning *** evaluated frequency range exceeds Nyquist for one or more signals\n";
  

  //
  // Caching
  //

  const bool cache_data = param.has( "cache" );

  const std::string cache_name = cache_data ? param.requires( "cache" ) : "" ;

  const bool cache_epochs = param.has( "cache-epochs" );

  cache_t<double> * cache = NULL ;

  if ( cache_data )
    cache = edf.timeline.cache.find_num( cache_name );

  //
  // Iterate over signals
  //

  for (int s=0; s<ns; s++)
    {

      //
      // Skip non-data channels
      //

      if ( edf.header.is_annotation_channel( signals(s) ) ) continue;

      const bool bands_defined = band_output
        && n_complete_bands > 0 && Fs[s] >= 2 * max_band_upr;
      if ( band_output && ! bands_defined )
        logger << "  skipping IRASA band-level output for " << signals.label(s)
               << ": SR=" << Fs[s] << "Hz insufficient for configured bands up to "
               << max_band_upr << "Hz\n";

      writer.level( signals.label(s) , globals::signal_strat );

      //
      // Get data
      //

      slice_t slice( edf , signals(s) , edf.timeline.wholetrace() );
      
      const std::vector<double> * d = slice.pdata();

      const std::vector<uint64_t> * tp = slice.ptimepoints();

      const int ne = edf.timeline.first_epoch();
	    
      //
      // analysis 
      //

      irasa_t irasa( edf , param, *d , *tp , Fs[s] , edf.timeline.epoch_length(), ne, h_min, h_max, h_cnt , f_lwr, f_upr ,
		     segment_sec , overlap_sec , converter , epoch_lvl_output , bands_defined && epoch_lvl_output , logout , slope_range , slope_outlier ,
		     window_function , segment_median , epoch_median , cache , cache_epochs , silent , calc_dynamics , threads );
      

      if ( irasa.n == 0 ) continue;
      
      //
      // output
      //
      
      for (int f=0; f<irasa.n; f++)
	{
	  writer.level( irasa.frq[f] , globals::freq_strat );

	  if ( ! silent ) 
	    {
	      if ( logout )	    
		writer.value( "LOGF" , log( irasa.frq[f] ) );
	      
	      writer.value( "APER" , irasa.aperiodic[f] );
	      if ( logout )
		{
		  // The periodic residual can be non-positive, so its dB power is
		  // only defined when the raw residual is strictly positive.
		  if ( irasa.periodic_raw[f] > 0 )
		    writer.value( "PER_DB" , 10 * log10( irasa.periodic_raw[f] ) );
		  writer.value( "PER_EXCESS_DB" , irasa.periodic[f] );
		}
	      else
		writer.value( "PER" , irasa.periodic[f] );
	    }
	  
	  if ( cache_data )
	    {
	      cache->add( ckey_t( "APER" , writer.faclvl() ) , irasa.aperiodic[f] );
	      cache->add( ckey_t( "PER" , writer.faclvl() ) , irasa.periodic[f] );
	    }
	  
	}
      writer.unlevel( globals::freq_strat );

      // Integrate the raw IRASA component spectra using the same helper as PSD.
      // The periodic component is deliberately signed: clipping negative residual
      // bins would bias the band estimate upwards.
      if ( bands_defined )
	{
	  bandaid_t aper_bands, per_bands, psd_bands;
	  aper_bands.calc_bandpower( irasa.frq , irasa.aperiodic_raw );
	  per_bands.calc_bandpower( irasa.frq , irasa.periodic_raw );
	  psd_bands.calc_bandpower( irasa.frq , irasa.original_raw );

	  for (std::vector<frequency_band_t>::const_iterator bi = aper_bands.bands.begin();
	       bi != aper_bands.bands.end(); ++bi)
	    {
	      const freq_range_t & range = globals::freq_band[ *bi ];
	      if ( range.first < f_lwr || range.second > f_upr ) continue;
	      const double aper = aper_bands.fetch( *bi );
	      const double per = per_bands.fetch( *bi );
	      const double psd = psd_bands.fetch( *bi );

	      writer.level( globals::band( *bi ) , globals::band_strat );
	      if ( ! silent )
		{
		  if ( logout )
		    {
		      if ( psd > 0 ) writer.value( "PSD" , 10 * log10( psd ) );
		      if ( aper > 0 ) writer.value( "APER" , 10 * log10( aper ) );
		      if ( per > 0 ) writer.value( "PER_DB" , 10 * log10( per ) );
		      if ( psd > 0 && aper > 0 )
			writer.value( "PER_EXCESS_DB" , 10 * log10( psd / aper ) );
		    }
		  else
		    {
		      writer.value( "PSD" , psd );
		      writer.value( "APER" , aper );
		      writer.value( "PER" , per );
		    }
		}
	    }
	  writer.unlevel( globals::band_strat );
	}

      //
      // spectral slope?
      //
      
      bool okay = spectral_slope_helper( irasa.aperiodic_raw , 
					 irasa.frq ,
					 slope_range ,
					 slope_outlier ,
					 true );
      
      // next signal
    }

  writer.unlevel( globals::signal_strat );

}


irasa_t::irasa_t( edf_t & edf ,
		  param_t & param , 
		  const std::vector<double> & d ,
		  const std::vector<uint64_t> & tp ,
		  const double sr ,
		  const double epoch_sec,
		  const int ne, 
		  const double h_min ,
		  const double h_max ,
		  const int h_cnt ,
		  const double f_lwr,
		  const double f_upr ,
		  const double segment_sec , 
		  const double overlap_sec ,
		  const int converter, 
		  const bool epoch_lvl_output ,
		  const bool epoch_band_output ,
		  const bool logout ,
		  const std::vector<double> & slope_range , 
		  const double slope_outlier ,
		  const int window_function ,
		  const bool segment_median ,
		  const bool epoch_median , 
		  cache_t<double> * cache , 
		  const bool cache_epochs , 
		  const bool silent ,
		  const bool calc_dynamics ,
		  const int threads )
{
  
  const double h_inc = ( h_max - h_min ) / (double)(h_cnt-1);
  
  const int orig_epoch_smps = sr * epoch_sec;

  const int segment_points = segment_sec * sr;
  
  const int noverlap_points  = overlap_sec * sr;

  const int n_orig = d.size();

  //
  // Epochs: map each (unmasked) epoch to its first sample in the whole
  // trace, from its start time (so masks, epoch offsets and gaps are
  // respected); skip any epoch without a full, contiguous span of samples
  //

  std::vector<int> epochs;
  std::vector<long> epoch_start;
  int n_skipped = 0;

  edf.timeline.first_epoch();
  while ( true )
    {
      const int epoch = edf.timeline.next_epoch();
      if ( epoch == -1 ) break;
      const interval_t interval = edf.timeline.epoch( epoch );
      const long i0 = std::lower_bound( tp.begin() , tp.end() , interval.start ) - tp.begin();
      if ( i0 + orig_epoch_smps > n_orig || tp[ i0 + orig_epoch_smps - 1 ] >= interval.stop )
	{
	  ++n_skipped;
	  continue;
	}
      epochs.push_back( epoch );
      epoch_start.push_back( i0 );
    }

  if ( n_skipped )
    logger << "  skipping " << n_skipped << " epoch(s) without a complete span of "
	   << orig_epoch_smps << " contiguous samples\n";

  const int ne_used = epochs.size();

  n = 0;
  
  if ( ne_used == 0 )
    {
      logger << "  no complete epochs to analyse\n";
      return;
    }

   
  //
  // Welch parameters: the number of segments implied for the original
  // epoch is also used for each up/down-sampled version (the segment
  // increment then scales with the length of the resampled epoch)
  //

  const int noverlap_segments = floor( ( orig_epoch_smps - noverlap_points)
				       / (double)( segment_points - noverlap_points ) );

  //
  // Original epochs: PSD per epoch, keeping only bins in [f_lwr,f_upr]
  // (n bins, starting at bin klo); medians are only needed up to klo+n
  //
  // note: epochs are not mean-centred here (as previously: the former
  // MiscMath::centre( x ) calls returned a centred copy that was discarded)
  //

  int klo = -1;
  std::vector<double> orig_psd;  // ne_used x n

  {
    std::vector<double> x( orig_epoch_smps );
    int median_bins = -1;
    for (int ec=0; ec<ne_used; ec++)
      {
	const long i0 = epoch_start[ ec ];
	for (int i=0; i<orig_epoch_smps; i++)
	  x[i] = d[ i0 + i ] ;

	PWELCH pwelch( x , sr , segment_sec , noverlap_segments ,
		       (window_function_t)window_function , segment_median ,
		       false , false , false , true , median_bins );

	if ( ec == 0 )
	  {
	    for (int i=0; i<pwelch.psd.size() ; i++)
	      if ( pwelch.freq[ i ] >= f_lwr && pwelch.freq[ i ] <= f_upr )
		{
		  if ( klo == -1 ) klo = i;
		  frq.push_back( pwelch.freq[ i ] );
		}
	    n = frq.size();
	    if ( n == 0 )
	      {
		logger << "  no frequency bins between " << f_lwr << " and " << f_upr << " Hz\n";
		return;
	      }
	    median_bins = klo + n;
	    orig_psd.resize( (size_t)ne_used * n );
	  }

	for (int k=0; k<n; k++)
	  orig_psd[ (size_t)ec * n + k ] = pwelch.psd[ klo + k ];
      }
  }

  
  //
  // Up/down-sampled versions, one h at a time (each resampling the whole
  // trace, then all epochs): per epoch and bin, the geometric mean of the
  // up and down PSDs.  Each h is independent, so can run in parallel
  // (workers only compute: all output is written below, in order)
  //

  std::vector<std::vector<double> > updown( h_cnt );  // h x ( ne_used x n )

  auto process_h = [&]( const int hi )
  {
    const double h = h_min + hi * h_inc;

    const std::vector<double> hup = dsptools::resample( &d , sr , sr * h , converter );
    const std::vector<double> hdown = dsptools::resample( &d , sr , sr / h , converter );

    // epoch length in the resampled signals (whole samples; the small
    // offset guards against e.g. 4031.9999 for an exact 4032)
    const double up_ratio = ( sr * h ) / sr;
    const double down_ratio = ( sr / h ) / sr;
    const int up_smps = (int)floor( orig_epoch_smps * up_ratio + 1e-6 );
    const int down_smps = (int)floor( orig_epoch_smps * down_ratio + 1e-6 );

    std::vector<double> & ud = updown[ hi ];
    ud.resize( (size_t)ne_used * n );

    std::vector<double> up1( up_smps ) , down1( down_smps );

    for (int ec=0; ec<ne_used; ec++)
      {
	const long i0 = epoch_start[ ec ];

	// this epoch's start in the resampled signals (clamped at the end)
	const long up_i0 = std::min( (long)lround( i0 * up_ratio ) , (long)hup.size() - up_smps );
	const long down_i0 = std::min( (long)lround( i0 * down_ratio ) , (long)hdown.size() - down_smps );

	for (int i=0; i<up_smps; i++)
	  up1[i] = hup[ up_i0 + i ];

	for (int i=0; i<down_smps; i++)
	  down1[i] = hdown[ down_i0 + i ];

	PWELCH up_pwelch( up1 , sr , segment_sec , noverlap_segments ,
			  (window_function_t)window_function , segment_median ,
			  false , false , false , true , klo + n );

	PWELCH down_pwelch( down1 , sr , segment_sec , noverlap_segments ,
			    (window_function_t)window_function , segment_median ,
			    false , false , false , true , klo + n );

	for (int k=0; k<n; k++)
	  ud[ (size_t)ec * n + k ] = sqrt( up_pwelch.psd[ klo + k ] * down_pwelch.psd[ klo + k ] );
      }
  };

  const int nthreads = std::max( 1 , std::min( threads , h_cnt ) );

  if ( nthreads == 1 )
    {
      for (int hi=0; hi<h_cnt; hi++)
	process_h( hi );
    }
  else
    {
      std::atomic<int> next_h( 0 );
      std::vector<std::exception_ptr> errors( nthreads );
      std::vector<std::thread> pool;
      for (int t=0; t<nthreads; t++)
	pool.emplace_back( [&,t]() {
	  try
	    {
	      while ( true )
		{
		  const int hi = next_h++;
		  if ( hi >= h_cnt ) break;
		  process_h( hi );
		}
	    }
	  catch ( ... ) { errors[t] = std::current_exception(); }
	} );
      for (auto & th : pool) th.join();
      for (auto & e : errors) if ( e ) std::rethrow_exception( e );
    }

  
  //
  // track epoch level stats, to get mean/median at the end
  //
  
  std::vector<std::vector<double> > apers( n ), apers_raw( n ), pers( n ), pers_raw( n ), psds_raw( n );

  periodic.resize( n );
  periodic_raw.resize( n );
  aperiodic.resize( n );
  aperiodic_raw.resize( n );
  original_raw.resize( n );

  //
  // dynamics?
  //

  qdynam_t qd;
  if ( calc_dynamics )
    qd.init( edf , param ); 
    
  //
  // Combine, epoch-wise
  //

  std::vector<double> du( h_cnt );
  
  for (int ec = 0; ec < ne_used ; ec++)
    {
      
      const int epoch = epochs[ ec ];
      
      //
      // take median for each frequency
      //

      int cnt = 0;

      // verbose, epoch level output?
      if ( epoch_lvl_output || cache_epochs )
	writer.epoch( edf.timeline.display_epoch( epoch ) );

	  // get main statistics for this epoch
	  std::vector<double> aper_spectrum, per_spectrum, psd_spectrum, aper_frq;

      for (int k=0; k<n; k++)
	{
	  const double opsd = orig_psd[ (size_t)ec * n + k ];
	    {
	      
	      for (int hi=0; hi<h_cnt; hi++) du[hi] = updown[hi][ (size_t)ec * n + k ];

	      double aper = MiscMath::median( du , true ) ;
	      double per = opsd - aper ;
	      
	      const bool okay = aper > 0 &&  opsd > 0 ;

	      double log_aper, log_per;
	      
	      if ( ( calc_dynamics || logout ) && okay )
		{
		  log_aper = 10 * log10( aper );
                  log_per = 10 * log10( opsd ) - log_aper;
		}
	      
	      // verbose, epoch level output? (or pass to qdynam_t?)
	      if ( epoch_lvl_output || cache_epochs || calc_dynamics )
		{		            
		  
		  writer.level( frq[ k ] , globals::freq_strat );
		  
		  if ( epoch_lvl_output )
			{

			  // for epoch-level slope (below) [ always raw PSD ]
			  aper_frq.push_back( frq[ k ] );
			  aper_spectrum.push_back( aper );
			  per_spectrum.push_back( per );
			  psd_spectrum.push_back( opsd );
		  
		      if ( ! silent ) 
			{
			  if ( logout )
			    {
			      if ( okay )
				{
				  if ( per > 0 )
				    writer.value( "PER_DB" , 10 * log10( per ) );
				  writer.value( "PER_EXCESS_DB" , log_per );
				  writer.value( "APER" , log_aper );
				}
			    }
			  else
			    {
			      writer.value( "PER" , per );
			      writer.value( "APER" , aper );
			    }
			}
		    }

		  //
		  // dynamics?
		  //

		  if ( calc_dynamics && okay )
		    {
		      const int e = edf.timeline.display_epoch( epoch ) - 1;
		      qd.add( writer.faclvl_notime() , "APER" , e  , log_aper );
		      qd.add( writer.faclvl_notime() , "PER" , e  , log_per );
		    }
		  
		  //
		  // add epoch level data to cache 
		  //

		  if ( cache_epochs ) 
		    {
		      cache->add( ckey_t( "APER" , writer.faclvl() ) , aper );
		      cache->add( ckey_t( "PER" , writer.faclvl() ) , per );
		    }

		}
	    	      

	      //
	      // track for average over all 
	      //
	      
	      if ( logout )
		{
		  if ( okay )
		    {
		      apers[ cnt ].push_back( log_aper );
		      apers_raw[ cnt ].push_back( aper );
		      pers[ cnt ].push_back( log_per );
		    }
		  pers_raw[ cnt ].push_back( per );
		  psds_raw[ cnt ].push_back( opsd );
		}
	      else
		{
		  apers[ cnt ].push_back( aper ); 
		  apers_raw[ cnt ].push_back( aper );
		  pers[ cnt ].push_back( per ) ;
		  pers_raw[ cnt ].push_back( per );
		  psds_raw[ cnt ].push_back( opsd );
		}
	      
	      ++cnt;
	    }
	}
      
      
      if ( epoch_lvl_output || cache_epochs || calc_dynamics )
	writer.unlevel( globals::freq_strat );

      if ( epoch_band_output )
	{
	  bandaid_t aper_bands, per_bands, psd_bands;
	  aper_bands.calc_bandpower( aper_frq , aper_spectrum );
	  per_bands.calc_bandpower( aper_frq , per_spectrum );
	  psd_bands.calc_bandpower( aper_frq , psd_spectrum );

	  for (std::vector<frequency_band_t>::const_iterator bi = aper_bands.bands.begin();
	       bi != aper_bands.bands.end(); ++bi)
	    {
	      const freq_range_t & range = globals::freq_band[ *bi ];
	      if ( range.first < f_lwr || range.second > f_upr ) continue;
	      const double aper = aper_bands.fetch( *bi );
	      const double per = per_bands.fetch( *bi );
	      const double psd = psd_bands.fetch( *bi );

	      writer.level( globals::band( *bi ) , globals::band_strat );
	      if ( ! silent )
		{
		  if ( logout )
		    {
		      if ( psd > 0 ) writer.value( "PSD" , 10 * log10( psd ) );
		      if ( aper > 0 ) writer.value( "APER" , 10 * log10( aper ) );
		      if ( per > 0 ) writer.value( "PER_DB" , 10 * log10( per ) );
		      if ( psd > 0 && aper > 0 )
			writer.value( "PER_EXCESS_DB" , 10 * log10( psd / aper ) );
		    }
		  else
		    {
		      writer.value( "PSD" , psd );
		      writer.value( "APER" , aper );
		      writer.value( "PER" , per );
		    }
		}
	    }
	  writer.unlevel( globals::band_strat );
	}
      

      //
      // spectral slope
      //
      
      if ( epoch_lvl_output ) 
	{
	  bool okay = spectral_slope_helper( aper_spectrum , 
					     aper_frq , 
					     slope_range ,
					     slope_outlier ,
					     true );	  
	}

            
    }
  
  if ( epoch_lvl_output )
    writer.unepoch();
  
  //
  // average
  //

  for (int i=0; i<n; i++)
    {
      periodic[i] = epoch_median ? MiscMath::median( pers[i] ) : MiscMath::mean( pers[i] );
      periodic_raw[i] = epoch_median ? MiscMath::median( pers_raw[i] ) : MiscMath::mean( pers_raw[i] );
      aperiodic[i] = epoch_median ? MiscMath::median( apers[i] ) : MiscMath::mean( apers[i] );
      aperiodic_raw[i] = epoch_median ? MiscMath::median( apers_raw[i] ) : MiscMath::mean( apers_raw[i] );
      original_raw[i] = epoch_median ? MiscMath::median( psds_raw[i] ) : MiscMath::mean( psds_raw[i] );
    }

  //
  // dynamics?
  //

  if ( calc_dynamics )
    qd.proc_all();
  
}
