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

#include "resample.h"
#include "resample-poly.h"
#include <iostream>

#include "param.h"
#include "edf/edf.h"
#include "edf/slice.h"

#include "helper/helper.h"
#include "helper/logger.h"

extern logger_t logger;


int dsptools::converter( const std::string & m )
{
  if ( m == "best" ) return SRC_SINC_BEST_QUALITY;
  if ( m == "medium" ) return SRC_SINC_MEDIUM_QUALITY;
  if ( m == "fastest" ) return SRC_SINC_FASTEST;  // default                                                                                           
  if ( m == "zoh" || m == "ZOH" ) return SRC_ZERO_ORDER_HOLD;
  if ( m == "linear" ) return SRC_LINEAR;
  return 0;
}

std::string dsptools::converter( int m )
{
  if ( m == SRC_SINC_BEST_QUALITY ) return "best";
  if ( m == SRC_SINC_MEDIUM_QUALITY ) return "medium";
  if ( m == SRC_SINC_FASTEST ) return "fastest";
  if ( m == SRC_ZERO_ORDER_HOLD ) return "ZOH";
  if ( m == SRC_LINEAR ) return "linear";
  return "?";
}


std::vector<double> dsptools::resample( const std::vector<double> * d , 
					double sr1 , double sr2 ,
					int converter )
{
  // nothing to do
  if ( sr1 == sr2 ) return *d;

  int n = d->size();
  std::vector<float> f( n );
  for (int i=0;i<n;i++) f[i] = (*d)[i];

  double ratio = sr2 / sr1;
  const int n2 = n * ratio;

  const int n_in = n;

  auto too_short = [&]( long produced ) {
    Helper::halt( "resample(): input too short to resample from " + Helper::dbl2str( sr1 )
		  + " to " + Helper::dbl2str( sr2 ) + " Hz (" + Helper::int2str( n_in ) + " input samples, "
		  + Helper::int2str( (int)produced ) + " of " + Helper::int2str( n2 ) + " output samples produced)" );
  };

  // no output samples at all (empty or very short input); halt() only
  // returns when not bailing (e.g. lunaR)
  if ( n2 <= 0 )
    {
      too_short( 0 );
      return std::vector<double>();
    }

  std::vector<float> f2;

  //
  // Default: polyphase evaluation of the same sinc filter
  // (dsp/resample-poly.cpp); legacy-resample=T uses libsamplerate directly.
  // Inputs see the same 10 trailing zeros as the libsamplerate path below.
  //

  poly_status ps = poly_status::declined;
  if ( ! globals::legacy_resample )
    ps = resample_poly( f , n + 10 , ratio , n2 , converter , f2 );

  // declined, or libsamplerate would stop early: run libsamplerate itself,
  // which then reports the short output below (one place to halt)
  if ( ps != poly_status::done )
    {
      f2.assign( n2 , 0 );

      // pad a little at end (probably not necessary)
      for (int i=0;i<10;i++)
	{
	  ++n;
	  f.push_back(0);
	}

      SRC_DATA src;
      src.data_in = &(f[0]);
      src.input_frames = n;
      src.data_out = &(f2[0]);
      src.output_frames = n2;
      src.src_ratio = ratio;

      //  int r = src_simple( &src, SRC_SINC_FASTEST , 1 );
      int r = src_simple( &src, converter , 1 );

      // problem?
      if ( r )
	{
	  logger << src_strerror ( r ) << "\n";
	  Helper::halt( std::string( "problem in resample() from " ) + Helper::dbl2str( sr1 ) + " to " + Helper::dbl2str( sr2 ) + " Hz: " + src_strerror( r ) );
	}

      // libsamplerate can stop early (e.g. extreme downsampling of short
      // inputs) while reporting success: do not return zero-filled samples
      if ( src.output_frames_gen < n2 ) too_short( src.output_frames_gen );
    }

  std::vector<double> out( n2 );
  for (int i=0;i<n2;i++) out[i] = f2[i];

  return out;
}


void dsptools::resample_channel( edf_t & edf , const int s , const double nsr , const int converter )
{
  
  // s is in 0..ns space  (not 0..ns_all)  

  if ( edf.header.is_annotation_channel(s) ) return;
    
  //
  // Original sample rate 
  //
  
  const double Fs = edf.header.sampling_freq(  s ) ;
  
  // already done?
  if ( Fs == nsr ) return; 


  //
  // Ouput
  //

  logger << "  resampling channel " << edf.header.label[ s ] << " from sample rate " << Fs << " to " << nsr << "\n";
  
  //
  // Pull entire signals out
  //

  interval_t interval = edf.timeline.wholetrace();

  slice_t slice( edf , s , interval );

  const std::vector<double> * d = slice.pdata();

  //
  // Resample to new SR
  //
  
  std::vector<double> resampled = resample( d , Fs , nsr , converter );

  // 
  // Ensure that resultant signal is the exact correct length 
  //
  
  resampled.resize( edf.header.nr * edf.header.record_duration * nsr , 0 ); // i.e. zero-pad if necessary


  //
  // Update EDF header with new sampling rate
  //
  
  // note: the EDF header also contains n_samples_all[], which is mapped against the contents of the EDF, 
  // rather than the set of selected signals.   This should stay as is, in any case, i.e. it is only used 
  // to know how to skip signals when reading the EDF, i.e. and this won't change.
  
  edf.header.n_samples[ s ] = nsr * edf.header.record_duration ;
  
  //
  // Place back
  //

  edf.update_signal( s , &resampled );

}



void dsptools::resample_channel( edf_t & edf , param_t & param )
{
  
  std::string signal_label = param.requires( "sig" );
  signal_list_t signals = edf.header.signal_list( signal_label );      
  std::vector<double> Fs = edf.header.sampling_freq( signals );

  // new sampling rate for all channels
  double sr = param.requires_dbl( "sr" );

  // only downsample?
  const bool downsample_only = param.has( "downsample" );
  
  // upsample only if above this threshold? (default 0 , i.e. do all) 
  const int upsample_if = param.has( "upsample-if" ) ? param.requires_int( "upsample-if" ) : 0 ; 
  
  const int ns = signals.size();

  int converter = SRC_SINC_FASTEST;

  if      ( param.has( "best" ) ) converter = SRC_SINC_BEST_QUALITY;
  else if ( param.has( "medium" ) )  converter = SRC_SINC_MEDIUM_QUALITY;
  else if ( param.has( "zoh" ) )  converter = SRC_ZERO_ORDER_HOLD;
  else if ( param.has( "fastest" ) ) converter = SRC_SINC_FASTEST;
  else if ( param.has( "linear" ) )  converter = SRC_LINEAR;
  
  if ( param.has( "method" ) )
    {
      if      ( param.value( "method" ) == "best" ) converter = SRC_SINC_BEST_QUALITY;
      else if ( param.value( "method" ) == "medium" ) converter = SRC_SINC_MEDIUM_QUALITY;
      else if ( param.value( "method" ) == "zoh" ) converter = SRC_ZERO_ORDER_HOLD;
      else if ( param.value( "method" ) == "fastest" ) converter = SRC_SINC_FASTEST;
      else if ( param.value( "method" ) == "linear" ) converter = SRC_LINEAR;
      else Helper::halt( "did not recognize method " + param.value( "method" ) );
    }

  //
  // one-line summary of what will be done
  //

  {
    const bool sinc = converter == SRC_SINC_FASTEST
      || converter == SRC_SINC_MEDIUM_QUALITY
      || converter == SRC_SINC_BEST_QUALITY;

    const std::string mname = dsptools::converter( converter );

    logger << "  resampling to " << sr << " Hz, method=" << mname
	   << ( sinc ? " (sinc filter)" : "" ) << ", ";

    if ( ! sinc )
      logger << "via libsamplerate\n";
    else if ( globals::legacy_resample )
      logger << "via libsamplerate (legacy-resample=T)\n";
    else
      {
	// channels downsampled >16x go to libsamplerate (see resample-poly.cpp)
	int nlegacy = 0;
	for (int s=0;s<ns;s++) if ( Fs[s] > 16.0 * sr ) ++nlegacy;
	logger << "via polyphase";
	if ( nlegacy ) logger << " (libsamplerate for " << nlegacy << " channel(s) downsampled >16x)";
	logger << "\n";
      }
  }

  for (int s=0;s<ns;s++)
    {

      // RESAMPLE sr=128 downsample upsample-if=100

      bool do_resample = true;

      // default: always resample (from SR0 -> SR1) 
      //  unless 'downsample' in which case only reduce sample rates (i.e. lower rates stay as is)
      //   unless 'upsample-if=X' in which case, if SR0 >= X then resample (which might entail upsampling, i.e. 100 -> 128 Hz) 
      
      // do not upsample: (downsample) 
      if ( downsample_only && sr >= Fs[s] ) do_resample = false;
      
      // unless in special range (upsample-if)
      if ( upsample_if && ! do_resample )
	if ( Fs[s] >= upsample_if )
	  do_resample= true;
      
      if ( do_resample ) 
	resample_channel( edf , signals(s) , sr , converter );
    }

}





void dsptools::resample_channel_zoh( edf_t & edf , param_t & param )
{
  
  std::string signal_label = param.requires( "sig" );
  const bool no_annotations = true;  
  signal_list_t signals = edf.header.signal_list( signal_label , no_annotations );
  std::vector<double> Fs = edf.header.sampling_freq( signals );
  const int ns = signals.size();
  if ( ns == 0 ) return;

  // only do ZOH for samples with original SR less than this value (e.g. 1 Hz)
  //  i.e. to take 1/N Hz signals and ZOH upsample by a factor of N 

  const double osr = param.has( "osr" ) ? param.requires_dbl( "osr" ) : 0 ;
  if ( osr < 0 ) Helper::halt( "expecting osr >= 0, but found: " + Helper::dbl2str( osr ) );

  const bool hard_fail = param.has( "halt" );
  
  // new sampling rate for all channels                                                                                                       
  int nsr = param.requires_int( "sr" );
  
  for (int s=0; s<ns; s++)
    {
      // skip this signal?
      if ( osr > 0 && Fs[s] >= osr ) continue;

      double x1 =  nsr / Fs[s] ;
      int    i1 =  floor( x1 );

      // a valid conversion (i.e. integer factor)
      if ( nsr < Fs[s] || fabs( x1-i1 ) > 0.000001 ) 
	{

	  logger << "  cannot resample from " <<  Fs[s] << " to " << nsr << " for " << edf.header.label[ signals(s) ] << "\n";
	  
	  if ( hard_fail ) 
	    Helper::halt( "ZOH requires that new sample rate is a positive integer multiple of the old sample rate");      
	  else
	    continue;
	}

      const int fac = nsr / Fs[s] ;
      
      logger << "  resampling channel " << edf.header.label[ signals(s) ]
	     << " from sample rate " << Fs[s] << " to " << nsr << "\n";
      
      // Pull entire signals out
      
      interval_t interval = edf.timeline.wholetrace();
      
      slice_t slice( edf , signals(s) , interval );

      const std::vector<double> * d = slice.pdata();
      const int n = d->size();
      
      // Resample to new SR, simple ZOH

      std::vector<double> resampled;
      for (int i=0; i<n; i++)
	for (int r=0; r<fac; r++)
	  resampled.push_back( (*d)[i] );

      
      // Update EDF header with new sampling rate
      
      // note: the EDF header also contains n_samples_all[], which is mapped against the contents of the EDF, 
      // rather than the set of selected signals.   This should stay as is, in any case, i.e. it is only used 
      // to know how to skip signals when reading the EDF, i.e. and this won't change.
      
      edf.header.n_samples[ signals(s) ] = nsr * edf.header.record_duration ;

      // Place back
      
      edf.update_signal_retain_range( signals(s) , &resampled );

      // next signal
    }
}


void dsptools::fix_sampling( edf_t & edf , param_t & param )
{
  // this is for cases where there is an incorrect sample rate per EDF
  // record, e.g. as may happen with strange EDF record sizes

  // e.g. one case recently encountered:
  //   record duration = 13.79
  //   sample per rec  = 41
  //   implies 2.97317 Hz sample rate

  // --> we want to have integer number of samples per record and
  //     integer sampling rate
  
  
}


