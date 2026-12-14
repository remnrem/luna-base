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

#include "fir.h"
#include "dsp/filter-signal.h"

#include "helper/helper.h"
#include "helper/logger.h"
#include "fftw/fftwrap.h"
#include "db/db.h"
#include "param.h"

#include "edf/slice.h"
#include "edf/edf.h"
#include "dsp/ngaus.h"
#include "dsp/conv.h"

#include <algorithm>
#include <iomanip>
#include <limits>
#include <optional>
#include <set>
#include <sstream>

extern logger_t logger;

extern writer_t writer;

static constexpr std::size_t max_fir_fft_size = 1u << 30;

static int fir_fft_length( std::size_t samples , std::size_t tail , std::size_t block_size )
{
  const auto padded = std::min( samples , block_size + tail ) + tail;
  if ( padded > max_fir_fft_size ) Helper::halt( "FIR FFT length exceeds supported range" );
  return MiscMath::nextpow2( padded );
}


fir_impl_t::fir_impl_t( const std::vector<double> & coefs_ ) 
{
  count = 0;
  length = coefs_.size();
  coefs = coefs_;
  delayLine.resize( length );
  
  // expecting a linear-phase FIR with odd number of coefficients
  if ( coefs.size() % 2 != 1 ) Helper::halt( "expecting an odd number of taps in FIR, but found " + Helper::int2str( (int)coefs.size() ) );
  int del = ( coefs.size() - 1 ) / 2 ;
  
  double checksum = 0;
  for (int i=0;i<del;i++)
    checksum += fabs( coefs[i] - coefs[ coefs.size() - 1 - i ] );
  if ( checksum > 1e-8 ) Helper::halt( "problem in filter" );
  
}



void dsptools::design_fir( param_t & param )
{
  
  // assume this is called only by --fir option, and so we need to set this
  
  int fs = param.requires_int( "fs" );

  const bool use_ngaus = param.has( "ngaus" );
  
  bool use_kaiser = param.has( "tw" ) && param.has( "ripple" );

  // ntaps = order + 1
  // order should be even, ntaps should be odd
  bool fixed_order = param.has( "order" );
  bool from_file = param.has( "file" );

  //
  // adjust upper frequency given Nyquist  
  //

  const double nyquist_fix = param.has( "fix-nyquist" ) ? param.requires_dbl( "fix-nyquist" ) : 0 ; 

  const double nyquist = fs / (double)2.0;

  if ( nyquist_fix > nyquist ) Helper::halt( "fix-nyquist (" + Helper::dbl2str( nyquist_fix ) + " Hz) cannot be greater than the actual Nyquist (" + Helper::dbl2str( nyquist ) + " Hz)" );

  if ( use_ngaus )
    {
      std::vector<double> npar = param.dblvector( "ngaus" );
      if ( npar.size() != 2 ) Helper::halt( "expecting ngaus=<freq>,<fwhm> (2 values), but found " + Helper::int2str( (int)npar.size() ) );

      int n = param.has( "n" ) ? param.requires_int( "n" ) : 0;
      if ( n <= 0 )
	{
	  if ( param.has( "dur" ) )
	    {
	      const double dur = param.requires_dbl( "dur" );
	      if ( dur <= 0 ) Helper::halt( "expecting dur > 0, but found: " + Helper::dbl2str( dur ) );
	      n = (int)std::llround( dur * (double)fs );
	    }
	  else
	    n = 2048;
	}
      if ( n < 2 ) Helper::halt( "expecting n >= 2, but found: " + Helper::int2str( (int)n ) );

      logger << " designing narrow Gaussian filter, f=" << npar[0] << "Hz, fwhm=" << npar[1]
	     << "Hz, fs=" << fs << ", n=" << n << "\n";
      design_ngaus( fs , npar[0] , npar[1] , n );
      return;
    }
  
  //
  // read filter coefficients from a file, and analyse
  //
  
  if ( from_file )
    {
      std::vector<double> fc;
      std::string fir_file = param.value( "file" );
      if ( ! Helper::fileExists( fir_file ) ) Helper::halt( "could not find " + fir_file );
      std::ifstream IN1 = LunaIO::open_ifstream( fir_file , std::ios::in );
      while ( ! IN1.eof() )
	{
	  double c;
	  IN1 >> c;
	  if ( IN1.eof() ) break;
	  fc.push_back( c );
	}
      IN1.close();
      std::string label = fir_file;
      fir_t fir;
      fir.outputFFT( label , fc , fs );
      return;
    }


  //
  // Get key parameters
  //
  
  if ( use_kaiser == fixed_order )
    Helper::halt( "must specify either Kaiser window format or fixed FIR order" );

  // allow separate high+low pass filters
  std::vector<double> ripple, tw;
  if ( use_kaiser )
    {
      ripple = param.dblvector( "ripple" ) ;
      tw = param.dblvector( "tw" );
    }
  bool kaiser_high_and_low = ripple.size() == 2 && tw.size() == 2;

  
  
  int order = fixed_order ? param.requires_int( "order" ) : 0 ;  
  
  double f1 , f2;

  //fir_t::windowType window = fir_t::HAMMING;
  fir_t::windowType window = fir_t::HAMMING;
  if ( param.has( "rectangular" ) ) window = fir_t::RECTANGULAR;
  else if ( param.has( "bartlett" ) ) window = fir_t::BARTLETT;
  else if ( param.has( "hann" ) ) window = fir_t::HANN;
  else if ( param.has( "blackman" ) ) window = fir_t::BLACKMAN;

  if ( param.has( "bandpass" ) )
    {
      std::vector<double> f = param.dblvector( "bandpass" );
      if ( f.size() != 2 ) Helper::halt( "expecting bandpass=f1,f2 (2 values), but found " + Helper::int2str( (int)f.size() ) );
      f1 = f[0];
      f2 = f[1];

      // clamp upper frequency
      if ( f2 > nyquist - nyquist_fix )
	f2 = nyquist - nyquist_fix;
      
      if ( use_kaiser )
	{

	  if ( kaiser_high_and_low )
	    {
	      logger << " designing bandpass filter, convolving highpass (" << f1 << "Hz, ripple="<< ripple[0]<<", tw="<< tw[0]<<")"
		     << " with lowpass ("<< f2 << "Hz, ripple="<< ripple[1]<<", tw="<< tw[1]<<")\n";
	      design_bandpass_fir( ripple[0], ripple[1] , tw[0], tw[1] , fs , f1, f2 , true );
	    }
	  else
	    {
	      logger << " designing bandpass filter, " << f1 << "-" << f2 << "Hz, ripple=" << ripple[0] << ", tw=" << tw[0] << ", fs=" << fs << "\n"; 
	      design_bandpass_fir( ripple[0] , tw[0] , fs , f1, f2 , true );
	    }
	}
      else
	{
	  logger << " designing bandpass filter, " << f1 << "-" << f2 << "Hz, order=" << order << ", fs=" << fs
		 << " with a " << fir_t::window( window ) << " window\n";
	  design_bandpass_fir( order , fs , f1, f2 , window , true ); 
	}

      return;

    }
  
      
  if ( param.has( "bandstop" ) )
    {
      std::vector<double> f = param.dblvector( "bandstop" );
      if ( f.size() != 2 ) Helper::halt( "expecting bandstop=f1,f2 (2 values), but found " + Helper::int2str( (int)f.size() ) );
      f1 = f[0];
      f2 = f[1];

      // clamp upper frequency                                                                                                     
      if ( f2 > nyquist - nyquist_fix )
        f2 = nyquist - nyquist_fix;
      
      if ( use_kaiser )
	{
	  logger << " designing bandstop filter, " << f1 << "-" << f2 << "Hz, ripple=" << ripple[0] << ", tw=" << tw[0] << ", fs=" << fs << "\n"; 
	  design_bandstop_fir( ripple[0] , tw[0] , fs , f1, f2 , true );
	}
      else
	{
	  logger << " designing bandstop filter, " << f1 << "-" << f2 << "Hz, order=" << order << ", fs=" << fs 
		 << " with a " << fir_t::window( window ) << " window\n";
	  design_bandstop_fir( order , fs , f1, f2 , window , true );
	}
      return;
    }
  
      
  if ( param.has( "lowpass" ) )
    {
      f1 = param.requires_dbl( "lowpass" );

      // clamp upper frequency                                                                                                     
      if ( f1 > nyquist - nyquist_fix )
        f1 = nyquist - nyquist_fix;
      
      if ( use_kaiser )
	{
	  logger << " designing lowpass filter, " << f1 << "Hz, ripple=" << ripple[0] << ", tw=" << tw[0] << ", fs=" << fs << "\n"; 
	  design_lowpass_fir( ripple[0] , tw[0] , fs , f1 , true );
	}
      else
	{
	  logger << " designing lowpass filter, " << f1 << "Hz, order=" << order << ", fs=" << fs 
		 << " with a " << fir_t::window( window ) << " window\n";
	  design_lowpass_fir( order , fs , f1 , window , true );	  
	}
      return;
    }

  
  if ( param.has( "highpass" ) )
    {
      f1 = param.requires_dbl( "highpass" );

      // clamp upper frequency                                                                                                     
      if ( f1 > nyquist - nyquist_fix )
        f1 = nyquist - nyquist_fix;

      if ( use_kaiser )
	{
	  logger << " designing highpass filter, " << f1 << "Hz, ripple=" << ripple[0] << ", tw=" << tw[0] << ", fs=" << fs << "\n"; 
	  design_highpass_fir( ripple[0] , tw[0] , fs , f1 , true );
	}
      else
	{
	  logger << " designing highpass filter, " << f1 << "Hz, order=" << order << ", fs=" << fs 
		 << " with a " << fir_t::window( window ) << " window\n";
	  design_highpass_fir( order , fs , f1 , window , true );
	}
      return;
    }
     
}
	  

void dsptools::design_ngaus( const double fs , const double f , const double fwhm , const int n )
{
  if ( fs <= 0 ) Helper::halt( "expecting fs > 0, but found: " + Helper::dbl2str( fs ) );
  if ( fwhm <= 0 ) Helper::halt( "expecting ngaus FWHM > 0, but found: " + Helper::dbl2str( fwhm ) );
  if ( f < 0 || f > fs / 2.0 ) Helper::halt( "expecting ngaus frequency between 0 and Nyquist (" + Helper::dbl2str( fs / 2.0 ) + " Hz), but found: " + Helper::dbl2str( f ) );
  if ( n < 2 ) Helper::halt( "expecting n >= 2, but found: " + Helper::int2str( (int)n ) );

  const std::string label = "ngaus_" + Helper::dbl2str( f ) + "_" + Helper::dbl2str( fwhm ) + "_" + Helper::int2str( n );

  writer.level( label , "FIR" );
  writer.value( "TYPE" , "NGAUS" );
  writer.value( "FS" , fs );
  writer.value( "N" , n );
  writer.value( "FC" , f );
  writer.value( "FWHM" , fwhm );

  const int idx0 = n / 2;

  std::vector<double> xx0( n , 0.0 );
  xx0[ idx0 ] = 1.0;
  std::vector<double> xx = narrow_gaussian_t::filter( xx0 , fs , f , fwhm );

  std::vector<double> xx1( n , 0.0 );
  for (int i = idx0; i < n; ++i) xx1[i] = 1.0;
  std::vector<double> ss = narrow_gaussian_t::filter( xx1 , fs , f , fwhm );

  const double p = 0.9999;
  const double aFrac = 0.005;
  const double minSec = 2.0;
  const double maxSec = 180.0;

  int minHalfWin = (int)std::llround( minSec * fs );
  int maxHalfWin = (int)std::llround( maxSec * fs );

  double Etot = 0.0;
  for (double v : xx) Etot += v * v;
  const double target = p * Etot;

  double Eacc = xx[ idx0 ] * xx[ idx0 ];
  int w_energy = 0;
  while ( Eacc < target &&
	  w_energy < maxHalfWin &&
	  (idx0 - (w_energy+1)) >= 0 &&
	  (idx0 + (w_energy+1)) < n )
    {
      ++w_energy;
      const double a = xx[ idx0 - w_energy ];
      const double b = xx[ idx0 + w_energy ];
      Eacc += a*a + b*b;
    }

  double peak = 0.0;
  for (double v : xx)
    {
      const double av = std::fabs( v );
      if ( av > peak ) peak = av;
    }
  const double thr = aFrac * peak;

  int w_amp = 0;
  for (int i = 0; i < n; ++i)
    if ( std::fabs( xx[i] ) >= thr )
      {
	const int d = std::abs( i - idx0 );
	if ( d > w_amp ) w_amp = d;
      }

  int w = std::max( w_energy , w_amp );
  if ( w < minHalfWin ) w = minHalfWin;
  if ( w > maxHalfWin ) w = maxHalfWin;

  int left = idx0 - w;
  int right = idx0 + w;
  if ( left < 0 ) left = 0;
  if ( right >= n ) right = n - 1;

  if ( xx.size() != ss.size() )
    Helper::halt( "SR/IR not aligned, internal error" );

  for (int xi = left; xi <= right; ++xi)
    {
      const double tp = ( xi - idx0 ) / fs;
      writer.level( Helper::dbl2str( tp ) , "SEC" );
      writer.value( "IR" , xx[xi] );
      writer.value( "SR" , ss[xi] );
    }
  writer.unlevel( "SEC" );

  real_FFT fft;
  fft.init( n , n , fs );
  fft.apply( xx );
  const auto &X = fft.coefficients();

  for (int i = 0; i < fft.cutoff; ++i)
    {
      const double mag = fft.mag[i];
      const double magdB = mag > 0 ? 20 * log10( mag ) : -INFINITY;
      writer.level( fft.frq[i] , globals::freq_strat );
      writer.value( "MAG" , mag );
      writer.value( "MAG_DB" , magdB );
      writer.value( "PHASE" , atan2( std::imag( X[i] ) , std::real( X[i] ) ) );
    }
  writer.unlevel( globals::freq_strat );

  writer.unlevel( "FIR" );
}


//
// Kaiser window specification
//

std::vector<double> dsptools::design_bandpass_fir( double ripple , double tw , double fs , double f1 , double f2 , bool eval )
{

  fir_t fir;

  int kaiserWindowLength;
  
  double beta;
  fir.calculateKaiserParams( ripple , tw , fs , &kaiserWindowLength, &beta);

  if ( kaiserWindowLength % 2 == 0 ) ++kaiserWindowLength;

  std::vector<double> fc = fir.create2TransSinc( kaiserWindowLength, f1 , f2, fs , fir_t::BAND_PASS );

  fc = fir.createKaiserWindow(&fc, beta);

  if ( eval )
    {
      std::string label = "BANDPASS_" 
	+ Helper::dbl2str( f1 ) + ".." + Helper::dbl2str( f2 ) + "_" + Helper::dbl2str( ripple ) + "_" + Helper::dbl2str( tw ) ;
      
      fir.outputFFT( label , fc , fs );
    }

  return fc;
}


// make bandpass by convolving two separate filters
std::vector<double> dsptools::design_bandpass_fir( double ripple1 , double ripple2,
						   double tw1 , double tw2,
						   double fs , double f1 , double f2 , bool eval )
{
  
  std::vector<double> fc1 = design_highpass_fir( ripple1 , tw1, fs, f1 , false ); // F = no eval
  std::vector<double> fc2 = design_lowpass_fir( ripple2 , tw2, fs, f2 , false ); // F = no eval

  // convolve
  std::vector<double> fc = convolve( fc1 , fc2 );

  fir_t fir;

  if ( eval )
    {
      std::string label = "BANDPASS_HP_"
	+ Helper::dbl2str( f1 ) + "_" + Helper::dbl2str( ripple1 ) + "_" + Helper::dbl2str( tw1 )
	+ "_LP_" 
	+ Helper::dbl2str( f2 ) + "_" + Helper::dbl2str( ripple2 ) + "_" + Helper::dbl2str( tw2 );

      fir.outputFFT( label , fc , fs );
    }

  // for (int i=0;i<fc1.size();i++)
  //   std::cout << "f1\t" << fc1[i] << "\n"; 

  // for (int i=0;i<fc2.size();i++)
  //   std::cout << "f2\t" << fc2[i] << "\n"; 
  
  // for (int i=0;i<fc.size();i++)
  //   std::cout << "fc\t" << fc[i] << "\n"; 

  return fc;
    
}



std::vector<double> dsptools::design_bandstop_fir( double ripple , double tw , double fs , double f1 , double f2 , bool eval )
{
  fir_t fir;

  int kaiserWindowLength;
  double beta;
  
  fir.calculateKaiserParams( ripple , tw , fs , &kaiserWindowLength, &beta);

  if ( kaiserWindowLength % 2 == 0 ) ++kaiserWindowLength;

  std::vector<double> fc = fir.create2TransSinc( kaiserWindowLength, f1 , f2, fs , fir_t::BAND_STOP );
 
  fc = fir.createKaiserWindow(&fc, beta);

  if ( eval ) 
    {
      std::string label = "BANDSTOP_" 
	+ Helper::dbl2str( f1 ) + ".." + Helper::dbl2str( f2 ) + "_" + Helper::dbl2str( ripple ) + "_" + Helper::dbl2str( tw ) ;
      
      fir.outputFFT( label , fc , fs );
    }

  return fc;

}



std::vector<double> dsptools::design_lowpass_fir( double ripple  , double tw , double fs , double f , bool eval )
{
  fir_t fir;

  int kaiserWindowLength;
  double beta;

  fir.calculateKaiserParams( ripple , tw , fs , &kaiserWindowLength, &beta);
  if ( kaiserWindowLength % 2 == 0 ) ++kaiserWindowLength;

  std::vector<double> fc = fir.create1TransSinc( kaiserWindowLength, f , fs , fir_t::LOW_PASS );

  fc = fir.createKaiserWindow(&fc, beta);

  if ( eval ) 
    {
      std::string label = "LOWPASS_" 
	+ Helper::dbl2str( f ) + "_" + Helper::dbl2str( ripple ) + "_" + Helper::dbl2str( tw ) ;
      
      fir.outputFFT( label , fc , fs );
    }
  
  return fc;

}

std::vector<double> dsptools::design_highpass_fir( double ripple , double tw , double fs , double f , bool eval )
{
  fir_t fir;

  int kaiserWindowLength;
  double beta;

  fir.calculateKaiserParams( ripple , tw , fs , &kaiserWindowLength, &beta);
  if ( kaiserWindowLength % 2 == 0 ) ++kaiserWindowLength;

  std::vector<double> fc = fir.create1TransSinc( kaiserWindowLength, f , fs , fir_t::HIGH_PASS );

  fc = fir.createKaiserWindow(&fc, beta);
  
  if ( eval )
    {
      std::string label = "HIGHPASS_" 
	+ Helper::dbl2str( f ) + "_" + Helper::dbl2str( ripple ) + "_" + Helper::dbl2str( tw ) ;
      
      fir.outputFFT( label , fc , fs );
    }

  return fc;

}
    

//
// Fixed number of taps
//

std::vector<double> dsptools::design_bandpass_fir( int order , double fs , double f1 , double f2 , fir_t::windowType & window , bool eval )
{

  fir_t fir;

  // order must be even
  if ( order % 2 == 1 ) ++order;

  std::vector<double> fc = fir.create2TransSinc( order + 1 , f1 , f2, fs , fir_t::BAND_PASS );

  fc = fir.createWindow( &fc, window );

  if ( eval )
    {
      std::string label = "BANDPASS_" 
	+ Helper::dbl2str( f1 ) + ".." + Helper::dbl2str( f2 ) + "_" + Helper::int2str( order ) ;
      
      fir.outputFFT( label , fc , fs );
    }

  return fc;
}


std::vector<double> dsptools::design_bandstop_fir( int order , double fs , double f1 , double f2 , fir_t::windowType & window , bool eval )
{
  fir_t fir;

  if ( order % 2 == 1 ) ++order;

  std::vector<double> fc = fir.create2TransSinc( order + 1, f1 , f2, fs , fir_t::BAND_STOP );
 
  fc = fir.createWindow(&fc, window );

  if ( eval ) 
    {
      std::string label = "BANDSTOP_" 
	+ Helper::dbl2str( f1 ) + ".." + Helper::dbl2str( f2 ) + "_" + Helper::int2str( order ) ;
      
      fir.outputFFT( label , fc , fs );
    }

  return fc;

}



std::vector<double> dsptools::design_lowpass_fir( int order , double fs , double f , fir_t::windowType & window , bool eval )
{
  fir_t fir;

  if ( order % 2 == 1 ) ++order;

  std::vector<double> fc = fir.create1TransSinc( order + 1 , f , fs , fir_t::LOW_PASS );

  fc = fir.createWindow( &fc, window );

  if ( eval ) 
    {
      std::string label = "LOWPASS_" 
	+ Helper::dbl2str( f ) + "_" + Helper::int2str( order ) ;
      
      fir.outputFFT( label , fc , fs );
    }
  
  return fc;

}

std::vector<double> dsptools::design_highpass_fir( int order , double fs , double f , fir_t::windowType & window , bool eval )
{
  fir_t fir;

  if ( order % 2 == 1 ) ++order;

  std::vector<double> fc = fir.create1TransSinc( order + 1, f , fs , fir_t::HIGH_PASS );

  fc = fir.createWindow(&fc, window);
  
  if ( eval )
    {
      std::string label = "HIGHPASS_" 
	+ Helper::dbl2str( f ) + "_" + Helper::int2str( order ) ;
      
      fir.outputFFT( label , fc , fs );
    }

  return fc;

}




//
// apply FIR
//

namespace dsptools {

static std::size_t automatic_fir_block_size( std::size_t samples , std::size_t taps )
{
  const std::size_t tail = taps - 1;
  // A full block needs neighboring samples and room for the convolution tail.
  const std::size_t padding = 2 * tail;
  std::size_t fft_size = 65536;
  while ( padding > fft_size / 4 && fft_size < max_fir_fft_size ) fft_size *= 2;

  // Use one transform if the whole convolution fits in the target length.
  if ( padding >= fft_size || samples <= fft_size - tail ) return 0;
  return fft_size - padding;
}

// frequencies where |H|^2 crosses power_fraction * peak power (0.5 = -3 dB, 0.25 = -6 dB)
static std::vector<double> fir_half_power_edges( const std::vector<double> & coefficients , int fs ,
                                                 double power_fraction = 0.5 )
{
  const auto padded = std::clamp<std::size_t>( 8 * coefficients.size() , 16384 , 262144 );
  const int nfft = MiscMath::nextpow2( std::max( coefficients.size() , padded ) );
  const double bin_hz = static_cast<double>( fs ) / nfft;
  std::vector<double> input( coefficients );
  input.resize( nfft );
  std::vector<dcomp> response( nfft/2 + 1 );
  luna_fft::r2c( nfft , input , response );

  double peak_power = 0;
  for ( const auto & bin : response ) peak_power = std::max( peak_power , std::norm( bin ) );
  if ( peak_power == 0 || ! std::isfinite( peak_power ) ) return {};

  const double half_power = peak_power * power_fraction;
  std::vector<double> edges;
  for ( std::size_t i = 1; i < response.size(); ++i )
    {
      const double lo = std::norm( response[i-1] );
      const double hi = std::norm( response[i] );
      if ( (lo < half_power) != (hi < half_power) )
        edges.push_back( (i - 1 + (half_power - lo) / (hi - lo)) * bin_hz );
    }
  return edges;
}

static std::vector<double> apply_fir_buffer( luna_fft::buffer<const double> x ,
                                             int fs , fir_t::filterType ftype , int mode ,
                                             const std::vector<double> & ripple , const std::vector<double> & tw ,
                                             double f1 , double f2 , int order , fir_t::windowType window ,
                                             bool use_fft , const std::string & fir_file , std::optional<int> fft_block ,
                                             bool report = false , bool report_fft = false )
{

  //
  // Filter coefficients
  //

  std::vector<double> fc;

  
  //
  // Read from file? 
  //

  if ( ftype == fir_t::EXTERNAL )
    {
      if ( ! Helper::fileExists( fir_file ) ) Helper::halt( "could not find " + fir_file );
      std::ifstream IN1 = LunaIO::open_ifstream( fir_file , std::ios::in );
      while ( ! IN1.eof() )
	{
	  double c;
	  IN1 >> c;
	  if ( IN1.eof() ) break;
	  fc.push_back( c );
	}
      IN1.close();
    }
  

  //
  // else, Kaiser window ?
  //
  
  bool kaiser = mode == 1 && ftype != fir_t::EXTERNAL; 
  bool fixed_order = mode != 1 && ftype != fir_t::EXTERNAL;
  const bool separate_edges = ripple.size() == 2 && tw.size() == 2;
  
  if ( kaiser )
    {
      if ( ftype == fir_t::BAND_PASS ) 
	{
	  if ( separate_edges )
	    fc = design_bandpass_fir( ripple[0] , ripple[1] , tw[0] , tw[1], fs , f1, f2 );
	  else
	    fc = design_bandpass_fir( ripple[0] , tw[0] , fs , f1, f2 );
	}
      else if ( ftype == fir_t::BAND_STOP )
        {
          if ( separate_edges )
            {
              // Spectral inversion keeps the two independently designed transitions.
              fc = design_bandpass_fir( ripple[0] , ripple[1] , tw[0] , tw[1] , fs , f1 , f2 );
              for ( double & coefficient : fc ) coefficient = -coefficient;
              fc[fc.size()/2] += 1.0;
            }
          else
            fc = design_bandstop_fir( ripple[0] , tw[0] , fs , f1 , f2 );
        }
      else if ( ftype == fir_t::LOW_PASS )
	fc = design_lowpass_fir( ripple[0] , tw[0] , fs , f1 );
      else if ( ftype == fir_t::HIGH_PASS )
	fc = design_highpass_fir( ripple[0] , tw[0] , fs , f1 );
    }
  else if ( fixed_order ) // fixed FIR order
    {
      if ( ftype == fir_t::BAND_PASS ) 
	fc = design_bandpass_fir( order, fs , f1, f2 , window );    
      else if ( ftype == fir_t::BAND_STOP )
	fc = design_bandstop_fir( order , fs , f1, f2 , window );
      else if ( ftype == fir_t::LOW_PASS )
	fc = design_lowpass_fir( order , fs , f1 , window );
      else if ( ftype == fir_t::HIGH_PASS )
	fc = design_highpass_fir( order , fs , f1 , window );
    }


  fir_impl_t fir_impl ( fc );

  if ( report )
    {
      std::ostringstream msg;
      msg << "  " << ( kaiser ? "Kaiser" : fixed_order ? fir_t::window( window ) : "External" ) << " FIR";
      if ( ftype != fir_t::EXTERNAL )
        msg << " " << ( ftype == fir_t::BAND_PASS ? "band-pass" : ftype == fir_t::BAND_STOP ? "band-stop" :
                        ftype == fir_t::LOW_PASS ? "low-pass" : "high-pass" );
      msg << ", zero phase, order " << fc.size() - 1 << ", fs " << fs << " Hz";
      const auto edges = fir_half_power_edges( fc , fs );
      if ( edges.empty() )
        msg << ", no -3 dB crossings";
      else if ( edges.size() > 2 )
        msg << ", " << edges.size() << " crossings at -3 dB";
      else
        {
          msg << ", -3 dB at " << std::setprecision(4) << edges.front();
          if ( edges.size() == 2 ) msg << " and " << edges.back();
          msg << " Hz";
        }
      logger << msg.str() << "\n";

      // detail line: -6 dB edges (the design cutoffs for windowed-sinc filters),
      // Kaiser transition width(s) and stop-band attenuation, and kernel span
      std::ostringstream detail;
      detail << std::setprecision(4);
      const auto edges6 = fir_half_power_edges( fc , fs , 0.25 );
      if ( ! edges6.empty() && edges6.size() <= 2 )
        {
          detail << "-6 dB at " << edges6.front();
          if ( edges6.size() == 2 ) detail << " and " << edges6.back();
          detail << " Hz, ";
        }
      if ( kaiser && ! tw.empty() && ! ripple.empty() )
        {
          // only report edges that act: an edge at 0 Hz or at/above Nyquist
          // (e.g. after the Nyquist clamp) leaves that side of the filter inert
          const bool two_edges = ftype == fir_t::BAND_PASS || ftype == fir_t::BAND_STOP;
          std::vector<int> active;
          if ( ! two_edges ) active.push_back( 0 );
          else
            {
              if ( f1 > 0 && f1 < fs / 2.0 ) active.push_back( 0 );
              if ( f2 > 0 && f2 < fs / 2.0 ) active.push_back( 1 );
            }
          auto edge_value = [&]( const std::vector<double> & v , int e ) {
            return separate_edges && e < (int)v.size() ? v[e] : v[0];
          };
          auto list = [&]( const std::vector<double> & v , bool to_db ) {
            std::ostringstream ss;
            ss << std::setprecision( to_db ? 3 : 4 );
            for ( std::size_t i = 0; i < active.size(); ++i )
              {
                const double x = edge_value( v , active[i] );
                if ( i > 0 && x == edge_value( v , active[0] ) && active.size() == 2 ) continue;
                if ( i > 0 ) ss << " and ";
                ss << ( to_db ? -20.0 * log10( x ) : x );
              }
            return ss.str();
          };
          if ( ! active.empty() )
            detail << "transition " << list( tw , false ) << " Hz, stop-band "
                   << list( ripple , true ) << " dB, ";
        }
      detail << std::setprecision(4) << "kernel " << ( fc.size() - 1 ) / (double)fs << " s";
      logger << "    " << detail.str() << "\n";
    }

  if ( ! use_fft ) return fir_impl.filter( x );
  const std::size_t block_size = fft_block ? std::max( 0 , *fft_block ) : automatic_fir_block_size( x.size , fc.size() );
  if ( report_fft )
    {
      const auto output = block_size == 0 ? x.size : std::min( x.size , block_size );
      logger << "  FIR FFT length " << fir_fft_length( x.size , fc.size() - 1 , output )
             << ", block " << output << " output samples\n";
    }
  return fir_impl.blocked_fft_filter( x , block_size );
  
}

}

std::vector<double> dsptools::apply_fir( const std::vector<double> & x , int fs , fir_t::filterType ftype ,
                                         int mode , const std::vector<double> & ripple , const std::vector<double> & tw ,
                                         double f1 , double f2 , int order , fir_t::windowType window ,
                                         bool use_fft , const std::string & fir_file , int fft_block )
{
  return apply_fir_buffer( x , fs , ftype , mode , ripple , tw , f1 , f2 ,
                           order , window , use_fft , fir_file , fft_block );
}

void dsptools::apply_fir( edf_t & edf , param_t & param )
{

  const bool silent = param.has( "silent" );
  const bool timing = param.has( "timing" );
  
  //
  // reading filter coefficients from an external file?
  //

  const bool from_file = param.has( "file" );

  std::string fir_file = "";

  //
  // Narrow-band filter via frequency-domain Gaussian
  // 
  
  const bool ngaus = param.has( "ngaus" );
  std::vector<double> npar;
  if ( ngaus )
    {    
      npar = param.dblvector( "ngaus" );
      if ( npar.size() !=2 ) Helper::halt( "expecting ngaus=<freq>,<fwhm> (2 values), but found " + Helper::int2str( (int)npar.size() ) );      
    }
  const double ngaus_f = ngaus ? npar[0] : 0 ;
  const double ngaus_fwhm = ngaus ? npar[1] : 0 ;
  
  
  //
  // FIR design method
  //

  const bool use_kaiser = param.has( "kaiser" ) || param.has( "tw" ) || param.has( "ripple" ) ||
                          ( ! param.has( "order" ) && ! from_file && ! ngaus );

  const bool fixed_order = ! ( use_kaiser || from_file || ngaus ) ;

  //
  // Kaiser-window specification: can be 1 or 2 values
  //
  
  std::vector<double> ripple, tw;
  if ( use_kaiser )
    {
      ripple = param.has( "ripple" ) ? param.dblvector( "ripple" ) : std::vector<double>{0.01};
      if ( ripple.empty() || ripple.size() > 2 ) Helper::halt( "expecting one or two Kaiser ripple values, but found " + Helper::int2str( (int)ripple.size() ) );
      if ( param.has( "tw" ) )
        {
          tw = param.dblvector( "tw" );
          if ( tw.empty() || tw.size() > 2 ) Helper::halt( "expecting one or two Kaiser transition widths (tw), but found " + Helper::int2str( (int)tw.size() ) );
        }
    }

  //
  // fixed-order
  //
  
  const int order = fixed_order ? param.requires_int( "order" ) : 0 ;

  //
  // Windowing if not Kaiser window
  //

  fir_t::windowType window = fir_t::HAMMING;
  if ( param.has( "rectangular" ) ) window = fir_t::RECTANGULAR;
  else if ( param.has( "bartlett" ) ) window = fir_t::BARTLETT;
  else if ( param.has( "hann" ) ) window = fir_t::HANN;
  else if ( param.has( "blackman" ) ) window = fir_t::BLACKMAN;

  
  //
  // transistition frequencues
  //
  
  double f1 = 0 , f2 = 0 ;

  
  //
  // Filter type
  //

  fir_t::filterType ftype = fir_t::BAND_PASS;
  
  
  //
  // standard convolution vs FFT implementation (default)
  //
  
  const bool use_fft = param.has( "fft" ) ? param.yesno( "fft" ) : true;
  std::optional<int> fft_block;
  if ( param.has( "fft-block" ) )
    {
      fft_block = param.requires_int( "fft-block" );
      if ( *fft_block < 0 ) Helper::halt( "fft-block must be zero or a positive number of samples, but found: " + Helper::int2str( (int)*fft_block ) );
      if ( ! use_fft || ngaus ) Helper::halt( "fft-block requires FFT-based FIR filtering" );
    }
  
  if ( param.has( "bandpass" ) )
    {
      ftype = fir_t::BAND_PASS;
      std::vector<double> f = param.dblvector( "bandpass" );
      if ( f.size() != 2 ) Helper::halt( "expecting bandpass=f1,f2 (2 values), but found " + Helper::int2str( (int)f.size() ) );
      f1 = f[0];
      f2 = f[1];
    }
  else if ( param.has( "bandstop" ) )
    {
      ftype = fir_t::BAND_STOP;
      std::vector<double> f = param.dblvector( "bandstop" );
      if ( f.size() != 2 ) Helper::halt( "expecting bandstop=f1,f2 (2 values), but found " + Helper::int2str( (int)f.size() ) );
      f1 = f[0];
      f2 = f[1];
    }
  else if ( param.has( "lowpass" ) )
    {
      ftype = fir_t::LOW_PASS;
      f1 = param.requires_dbl( "lowpass" );
    }
  else if ( param.has( "highpass" ) )
    {
      ftype = fir_t::HIGH_PASS;
      f1 = param.requires_dbl( "highpass" );      
    }
  else if ( param.has( "file" ) )
    {
      ftype = fir_t::EXTERNAL;
      fir_file = param.value( "file" );
    }	    
  else if ( ! ngaus ) 
    Helper::halt( "need to specify FIR type as bandpass, bandstop, lowpass, highpass (or file or ngaus)" );

  const bool two_edges = ftype == fir_t::BAND_PASS || ftype == fir_t::BAND_STOP;
  if ( use_kaiser && ! ngaus && ! from_file && ! two_edges && ( tw.size() == 2 || ripple.size() == 2 ) )
    Helper::halt( "specify a single Kaiser transition width and ripple for lowpass or highpass" );

  const double nyquist_fix = param.has( "fix-nyquist" ) ? param.requires_dbl( "fix-nyquist" ) : 0 ; 

  
  //
  // Signals
  //

  std::string signal_label = param.requires( "sig" );
  
  signal_list_t signals = edf.header.signal_list( signal_label , true );

  std::vector<double> Fs = edf.header.sampling_freq( signals );
  
  const int ns = signals.size();

  if ( ! silent ) report_filter_channels( signals );
  std::set<double> reported_rates;
  
  //
  // Process each signal
  //

  for (int s=0; s<ns; s++)
    {

      const bool report = ! silent && reported_rates.insert( Fs[s] ).second;
      const int fs = Fs[s];

      if ( ngaus )
	{
          if ( report )
            logger << "  Gaussian band-pass, center " << ngaus_f << " Hz, FWHM " << ngaus_fwhm
                   << " Hz, fs " << fs << " Hz\n";
	  apply_ngaus( edf, signals(s) , ngaus_f, ngaus_fwhm , timing );
	  continue;
	}
      
      // clamp frequencies at/under Nyquist?
      double af1 = f1;
      double af2 = f2;

      const double nyquist = Fs[s] / (double)2.0;      
      if ( nyquist_fix > nyquist )
	Helper::halt( "fix-nyquist (" + Helper::dbl2str( nyquist_fix ) + " Hz) cannot be greater than the actual Nyquist (" + Helper::dbl2str( nyquist ) + " Hz) for " + signals.label(s) );
      
      if ( f1 > nyquist - nyquist_fix )
	{
	  if ( report ) logger << "  *** adjusting transition frequencies for Nyquist: " << f1 << " -> " << nyquist - nyquist_fix << " Hz\n";
	  af1 = nyquist - nyquist_fix;
	}
      
      if ( f2 > nyquist - nyquist_fix )
	{
	  if ( report ) logger << "  *** adjusting transition frequencies for Nyquist: " << f2 << " -> " << nyquist - nyquist_fix << " Hz\n";
	  af2 = nyquist - nyquist_fix;
	}

      auto channel_tw = tw;
      auto channel_ripple = ripple;
      if ( use_kaiser && ftype != fir_t::EXTERNAL )
        {
          if ( channel_tw.empty() )
            {
              const double ceiling = two_edges ? std::clamp( (af2-af1)/2 , 0.05 , 5.0 ) : 5.0;
              channel_tw.push_back( std::clamp( af1/2 , 0.05 , ceiling ) );
              if ( two_edges ) channel_tw.push_back( std::clamp( af2/2 , 0.05 , ceiling ) );
            }
          if ( two_edges && ( channel_tw.size() == 2 || channel_ripple.size() == 2 ) )
            {
              channel_tw.resize( 2 , channel_tw.front() );
              channel_ripple.resize( 2 , channel_ripple.front() );
            }

          // warn (only) if a transition band extends below 0 Hz or above Nyquist:
          // it then overlaps its mirror image, and attenuation near DC / Nyquist
          // falls short of the requested stop-band (the filter is unchanged)
          if ( report && ! channel_tw.empty() )
            {
              const double eps = 1e-9;
              const bool lower_edge = ftype == fir_t::HIGH_PASS || two_edges;
              const double tw_lo = channel_tw.front();
              const double tw_hi = two_edges ? channel_tw.back() : channel_tw.front();
              const double f_hi = two_edges ? af2 : af1;
              if ( lower_edge && af1 > 0 && tw_lo / 2 > af1 + eps )
                logger << "  *** warning: transition band at " << af1 << " Hz (tw=" << tw_lo
                       << ") extends below 0 Hz; response near DC will not meet the design"
                       << " (suggest tw <= " << 2 * af1 << ")\n";
              if ( ftype != fir_t::HIGH_PASS && f_hi < nyquist && f_hi + tw_hi / 2 > nyquist + eps )
                logger << "  *** warning: transition band at " << f_hi << " Hz (tw=" << tw_hi
                       << ") extends above Nyquist (" << nyquist << " Hz); response near Nyquist will not meet the design"
                       << " (suggest tw <= " << 2 * ( nyquist - f_hi ) << ")\n";
            }
        }
      filter_signal( edf , signals(s) , timing , [&]( luna_fft::buffer<const double> data ) {
        return apply_fir_buffer( data , fs , ftype , use_kaiser ? 1 : 2 , channel_ripple , channel_tw ,
                                 af1 , af2 , order , window , use_fft , fir_file , fft_block , report , report && timing );
      } );
      
    }

}


void dsptools::apply_ngaus( edf_t & edf , int s , const double ngaus_f ,
                            const double ngaus_fwhm , bool timing )
{
  filter_signal( edf , s , timing , [&]( luna_fft::buffer<const double> data ) {
    const int fs = edf.header.sampling_freq( s );
    return narrow_gaussian_t::filter( data , fs , ngaus_f , ngaus_fwhm );
  } );
}

void dsptools::apply_fir( edf_t & edf , int s , fir_t::filterType ftype ,
                         int mode , const std::vector<double> & ripple , const std::vector<double> & tw ,
                         double f1 , double f2 , int order , fir_t::windowType window ,
                         const bool use_fft , const std::string & fir_file , bool timing ,
                         int fft_block )
{
  filter_signal( edf , s , timing , [&]( luna_fft::buffer<const double> data ) {
    const int fs = edf.header.sampling_freq( s );
    return apply_fir_buffer( data , fs , ftype , mode , ripple , tw , f1 , f2 ,
                             order , window , use_fft , fir_file , fft_block );
  } );
}





void fir_t::demo()
{
  
  // int windowLength = 201;
  // double sampFreq = 44100;
  
  int windowLength = 201;
  double sampFreq = 200;

  // Low and high pass filters
  // double transFreq = 10000;

  // std::vector<double> lpf = create1TransSinc(windowLength, transFreq, sampFreq, LOW_PASS);
  // std::vector<double> lpf_hamming = createWindow(&lpf, HAMMING);
  // std::vector<double> lpf_blackman = createWindow(&lpf, BLACKMAN);
  
  // std::vector<double> hpf = create1TransSinc(windowLength, transFreq, sampFreq, HIGH_PASS);
  // std::vector<double> hpf_hamming = createWindow(&hpf, HAMMING);

  // outputFFT("lpf-hamming.dat", lpf_hamming, sampFreq);
  // outputFFT("lpf-blackman.dat", lpf_blackman, sampFreq);
  // outputFFT("hpf-hamming.dat", hpf_hamming, sampFreq);
  
  // Band pass and band stop filters
  // double trans1Freq = 5000;
  // double trans2Freq = 17050;
  
  double trans1Freq = 0.3;
  double trans2Freq = 30;

  std::vector<double> bpf = create2TransSinc(windowLength, trans1Freq, trans2Freq, sampFreq, BAND_PASS);
  //  std::vector<double> bpf_hamming = createWindow(&bpf, HAMMING);
  std::vector<double> bpf_hamming = createWindow(&bpf, RECTANGULAR);
  
  // std::vector<double> bsf = create2TransSinc(windowLength, trans1Freq, trans2Freq, sampFreq, BAND_STOP);
  // std::vector<double> bsf_hamming = createWindow(&bsf, HAMMING);
  
  outputFFT("bpf-hamming.dat", bpf_hamming, sampFreq);
  //  outputFFT("bsf-hamming.dat", bsf_hamming, sampFreq);

  return;

  // Kaiser Window
  // int kaiserWindowLength;
  // double beta;
  
  // calculateKaiserParams(0.001, 800, sampFreq, &kaiserWindowLength, &beta);
  
  // lpf = create1TransSinc(kaiserWindowLength, transFreq, sampFreq, LOW_PASS);
  // std::vector<double> lpf_kaiser = createKaiserWindow(&lpf, beta);
  
  // outputFFT("lpf-kaiser.dat", lpf_kaiser, sampFreq);

}


// Create sinc function for filter with 1 transition - Low and High pass filters
std::vector<double> fir_t::create1TransSinc(int windowLength, double transFreq, double sampFreq, enum filterType type)
{
  
  // Allocate memory for the window
  std::vector<double> window( windowLength );
  
  if (type != LOW_PASS && type != HIGH_PASS) 
    Helper::halt("create1TransSinc: Bad filter type, should be either LOW_PASS of HIGH_PASS");
  
  // Calculate the normalised transistion frequency. As transFreq should be
  // less than or equal to sampFreq / 2, ft should be less than 0.5
  double ft = transFreq / sampFreq;
  
  double m_2 = 0.5 * (windowLength-1);
  int halfLength = windowLength / 2;
  
  // Set centre tap, if present
  // This avoids a divide by zero
  if (2*halfLength != windowLength) {
    double val = 2.0 * ft;
    
    // If we want a high pass filter, subtract sinc function from a dirac pulse
    if (type == HIGH_PASS) val = 1.0 - val;
    
    window[halfLength] = val;
  }
  else if (type == HIGH_PASS) 
    Helper::halt("create1TransSinc: for high pass filter, window length must be odd, but found " + Helper::int2str( (int)windowLength ) );
   
  // This has the effect of inverting all weight values
  if (type == HIGH_PASS) ft = -ft;
  
  // Calculate taps
  // Due to symmetry, only need to calculate half the window
  for (int n=0 ; n<halfLength ; n++) 
    {
      double val = sin(2.0 * M_PI * ft * (n-m_2)) / (M_PI * (n-m_2));      
      window[n] = val;
      window[windowLength-n-1] = val;
    }
  
  return window;
}

// Create two sinc functions for filter with 2 transitions - Band pass and band stop filters
std::vector<double> fir_t::create2TransSinc(int windowLength, double trans1Freq, double trans2Freq, double sampFreq, enum filterType type)
{

  // Allocate memory for the window
  std::vector<double> window( windowLength );
  
  if (type != BAND_PASS && type != BAND_STOP) 
    Helper::halt("create2TransSinc: Bad filter type, should be either BAND_PASS or BAND_STOP");
  
  // Calculate the normalised transistion frequencies.
  double ft1 = trans1Freq / sampFreq;
  double ft2 = trans2Freq / sampFreq;
  
  double m_2 = 0.5 * (windowLength-1);
  int halfLength = windowLength / 2;
  
  // Set centre tap, if present
  // This avoids a divide by zero
  if (2*halfLength != windowLength) {
    double val = 2.0 * (ft2 - ft1);
    
    // If we want a band stop filter, subtract sinc functions from a dirac pulse
    if (type == BAND_STOP) val = 1.0 - val;
    
    window[halfLength] = val;
  }
  else 
    Helper::halt("create2TransSinc: for band pass and band stop filters, window length must be odd, but found " + Helper::int2str( (int)windowLength ) );
  
  // Swap transition points if Band Stop
  if (type == BAND_STOP) {
    double tmp = ft1;
    ft1 = ft2; ft2 = tmp;
  }
  
  // Calculate taps
  // Due to symmetry, only need to calculate half the window
  for (int n=0 ; n<halfLength ; n++) {
    double val1 = sin(2.0 * M_PI * ft1 * (n-m_2)) / (M_PI * (n-m_2));
    double val2 = sin(2.0 * M_PI * ft2 * (n-m_2)) / (M_PI * (n-m_2));
    
    window[n] = val2 - val1;
    window[windowLength-n-1] = val2 - val1;
  }
  
  return window;
}

// Create a set of window weights
// in - If not null, each value will be multiplied with the window weight
// out - The output weight values, if NULL and new array will be allocated
// windowLength - the number of weights
// windowType - The window type

std::vector<double> fir_t::createWindow( const std::vector<double> * in, enum windowType type)
{
  
  int windowLength = in->size();

  std::vector<double> out( windowLength , 0 );
  
  int m = windowLength - 1;
  int halfLength = windowLength / 2;
  
  // Calculate taps
  // Due to symmetry, only need to calculate half the window
  switch (type)
    {
    case RECTANGULAR:
      for (int n=0 ; n<windowLength ; n++) {
	out[n] = 1.0;
      }
      break;
      
    case BARTLETT:
      for (int n=0 ; n<=halfLength ; n++) {
	double tmp = (double) n - (double)m / 2;
	double val = 1.0 - (2.0 * fabs(tmp))/m;
	out[n] = val;
	out[windowLength-n-1] = val;
      }
      
      break;
      
    case HANN:
      for (int n=0 ; n<=halfLength ; n++) {
	double val = 0.5 - 0.5 * cos(2.0 * M_PI * n / m);
	out[n] = val;
	out[windowLength-n-1] = val;
      }
      
      break;
      
    case HAMMING:
      for (int n=0 ; n<=halfLength ; n++) {
	double val = 0.54 - 0.46 * cos(2.0 * M_PI * n / m);
	out[n] = val;
	out[windowLength-n-1] = val;
      }
      break;
      
    case BLACKMAN:
      for (int n=0 ; n<=halfLength ; n++) {
	double val = 0.42 - 0.5 * cos(2.0 * M_PI * n / m) + 0.08 * cos(4.0 * M_PI * n / m);
	out[n] = val;
	out[windowLength-n-1] = val;
      }
      break;
    }
  

  // If input has been given, multiply with out
  if ( in != NULL ) 
    for (int n=0 ; n<windowLength ; n++) 
      out[n] *= (*in)[n];
  
  return out;
}


// Transition Width (transWidth) is given in Hz
// Sampling Frequency (sampFreq) is given in Hz
// Window Length (windowLength) will be set
void fir_t::calculateKaiserParams(double ripple, double transWidth, double sampFreq, int *windowLength, double *beta)
{
  if ( ! std::isfinite( ripple ) || ripple <= 0 || ripple >= 1 )
    Helper::halt( "Kaiser ripple must be between 0 and 1, but found: " + Helper::dbl2str( ripple ) );
  if ( ! std::isfinite( transWidth ) || transWidth <= 0 || ! std::isfinite( sampFreq ) || sampFreq <= 0 )
    Helper::halt( "Kaiser transition width and sampling rate must be positive and finite, but found tw=" + Helper::dbl2str( transWidth ) + " and sr=" + Helper::dbl2str( sampFreq ) );
  // Calculate delta w
  double dw = 2 * M_PI * transWidth / sampFreq;
  
  // Calculate ripple dB
  double a = -20.0 * log10(ripple);
  
  // Calculate filter order
  const double m = a > 21 ? ceil((a-7.95) / (2.285*dw)) : ceil(5.79/dw);
  if ( ! std::isfinite( m ) || m > std::numeric_limits<int>::max() - 2 )
    Helper::halt( "Kaiser transition width (tw=" + Helper::dbl2str( transWidth ) + " Hz at " + Helper::dbl2str( sampFreq ) + " Hz) requires too many FIR taps: use a larger tw" );
  
  *windowLength = static_cast<int>(m) + 1;
  
  if (a<=21) *beta = 0.0;
  else if (a<=50) *beta = 0.5842 * pow(a-21, 0.4) + 0.07886 * (a-21);
  else *beta = 0.1102 * (a-8.7);
}


std::vector<double> fir_t::createKaiserWindow( const std::vector<double> * in, double beta )
{

  const int windowLength = in->size();
  std::vector<double> out( windowLength );
  
  double m_2 = (double)(windowLength-1) / 2.0;
  double denom = modZeroBessel(beta);  // Denominator of Kaiser function
    
  for (int n=0 ; n<windowLength ; n++)
    {
      double val = ((n) - m_2) / m_2;
      val = 1 - (val * val);
      out[n] = modZeroBessel(beta * sqrt(val)) / denom;
    }
  
  // If input has been given, multiply with out
  if ( in != NULL ) 
    for (int n=0 ; n<windowLength ; n++) 
      {
	//	std::cout << " KW " << n << " " << out[n] << " " << (*in)[n] << " " << out[n] * (*in)[n] << "\n";
	out[n] *= (*in)[n];
      }
  
  return out;
}

double fir_t::modZeroBessel(double x)
{

  double x_2 = x/2;
  double num = 1;
  double fact = 1;
  double result = 1;
  
  for (int i=1 ; i<20 ; i++) {
    num *= x_2 * x_2;
    fact *= i;
    result += num / (fact * fact);  
  }  
  return result;
}


 int fir_t::outputFFT(const std::string & label, const std::vector<double> & window, double sampFreq)
 {	

   writer.level( label , "FIR" );
  
   //
   // Filter coefficients
   //

   for (int i=0;i<window.size();i++)
     {
       writer.level( i , "TAP" );
       writer.value( "W" , window[i] );
     }
   writer.unlevel( "TAP" );

   // pad based on filter length
   int L = window.size();
   int N = 5 * L;
   if ((N % 2) == 0) ++N;   // force odd length
   int idx0 = N/2;
   
   // Impulse response
   std::vector<double> xx0(N, 0.0);   
   xx0[idx0] = 1.0;   
   fir_impl_t fir_impl ( window );
   std::vector<double> xx = fir_impl.filter( &xx0 ); 

   // Step response (matched to impulse geometry)
   // build long step: 0 before idx0, 1 after
   std::vector<double> xx1(N, 0.0);
   for (int i = idx0; i < N; ++i)
     xx1[i] = 1.0;
   fir_impl_t fir_impl2(window);
   std::vector<double> ss = fir_impl2.filter(&xx1);

   
   //
   // Output IR and SR
   //

   // policy
   const double p = 0.9999;      // energy fraction (raise this vs 0.999)
   const double aFrac = 0.005;   // amplitude fraction of peak to keep (0.5%)
   const double minSec = 2.0;
   const double maxSec = 180.0;
   
   int minHalfWin = (int)std::llround(minSec * (double)sampFreq);
   int maxHalfWin = (int)std::llround(maxSec * (double)sampFreq);
   
   // --- energy-based w_energy ---
   double Etot = 0.0;
   for (double v : xx) Etot += v * v;
   double target = p * Etot;
   
   double Eacc = xx[idx0] * xx[idx0];
   int w_energy = 0;
   
   while (Eacc < target &&
	  w_energy < maxHalfWin &&
	  (idx0 - (w_energy+1)) >= 0 &&
	  (idx0 + (w_energy+1)) < N)
     {
       ++w_energy;
       double a = xx[idx0 - w_energy];
       double b = xx[idx0 + w_energy];
       Eacc += a*a + b*b;
     }
   
   // --- amplitude-based w_amp ---
   double peak = 0.0;
   for (double v : xx) {
     double av = std::fabs(v);
     if (av > peak) peak = av;
   }
   double thr = aFrac * peak;

   int w_amp = 0;
   for (int i = 0; i < N; ++i) {
     if (std::fabs(xx[i]) >= thr) {
       int d = std::abs(i - idx0);
    if (d > w_amp) w_amp = d;
     }
   }
   
   // choose window
   int w = std::max(w_energy, w_amp);
   
   // enforce min/max
   if (w < minHalfWin) w = minHalfWin;
   if (w > maxHalfWin) w = maxHalfWin;
   
   // symmetric output region
   int left  = idx0 - w;
   int right = idx0 + w;
   if (left < 0) left = 0;
   if (right >= N) right = N - 1;
 
   if (xx.size() != ss.size())
     Helper::halt("SR/IR not aligned, internal error");
   
   for (int xi = left; xi <= right; ++xi) {
     double tp = (xi - idx0) / (double)sampFreq;
     writer.level(Helper::dbl2str(tp), "SEC");
     writer.value("IR", xx[xi]);
     writer.value("SR", ss[xi]);
   }
   writer.unlevel("SEC");
   
   
   //
   // Frequency response
   //

   const int windowLength = window.size();

   writer.value( "FS" , sampFreq );
   writer.value( "NTAPS" , windowLength );

   const int fftSize = std::max(2048, windowLength);
   const int resultSize = fftSize / 2 + 1;
   std::vector<double> in(window);
   in.resize(fftSize);
   std::vector<dcomp> out(resultSize);
   luna_fft::r2c(fftSize, in, out);

   // Output result
   for (int i=0 ; i<resultSize ; i++)
     {
       double freq = sampFreq * i / fftSize;
       double mag = std::abs(out[i]);
       double magdB = 20 * log10(mag);
       double phase = std::arg(out[i]);

       writer.level( freq , globals::freq_strat );
       writer.value( "MAG" , mag );
       writer.value( "MAG_DB" , magdB );
       writer.value( "PHASE" , phase );
    
     }

   writer.unlevel( globals::freq_strat );

   writer.unlevel( "FIR" );
   return 0;
   
 }





std::vector<double> fir_impl_t::filter( const std::vector<double> * x )
{
  return filter( luna_fft::buffer<const double>( *x ) );
}

std::vector<double> fir_impl_t::filter( luna_fft::buffer<const double> x )
{
  if ( length % 2 == 0 ) Helper::halt("fir_impl_t requries odd # of coeffs");
  if ( x.size == 0 ) return {};

  const std::size_t delay = (length-1)/2;
  std::vector<double> r( x.size );

  for ( std::size_t i = 0; i < delay; ++i )
    getOutputSample( i < x.size ? x.data[i] : 0.0 );

  std::size_t j = 0;
  for ( std::size_t i = delay; i < x.size; ++i )
    r[j++] = getOutputSample( x.data[i] );

  for ( ; j < r.size(); ++j )
    r[j] = getOutputSample( 0 );

  return r;
}



std::vector<double> fir_impl_t::fft_filter(const std::vector<double> *x)
{
  return blocked_fft_filter(*x, 0);
}

std::vector<double> fir_impl_t::blocked_fft_filter(const std::vector<double> &x,
                                                   std::size_t block_size)
{
  return blocked_fft_filter(luna_fft::buffer<const double>(x), block_size);
}

std::vector<double> fir_impl_t::blocked_fft_filter(luna_fft::buffer<const double> x,
                                                   std::size_t block_size)
{
  if (x.size == 0) return {};
  if (block_size == 0 || block_size > x.size) block_size = x.size;

  // One padded geometry for all blocks, including the shorter edge blocks.
  const std::size_t delay = (length - 1) / 2;
  const int n = fir_fft_length(x.size, coefs.size() - 1, block_size);
  const int bins = n/2 + 1;
  // Pair neighboring blocks when the batch buffers fit in about 4 MiB.
  const int batch_size = x.size > block_size && n <= (1 << 17) ? 2 : 1;
  std::vector<double> scratch(std::size_t(batch_size) * n);
  std::copy(coefs.begin(), coefs.end(), scratch.begin());
  std::vector<dcomp> kernel(bins), spectra(std::size_t(batch_size) * bins);
  luna_fft::r2c(n, scratch, kernel);

  std::vector<double> result(x.size);
  struct block_t { std::size_t stop, offset; } blocks[2];
  std::size_t start = 0;
  while (start < x.size)
    {
      int count = 0;
      for (auto next = start; count < batch_size && next < x.size; ++count)
        {
          const auto stop = next + std::min(block_size, x.size - next);
          const auto first = next - std::min(delay, next);
          const auto last = stop + std::min(delay, x.size - stop);
          auto *row = scratch.data() + std::size_t(count) * n;
          const auto copied = std::copy(x.data + first, x.data + last, row);
          std::fill(copied, row + n, 0.);
          blocks[count] = {stop, next - first + delay};
          next = stop;
        }
      luna_fft::r2c(n, scratch, spectra, count);
      for (int b = 0; b < count; ++b)
        {
          auto *spectrum = spectra.data() + std::size_t(b) * bins;
          for (int k = 0; k < bins; ++k) spectrum[k] *= kernel[k];
        }
      luna_fft::c2r(n, spectra, scratch, count);
      for (int b = 0; b < count; ++b)
        {
          const auto *sample = scratch.data() + std::size_t(b) * n + blocks[b].offset;
          for (; start < blocks[b].stop; ++start) result[start] = *sample++ / n;
        }
    }
  return result;
}
