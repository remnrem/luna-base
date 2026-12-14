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

#include "cwt.h"
#include <iostream>
#include <vector>
#include <cmath>
#include <complex>

#include "miscmath/miscmath.h"
#include "fftw/fftwrap.h"

#include <map>
#include <memory>
#include <mutex>
#include <tuple>


std::vector<dcomp> CWT::wavelet( const int fi )
{
  
  // based on 'time' variable

  // Definition: a complex Morlet wavelet is
  // cmor(x) = (pi*Fb)^{-0.5} * exp(2*i*pi*Fc*x) * exp(-(x^2)/Fb)
  
  // depending on two parameters:
  //  Fb is a bandwidth parameter
  //  Fc is a wavelet center frequency

  const int n = time.size();

  std::vector<dcomp> w(n);
  
  // constant
  dcomp k( 1.0 / sqrt( fb[fi] * M_PI ) , 0 );  
  
  for (int i=0;i<n;i++)
    {
      w[i] = k 
	* exp( dcomp( 2 * M_PI * fc[fi] * time[i] , 0 ) * dcomp(0,1) ) 
	* exp( dcomp(  - (time[i]*time[i]) / fb[fi] , 0 ) );      
    }

  return w;
}

std::vector<dcomp> CWT::alt_wavelet( const int fi )
{

  // alternate formulat/parameterization of wavelets
  // based on 'time' variable

  // depending on two parameters:
  //  FWHM is a bandwidth parameter
  //  Fc is a wavelet center frequency

  // also get empirical FWHM
  
  const int n = time.size();

  std::vector<dcomp> w(n);
  
  for (int i=0;i<n;i++)
    {
      w[i] = 
	exp( dcomp( 0 , 2 * M_PI * fc[fi] * time[i] ) ) 
	* exp( dcomp(  -4 * log(2.0) * (time[i]*time[i]) / (fwhm[fi]*fwhm[fi]) , 0 ) );      
    }

   // for (int i=0;i<n;i++)
   //   std::cout << "wavelet " << fc[fi] << "\t"
   // 	       << dcomp( 0 , 2 * M_PI * fc[fi] * time[i] ) << "\t"
   // 	       << exp( dcomp( 0 , 2 * M_PI * fc[fi] * time[i] ) ) << "\t"
   // 	       << std::exp( dcomp( 0 , 2 * M_PI * fc[fi] * time[i] ) ) << "\n";

   //       std::real(w[i]) << "\t" << std::imag(w[i] )  << "\n";

  return w;
}


double CWT::alt_empirical_fwhm( const int fi )
{

  // for the alternate parameterization of CWT,
  // get empirical time-domain FWHM (from the Gaussian)
  
  // depending on two parameters:
  //  FWHM is a bandwidth parameter
  //  Fc is a wavelet center frequency

  const int n = time.size();
  
  std::vector<double> g(n);
  
  for (int i=0;i<n;i++)
    g[i] = exp( -4 * log(2.0) * (time[i]*time[i]) / (fwhm[fi]*fwhm[fi]) );      
    
  int mid_idx = MiscMath::nearest_idx( g , 1 );
  int lwr_idx = MiscMath::nearest_idx( g , 0.5 , 0 , mid_idx );
  int upr_idx = MiscMath::nearest_idx( g , 0.5 , mid_idx , -1 );
  
  return time[ upr_idx ] - time[ lwr_idx ];
  
}



namespace {
std::vector<dcomp> data_spectrum(const std::vector<double> &signal, int length)
{
  if (signal.size() > length) Helper::halt("CWT data exceeds convolution length");
  std::vector<dcomp> spectrum(length);
  std::copy(signal.begin(), signal.end(), spectrum.begin());
  luna_fft::c2c(length, spectrum, spectrum, luna_fft::direction::forward);
  return spectrum;
}

// Reuse the padded wavelet storage for its spectrum and the inverse product.
void convolve_wavelet(const std::vector<dcomp> &spectrum, std::vector<dcomp> &wavelet)
{
  const int n = spectrum.size();
  if (wavelet.size() > n) Helper::halt("wavelet exceeds convolution length");
  wavelet.resize(n);
  luna_fft::c2c(n, wavelet, wavelet, luna_fft::direction::forward);
  const auto peak = MiscMath::max(wavelet);
  for (int i = 0; i < n; ++i)
    wavelet[i] = spectrum[i] * ((dcomp(2, 0) * wavelet[i]) / peak);
  luna_fft::c2c(n, wavelet, wavelet, luna_fft::direction::backward);
  for (auto &value : wavelet) value *= 1. / n;
}
}

void CWT::run_legacy()
{

  //
  // Any baseline normalization?
  //

  bool baseline_normalization = true;
  
  
  //
  // Initialize
  //
  
  // Frex x ( time x trials )
  
  eegpower.resize( num_frex );
  rawpower.resize( num_frex );
  ph.resize( num_frex ); 
  for (int i=0;i<num_frex;i++) 
    {
      eegpower[i].resize( num_pnts , 0 );
      rawpower[i].resize( num_pnts , 0 );
      ph[i].resize( num_pnts , 0 );
    }


  if ( store_real_imag )
    {
      conv_complex.resize( num_frex );
    }
  


  //
  // Frequencies with different kernel widths can share a padded length.
  std::vector<dcomp> eegfftX;
  for (int fi=0;fi<num_frex;fi++)
    {
      
       //
      // Set timeline for this wavelet (or is fixed already under alt_spec) 
      //
	    
      if ( ! alt_spec ) 
	{
	  set_timeframe( fc[fi] );  
	}
      else
	set_timeframe( 50.0 / wlen[fi] );

      
      //
      if (eegfftX.size() != n_conv_pow2)
        eegfftX = data_spectrum(*data, n_conv_pow2);
      auto convolution = alt_spec ? alt_wavelet(fi) : wavelet(fi);
      convolve_wavelet(eegfftX, convolution);
      const int offset = half_of_wavelet_size - 1;
      if (offset < 0 || std::size_t(offset) + data->size() > convolution.size())
        Helper::halt("invalid CWT convolution geometry");
      const auto *eegconv = convolution.data() + offset;

      // extract phase from the convolution
      //

      for (int i=0; i<num_pnts*num_trials; i++)
	ph[fi][i] = atan2( eegconv[i].imag() , eegconv[i].real() );
      
      
      //
      // optionally, extract real/imag parts
      //

      if ( store_real_imag )
	{	  
	  // nb. num_trials == 1 always... 
	  conv_complex[fi].resize( num_pnts * num_trials ); 
	  for (int i=0; i<num_pnts*num_trials; i++)
	    conv_complex[fi][i] = eegconv[i] ;

	}
      
      //
      // Put results back into pnts x trials matrix; take power
      // abs(X)^2; average over trials to get a pnts-length vector of
      // average power
      //
      
      int cnt = 0;
      std::vector<double> temppower( num_pnts , 0 );
      for (int i=0; i<num_pnts; i++)
	{
	  double x = 0;
	  for (int t=0; t<num_trials; t++)
	    x += pow( abs( eegconv[ cnt + t*num_pnts ] ) , 2 ); 
	  ++cnt;
	  temppower[i] = num_trials > 1 ? x / (double)num_trials : x ;
	}


      //
      // Record in freq x time-point matrix; use the 'baseline
      // correction based on 'all' time-points, i.e. to get dB
      //

      double baseline       = 0;
      int    baseline_n     = 0;
      int    baseline_start = 0;
      int    baseline_stop  = num_pnts; // 1 past index

      if ( baseline_normalization )
	{

	  for (int i = baseline_start; i < baseline_stop; i++ ) { baseline += temppower[i]; baseline_n++; } 
	  baseline /= (double)baseline_n;
	  
	  // i.e. express as dB over entire night, i.e. 10log10(ratio)
	  for (int i=0; i<num_pnts; i++) eegpower[fi][i] = 10*log10( temppower[i]/baseline );
	}
      else
	{
	  for (int i=0; i<num_pnts; i++) eegpower[fi][i] = 10*log10( temppower[i] );
	}

      // save non-dB version too
      rawpower[fi] = temppower;
    }

}




void CWT::run_wrapped_legacy()
{

  //
  // Alternate parameterization, for a wrapped wavelet and fixed time-frame
  // following Cox & Fell
  //

  //
  // Initialize
  //
  
  // num_frex  : number of wavelets to apply

  eegpower.resize( num_frex );
  rawpower.resize( num_frex );
  ph.resize( num_frex ); 
  for (int i=0;i<num_frex;i++) 
    {
      eegpower[i].resize( num_pnts , 0 );
      rawpower[i].resize( num_pnts , 0 );
      ph[i].resize( num_pnts , 0 );
      conv_complex.resize( num_frex );
    }

 
  int Ldata = data->size();

  int Ltapr = time.size();

  int Lconv1 = Ldata + Ltapr - 1;  

  int Lconv  = MiscMath::nextpow2( Lconv1 );

  // for wrapped wavelet
  int middlePaddingLength = Lconv - Ltapr ;

  int half1_idx = floor( Ltapr / 2 ) - 1 ;
  int half2_idx = floor( Ltapr / 2 ) ;

  // std::cout << " sizes : Ldata " << Ldata << "\n"
  // 	    << " Ltapr " << Ltapr << "\n"
  // 	    << " Lconv1 " << Lconv1 << "\n"
  // 	    << " Lconv " << Lconv << "\n"
  // 	    << " middlePaddingLength " << middlePaddingLength << "\n";
  
  // std::cout << "hh = " << half1_idx << " " << half1_idx << " " << Ltapr << "\n";
  
  //
  // Initial FFT of data 
  //
      
  const auto eegfftX = data_spectrum(*data, Lconv);
  for (int fi=0;fi<num_frex;fi++)
    {
      
      //
      // Generate wavelet 
      //

      set_timeframe( 50.0 / wlen[fi] );

      std::vector<dcomp> w0 = alt_wavelet(fi) ;
      
      //
      // Wrap wavelet? ( second half, padding, first half )
      //
      
      std::vector<dcomp> w( Lconv , dcomp(0,0) );
      int cc = 0;
      for (int i= half2_idx; i < Ltapr ; i++ ) w[ cc++ ] = w0[ i ];
      // skip middle zeros
      cc += middlePaddingLength;
      for (int i= 0; i <= half1_idx ; i++ ) w[ cc++ ] = w0[ i ];
      
      convolve_wavelet(eegfftX, w);
      w.resize(Ldata);
      const auto &eegconv = w;

      // extract phase from the convolution
      //

      for (int i=0; i < Ldata ; i++)
	ph[fi][i] = atan2( eegconv[i].imag() , eegconv[i].real() );


      //
      // extract real/imag parts
      //

      conv_complex[fi] = eegconv;

      //
      // wavelet power: abx(X)^2, dB/normalized and raw
      //
      
      for (int i=0;i<num_pnts;i++)
	{
	  rawpower[fi][i] = pow( abs( eegconv[i] ) , 2 );
	}

      //
      // Baseline normalized
      //

      double baseline = MiscMath::mean( rawpower[fi] );

      // i.e. express as dB over entire night, i.e. 10log10(ratio)
      for (int i=0; i<num_pnts; i++) eegpower[fi][i] = 10*log10( rawpower[fi][i]/baseline );
        

      //
      // next frequency/wavelet
      //
    }
    
}



//
// Dispatch: legacy vs default (fast) implementation
//

void CWT::run()
{
  ran_legacy = use_legacy;
  if ( use_legacy ) run_legacy();
  else run_fast();
}

void CWT::run_wrapped()
{
  ran_legacy = use_legacy;
  if ( use_legacy ) run_wrapped_legacy();
  else run_wrapped_fast();
}


//
// Process-wide cache of normalized wavelet spectra.  An entry holds
// (2 * W[i]) / peak, i.e. exactly the per-bin factor the legacy code
// computes, so the convolution product is unchanged; it is keyed on
// everything that determines the sampled, padded wavelet.
//

namespace {

typedef std::tuple<int,double,double,double,double,int> wavelet_key_t; // mode, srate, fc, fb|fwhm, wlen, length

struct wavelet_cache_t {
  std::mutex mutex;
  std::map<wavelet_key_t, std::shared_ptr<const std::vector<dcomp> > > entries;
  std::size_t bytes = 0;
  std::size_t limit = std::size_t(256) << 20;
};

wavelet_cache_t & wavelet_cache()
{
  static wavelet_cache_t cache;
  return cache;
}

std::shared_ptr<const std::vector<dcomp> > normalized_spectrum( std::vector<dcomp> w , const int n )
{
  if ( (int)w.size() > n ) Helper::halt( "wavelet exceeds convolution length" );
  w.resize( n );
  luna_fft::c2c( n , w , w , luna_fft::direction::forward );
  const auto peak = MiscMath::max( w );
  for ( int i = 0; i < n; ++i )
    w[i] = ( dcomp( 2 , 0 ) * w[i] ) / peak;
  return std::make_shared<const std::vector<dcomp> >( std::move( w ) );
}

template<typename Build>
std::shared_ptr<const std::vector<dcomp> > cached_spectrum( const wavelet_key_t & key , const int n , Build build )
{
  wavelet_cache_t & cache = wavelet_cache();
  {
    std::lock_guard<std::mutex> lock( cache.mutex );
    auto hit = cache.entries.find( key );
    if ( hit != cache.entries.end() ) return hit->second;
  }

  auto spectrum = normalized_spectrum( build() , n );
  const std::size_t bytes = spectrum->size() * sizeof( dcomp );

  std::lock_guard<std::mutex> lock( cache.mutex );
  if ( bytes <= cache.limit )
    {
      if ( cache.bytes + bytes > cache.limit ) { cache.entries.clear(); cache.bytes = 0; }
      if ( cache.entries.emplace( key , spectrum ).second ) cache.bytes += bytes;
    }
  return spectrum;
}

// inverse transform of data spectrum x wavelet factor
std::vector<dcomp> convolve_cached( const std::vector<dcomp> & spectrum , const std::vector<dcomp> & factor )
{
  const int n = spectrum.size();
  if ( (int)factor.size() != n ) Helper::halt( "internal error: CWT spectrum length mismatch" );
  std::vector<dcomp> out( n );
  for ( int i = 0; i < n; ++i ) out[i] = spectrum[i] * factor[i];
  luna_fft::c2c( n , out , out , luna_fft::direction::backward );
  for ( auto & value : out ) value *= 1. / n;
  return out;
}

} // namespace


void CWT::set_cache_limit_mb( double mb )
{
  wavelet_cache_t & cache = wavelet_cache();
  std::lock_guard<std::mutex> lock( cache.mutex );
  cache.limit = mb <= 0 ? 0 : std::size_t( mb * 1024.0 * 1024.0 );
  if ( cache.bytes > cache.limit ) { cache.entries.clear(); cache.bytes = 0; }
}

void CWT::clear_cache()
{
  wavelet_cache_t & cache = wavelet_cache();
  std::lock_guard<std::mutex> lock( cache.mutex );
  cache.entries.clear();
  cache.bytes = 0;
}


void CWT::store_fast( const int fi , const dcomp * conv , const bool keep_complex )
{
  const int n = num_pnts * num_trials;

  if ( want_phase )
    {
      ph[fi].resize( n );
      for ( int i = 0; i < n; ++i )
	ph[fi][i] = atan2( conv[i].imag() , conv[i].real() );
    }

  if ( keep_complex )
    conv_complex[fi].assign( conv , conv + n );

  std::vector<double> & power = rawpower[fi];
  compute_power( conv , power );

  // whole-trace mean, the reference for dB in result()
  double b = 0;
  for ( int i = 0; i < num_pnts; ++i ) b += power[i];
  baseline[fi] = b / (double)num_pnts;
}


void CWT::compute_power(const dcomp * conv, std::vector<double> & power) const
{
  // power |X|^2, averaged over trials
  power.assign( num_pnts , 0 );
  for ( int i = 0; i < num_pnts; ++i )
    {
      double x = 0;
      for ( int t = 0; t < num_trials; ++t )
	x += std::norm( conv[ i + t * num_pnts ] );
      power[i] = num_trials > 1 ? x / (double)num_trials : x;
    }
}

void CWT::for_each_power(const std::function<void(int, std::vector<double> &)> & visit)
{
  ran_legacy = false;
  run_fast( visit );
}

void CWT::run_fast(const std::function<void(int, std::vector<double> &)> & visit)
{
  eegpower.clear();
  conv_complex.clear();
  std::vector<double> row;
  rawpower.assign( num_frex , std::vector<double>() );
  ph.assign( num_frex , std::vector<double>() );
  baseline.assign( num_frex , 0 );
  if ( store_real_imag ) conv_complex.assign( num_frex , std::vector<dcomp>() );

  std::vector<dcomp> eegfftX;
  double timeframe = 0;
  for ( int fi = 0; fi < num_frex; fi++ )
    {
      // as legacy: timeline per wavelet (fixed window under alt_spec)
      const double current_timeframe = alt_spec ? 50.0 / wlen[fi] : fc[fi];
      if ( current_timeframe != timeframe )
        {
          set_timeframe( current_timeframe );
          timeframe = current_timeframe;
        }

      if ( eegfftX.size() != n_conv_pow2 )
        eegfftX = data_spectrum( *data , n_conv_pow2 );

      const wavelet_key_t key( alt_spec ? 1 : 0 , srate , fc[fi] ,
			       alt_spec ? fwhm[fi] : fb[fi] ,
			       alt_spec ? wlen[fi] : 0.0 , n_conv_pow2 );

      auto factor = cached_spectrum( key , n_conv_pow2 , [&] { return alt_spec ? alt_wavelet(fi) : wavelet(fi); } );

      const auto convolution = convolve_cached( eegfftX , *factor );

      const int offset = half_of_wavelet_size - 1;
      if ( offset < 0 || std::size_t(offset) + data->size() > convolution.size() )
        Helper::halt( "invalid CWT convolution geometry" );

      if ( visit )
        {
          compute_power( convolution.data() + offset , row );
          visit( fi , row );
        }
      else
        store_fast( fi , convolution.data() + offset , store_real_imag );
    }
}


void CWT::run_wrapped_fast()
{
  // as run_wrapped_legacy(): Cox & Fell wrapped wavelet, fixed time-frame;
  // the complex transform is always kept

  rawpower.assign( num_frex , std::vector<double>() );
  ph.assign( num_frex , std::vector<double>() );
  baseline.assign( num_frex , 0 );
  conv_complex.assign( num_frex , std::vector<dcomp>() );
  eegpower.clear();

  const int Ldata = data->size();
  const int Ltapr = time.size();
  const int Lconv = MiscMath::nextpow2( Ldata + Ltapr - 1 );
  const int middlePaddingLength = Lconv - Ltapr ;
  const int half1_idx = floor( Ltapr / 2 ) - 1 ;
  const int half2_idx = floor( Ltapr / 2 ) ;

  const auto eegfftX = data_spectrum( *data , Lconv );

  for ( int fi = 0; fi < num_frex; fi++ )
    {
      set_timeframe( 50.0 / wlen[fi] );

      const wavelet_key_t key( 2 , srate , fc[fi] , fwhm[fi] , wlen[fi] , Lconv );

      auto factor = cached_spectrum( key , Lconv , [&] {
	  std::vector<dcomp> w0 = alt_wavelet(fi) ;
	  std::vector<dcomp> w( Lconv , dcomp(0,0) );
	  int cc = 0;
	  for (int i= half2_idx; i < Ltapr ; i++ ) w[ cc++ ] = w0[ i ];
	  cc += middlePaddingLength;
	  for (int i= 0; i <= half1_idx ; i++ ) w[ cc++ ] = w0[ i ];
	  return w;
	} );

      const auto convolution = convolve_cached( eegfftX , *factor );

      store_fast( fi , convolution.data() , true );
    }
}
