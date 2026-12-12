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

void CWT::run()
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




void CWT::run_wrapped()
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
