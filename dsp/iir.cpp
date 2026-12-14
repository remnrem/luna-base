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

#include "dsp/iir.h"
#include "dsp/filter.h"
#include "dsp/filter-signal.h"

#include "helper/helper.h"
#include "helper/logger.h"
#include "fftw/fftwrap.h"
#include "db/db.h"
#include "param.h"

#include "edf/slice.h"
#include "edf/edf.h"
#include "dsp/ngaus.h"

#include <set>

extern logger_t logger;

extern writer_t writer;


Eigen::MatrixXd dsptools::butterworth( const Eigen::MatrixXd & X , int order , int fs, double f1, double f2 )
{

  const int r = X.rows();
  const int c = X.cols();
  Eigen::MatrixXd F = Eigen::MatrixXd::Zero( r , c );  
  
  for (int j=0; j<c; j++)
    {
      iir_t iir;
      iir.init( BUTTERWORTH_BANDPASS , order, fs , f1, f2 );
      F.col(j) = iir.apply( X.col(j) );
    }

  return F;
  
}

void dsptools::apply_iir( edf_t & edf , param_t & param )
{
  const bool silent = param.has( "silent" );
  const bool timing = param.has( "timing" );
  const bool butterworth = param.has( "butterworth" );
  if ( butterworth == param.has( "chebyshev" ) )
    Helper::halt( "IIR requires either butterworth or chebyshev" );

  struct band_t {
    const char * option;
    const char * label;
    iir_type_t butterworth;
    iir_type_t chebyshev;
    std::size_t edges;
  };
  const band_t bands[] = {
    {"lowpass", "low-pass", BUTTERWORTH_LOWPASS, CHEBYSHEV_LOWPASS, 1},
    {"highpass", "high-pass", BUTTERWORTH_HIGHPASS, CHEBYSHEV_HIGHPASS, 1},
    {"bandpass", "band-pass", BUTTERWORTH_BANDPASS, CHEBYSHEV_BANDPASS, 2},
    {"bandstop", "band-stop", BUTTERWORTH_BANDSTOP, CHEBYSHEV_BANDSTOP, 2}
  };
  const band_t * band = nullptr;
  for ( const auto & candidate : bands )
    if ( param.has( candidate.option ) )
      {
        if ( band ) Helper::halt( "IIR requires one of lowpass, highpass, bandpass or bandstop" );
        band = &candidate;
      }
  if ( ! band ) Helper::halt( "IIR requires one of lowpass, highpass, bandpass or bandstop" );
  const auto cutoffs = param.dblvector( band->option );
  if ( cutoffs.size() != band->edges ) Helper::halt( "invalid cutoff count for IIR " + std::string( band->option ) );
  const double f1 = cutoffs[0];
  const double f2 = band->edges == 2 ? cutoffs[1] : 0;

  const auto specification = param.dblvector( butterworth ? "butterworth" : "chebyshev" );
  if ( specification.size() != ( butterworth ? 1 : 2 ) )
    Helper::halt( butterworth ? "expecting butterworth=<order>" : "expecting chebyshev=<order>,<eps>" );
  const int order = specification[0];
  const double epsilon = butterworth ? 0 : specification[1];
  const int section_order = band->edges == 2 ? 4 : 2;
  const int effective_order = order / section_order * section_order;

  const auto signals = edf.header.signal_list( param.requires( "sig" ) , true );
  if ( ! silent ) report_filter_channels( signals );

  std::set<int> reported_rates;
  for ( int s = 0; s < signals.size(); ++s )
    {
      const int fs = edf.header.sampling_freq( signals(s) );
      if ( ! silent && reported_rates.insert( fs ).second )
        {
          const bool half_power = butterworth && effective_order > 0 && f1 > 0 && f1 < fs/2.0
            && ( band->edges == 1 || ( f2 > f1 && f2 < fs/2.0 ) );
          logger << "  " << ( butterworth ? "Butterworth" : "Chebyshev" ) << " IIR " << band->label
                 << ", order " << effective_order << ", fs " << fs << " Hz";
          logger << ( half_power ? ", -3 dB at " : band->edges == 2 ? ", design edges " : ", design edge " ) << f1;
          if ( band->edges == 2 ) logger << " and " << f2;
          logger << " Hz";
          if ( ! butterworth ) logger << ", epsilon " << epsilon;
          logger << "\n";
        }
      iir_t iir;
      if ( butterworth ) iir.init( band->butterworth , order , fs , f1 , f2 );
      else iir.init( band->chebyshev , order , epsilon , fs , f1 , f2 );
      filter_signal( edf , signals(s) , timing , [&]( luna_fft::buffer<const double> data ) {
        return iir.apply( data );
      } );
    }
}

// implements Butterworth and Chebyshev IIR filters

iir_t::iir_t()
{
  bwlp = NULL;
  bwhp = NULL;
  bwbp = NULL;
  bwbs = NULL;
  chelp = NULL;
  chehp = NULL;
  chebp = NULL;
  chebs = NULL;  
}

void iir_t::init( iir_type_t type , int order , double p1, double p2 , double p3 , double p4 )
{

  //                               p1  p2  p3   p4
  // type == BUTTERWORTH_    order sr  f1 (f2)
  // type == CHEBYSHEV       order eps sr  f1  (f2)

  // 
  // CHEBandPass* create_che_band_pass_filter(int order, FTR_PRECISION epsilon, FTR_PRECISION sampling_frequency, FTR_PRECISION lower_half_power_frequency, FTR_PRECISION upper_half_power_frequency);

  if ( type == BUTTERWORTH_LOWPASS )
    bwlp = create_bw_low_pass_filter( order , p1 , p2 );
  else if ( type == BUTTERWORTH_HIGHPASS )
    bwhp = create_bw_high_pass_filter( order , p1 , p2 );
  else if ( type == BUTTERWORTH_BANDPASS )
    bwbp = create_bw_band_pass_filter( order , p1 , p2 , p3 );
  else if ( type == BUTTERWORTH_BANDSTOP )
    bwbs = create_bw_band_stop_filter( order , p1 , p2 , p3 );
  else if ( type == CHEBYSHEV_LOWPASS )
    chelp = create_che_low_pass_filter( order , p1 , p2 , p3 );
  else if ( type == CHEBYSHEV_HIGHPASS )
    chehp = create_che_high_pass_filter( order , p1 , p2 , p3 );
  else if ( type == CHEBYSHEV_BANDPASS )
    chebp = create_che_band_pass_filter( order , p1 , p2 , p3 , p4 );
  else if ( type == CHEBYSHEV_BANDSTOP )
    chebs = create_che_band_stop_filter( order , p1 , p2 , p3 , p4 );


  
}


iir_t::~iir_t( )
{
  if ( bwlp != NULL ) free_bw_low_pass( bwlp );
  if ( bwhp != NULL ) free_bw_high_pass( bwhp );
  if ( bwbp != NULL ) free_bw_band_pass( bwbp );
  if ( bwbs != NULL ) free_bw_band_stop( bwbs );

  if ( chelp != NULL ) free_che_low_pass( chelp );
  if ( chehp != NULL ) free_che_high_pass( chehp );
  if ( chebp != NULL ) free_che_band_pass( chebp );
  if ( chebs != NULL ) free_che_band_stop( chebs );

}


std::vector<double> iir_t::apply( const std::vector<double> & x )
{
  return apply( luna_fft::buffer<const double>( x ) );
}

std::vector<double> iir_t::apply( luna_fft::buffer<const double> samples )
{
  const std::size_t n = samples.size;
  const double * x = samples.data;
  std::vector<double> y( n , 0 );
  
  if ( bwlp != NULL )
    {
      for (std::size_t i=0; i<n; i++) y[i] = bw_low_pass( bwlp , x[i] );
      return y;
    }

  if ( bwhp != NULL )
    {
      for (std::size_t i=0; i<n; i++) y[i] = bw_high_pass( bwhp , x[i] );
      return y;
    }
    
  if ( bwbp != NULL )
    {
      for (std::size_t i=0; i<n; i++) y[i] = bw_band_pass( bwbp , x[i] );
      return y;
    }
    
  if ( bwbs != NULL )
    {
      for (std::size_t i=0; i<n; i++) y[i] = bw_band_stop( bwbs , x[i] );
      return y;
    }

  
  if ( chelp != NULL )
    {
      for (std::size_t i=0; i<n; i++) y[i] = che_low_pass( chelp , x[i] );
      return y;
    }

  if ( chehp != NULL )
    {
      for (std::size_t i=0; i<n; i++) y[i] = che_high_pass( chehp , x[i] );
      return y;
    }
    
  if ( chebp != NULL )
    {
      for (std::size_t i=0; i<n; i++) y[i] = che_band_pass( chebp , x[i] );
      return y;
    }
    
  if ( chebs != NULL )
    {
      for (std::size_t i=0; i<n; i++) y[i] = che_band_stop( chebs , x[i] );
      return y;
    }
  
  return y;
  
}



Eigen::VectorXd iir_t::apply( const Eigen::VectorXd & x )
{
  const int n = x.size();

  Eigen::VectorXd y = Eigen::VectorXd::Zero( n );
  
  if ( bwbp != NULL )
    {
      for (int i=0; i<n; i++) y[i] = bw_band_pass( bwbp , x[i] );
      return y;
    }
  else
    Helper::halt( "internal Eigen BWBP error" );
    
  return y;
  
}

Eigen::VectorXf iir_t::apply_bwlp_f( const Eigen::VectorXf & x )
{
  const int n = x.size();
  
  Eigen::VectorXf y = Eigen::VectorXf::Zero( n );
  
  if ( bwlp != NULL )
    {
      for (int i=0; i<n; i++) y[i] = bw_low_pass( bwlp , x[i] );
      return y;
    }
  else
    Helper::halt( "internal Eigen BWLP error" );
  
  return y;
  
}
