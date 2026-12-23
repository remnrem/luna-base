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
#include "dsp/filter-signal.h"
#include "helper/helper.h"
#include "param.h"

#include <cmath>
#include <complex>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>

namespace {

using complex_t = std::complex<long double>;
constexpr long double pi = 3.141592653589793238462643383279502884L;

struct band_t {
  const char * name;
  const char * label;
};

constexpr band_t bands[] = {
  { "lowpass", "low-pass" },
  { "highpass", "high-pass" },
  { "bandpass", "band-pass" },
  { "bandstop", "band-stop" }
};

complex_t bilinear( complex_t pole )
{
  return ( 1.0L + pole ) / ( 1.0L - pole );
}

} // namespace

void iir_t::init( iir_type_t type, int order, double p1, double p2, double p3, double p4 )
{
  if ( type < BUTTERWORTH_LOWPASS || type > CHEBYSHEV_BANDSTOP )
    throw std::invalid_argument( "unknown IIR filter type" );

  const bool chebyshev = type >= CHEBYSHEV_LOWPASS;
  const int band = type - ( chebyshev ? CHEBYSHEV_LOWPASS : BUTTERWORTH_LOWPASS );
  const bool lowpass = band == 0;
  const bool highpass = band == 1;
  const bool bandpass = band == 2;
  const bool bandstop = band == 3;
  const bool two_edges = bandpass || bandstop;
  const long double fs = chebyshev ? p2 : p1;
  const long double f1 = chebyshev ? p3 : p2;
  const long double f2 = chebyshev ? p4 : p3;
  const long double epsilon = chebyshev ? p1 : 0;

  if ( order < 1 || ( two_edges && order % 2 ) )
    throw std::invalid_argument( two_edges ? "IIR band-pass and band-stop require a positive even digital order"
                                           : "IIR order must be positive" );
  if ( ! std::isfinite( fs ) || fs <= 0 || ! std::isfinite( f1 ) || f1 <= 0 || f1 >= fs / 2
       || ( two_edges && ( ! std::isfinite( f2 ) || f2 <= f1 || f2 >= fs / 2 ) ) )
    throw std::invalid_argument( "IIR requires a positive sample rate and ordered cutoffs strictly between zero and Nyquist" );
  if ( chebyshev && ( ! std::isfinite( epsilon ) || epsilon <= 0 ) )
    throw std::invalid_argument( "IIR Chebyshev epsilon must be finite and positive" );

  // Prewarp the cutoff frequencies. The bilinear map below uses analog
  // frequencies scaled by 2 * fs, which cancels out of the design.
  const long double w1 = std::tan( pi * ( f1 / fs ) );
  const long double w2 = two_edges ? std::tan( pi * ( f2 / fs ) ) : w1;
  const long double center = std::sqrt( w1 ) * std::sqrt( w2 );
  const long double bandwidth = w2 - w1;
  const long double center_angle = 2 * std::atan( center );
  const bool ref_nyquist = highpass || ( bandstop && center < 1 );
  const complex_t ref = bandpass ? std::polar( 1.0L, -center_angle ) : complex_t( ref_nyquist ? -1 : 1 );
  const complex_t notch_zero = bandstop ? std::polar( 1.0L, center_angle ) : complex_t( 0 );

  const int prototype_order = two_edges ? order / 2 : order;
  // asinh(1/epsilon), splitting the logarithm to avoid overflow for small epsilon.
  const long double mu = ! chebyshev ? 0 : ( epsilon < 1
    ? std::log1p( std::hypot( 1.0L, epsilon ) ) - std::log( epsilon )
    : std::asinh( 1.0L / epsilon ) ) / prototype_order;

  std::vector<section_t> designed;
  designed.reserve( order / 2 + order % 2 );
  auto add_section = [&]( complex_t first, complex_t second, bool pair, int bandpass_zero = 0 ) {
    const complex_t pole1 = bilinear( first );
    const complex_t pole2 = pair ? bilinear( second ) : complex_t( 0 );
    const double a1 = -( pole1 + pole2 ).real();
    const double a2 = ( pole1 * pole2 ).real();

    // Confirm the rounded denominator is Schur stable.
    if ( ! ( std::abs( a2 ) < 1 && std::abs( a1 ) < 1 + a2 ) )
      throw std::invalid_argument( "IIR poles are too close to the stability boundary for these parameters" );

    complex_t zero1, zero2;
    if ( bandpass )
      {
        zero1 = bandpass_zero < 0 ? -1 : 1;
        zero2 = bandpass_zero > 0 ? 1 : -1;
      }
    else if ( bandstop )
      {
        zero1 = notch_zero;
        zero2 = std::conj( notch_zero );
      }
    else
      {
        zero1 = lowpass ? -1 : 1;
        zero2 = pair ? zero1 : complex_t( 0 );
      }

    // Evaluate the numerator and denominator as products of root distances
    // to avoid cancellation near DC and Nyquist.
    const long double numerator = std::abs( 1.0L - zero1 * ref ) * std::abs( 1.0L - zero2 * ref );
    const long double gain = std::abs( 1.0L - pole1 * ref ) * std::abs( 1.0L - pole2 * ref ) / numerator;
    const double b0 = gain;
    const double b1 = -( zero1 + zero2 ).real() * gain;
    const double b2 = ( zero1 * zero2 ).real() * gain;
    if ( ! ( b0 > 0 && std::isfinite( b0 ) && std::isfinite( b1 ) && std::isfinite( b2 ) ) )
      throw std::invalid_argument( "IIR gain cannot be represented for these parameters" );
    designed.push_back( { b0, b1, b2, a1, a2 } );
  };

  const int conjugate_pairs = prototype_order / 2;
  // Start with the most damped prototype poles. Keep the two sections
  // generated by each band transformation together to balance their gains.
  for ( int j = conjugate_pairs + prototype_order % 2 - 1; j >= 0; --j )
    {
      const bool real_pole = j == conjugate_pairs;
      const long double angle = pi * ( j + 0.5L ) / prototype_order;
      const complex_t prototype( -( chebyshev ? std::sinh( mu ) : 1 ) * std::sin( angle ),
        real_pole ? 0 : ( chebyshev ? std::cosh( mu ) : 1 ) * std::cos( angle ) );

      if ( two_edges )
        {
          // Both band transformations yield s^2 - 2*mid*s + center^2.
          // Find the larger root directly and the smaller from their product.
          const complex_t mid = ( bandpass ? prototype : 1.0L / prototype ) * ( bandwidth / 2 );
          const complex_t delta = std::sqrt( mid * mid - center * center );
          const complex_t plus = mid + delta;
          const complex_t minus = mid - delta;
          const complex_t first = std::abs( plus ) > std::abs( minus ) ? plus : minus;
          const complex_t second = center * ( center / first );
          if ( real_pole ) add_section( first, second, true );
          else
            {
              // Match the upper pole pair with Nyquist zeros and the lower
              // pair with DC zeros to limit peaks between cascade sections.
              add_section( first, std::conj( first ), true, -1 );
              add_section( second, std::conj( second ), true, 1 );
            }
        }
      else
        {
          const complex_t pole = w1 * ( lowpass ? prototype : 1.0L / prototype );
          add_section( pole, std::conj( pole ), ! real_pole );
        }
    }

  if ( chebyshev && prototype_order % 2 == 0 )
    {
      // For even prototype orders DC is at the bottom of the passband ripple.
      const long double gain = 1 / std::hypot( 1.0L, epsilon );
      designed.front().b0 *= gain;
      designed.front().b1 *= gain;
      designed.front().b2 *= gain;
      if ( designed.front().b0 == 0 )
        throw std::invalid_argument( "IIR gain underflows for these parameters" );
    }

  sections.swap( designed );
}

void iir_t::require_filter() const
{
  if ( sections.empty() ) throw std::logic_error( "IIR filter has not been initialized" );
}

double iir_t::apply_sample( double x )
{
  if ( std::isfinite( x ) )
    for ( auto & section : sections )
      {
        // Transposed direct form II, with two state values per section.
        const double y = section.b0 * x + section.state1;
        section.state1 = section.b1 * x - section.a1 * y + section.state2;
        section.state2 = section.b2 * x - section.a2 * y;
        x = y;
      }

  // A missing or overflowing sample ends the current run of filter state.
  if ( ! std::isfinite( x ) )
    for ( auto & section : sections ) section.state1 = section.state2 = 0;

  return x;
}

std::vector<double> iir_t::apply( const std::vector<double> & x )
{
  return apply( luna_fft::buffer<const double>( x ) );
}

std::vector<double> iir_t::apply( luna_fft::buffer<const double> x )
{
  require_filter();
  std::vector<double> y( x.size );
  for ( std::size_t j = 0; j < x.size; ++j ) y[j] = apply_sample( x.data[j] );
  return y;
}

Eigen::VectorXd iir_t::apply( const Eigen::VectorXd & x )
{
  require_filter();
  Eigen::VectorXd y( x.size() );
  for ( Eigen::Index j = 0; j < x.size(); ++j ) y[j] = apply_sample( x[j] );
  return y;
}

Eigen::VectorXf iir_t::apply_bwlp_f( const Eigen::VectorXf & x )
{
  require_filter();
  Eigen::VectorXf y( x.size() );
  for ( Eigen::Index j = 0; j < x.size(); ++j ) y[j] = apply_sample( x[j] );
  return y;
}

Eigen::MatrixXd dsptools::butterworth( const Eigen::MatrixXd & x, int order, int fs, double f1, double f2 )
{
  iir_t initial;
  initial.init( BUTTERWORTH_BANDPASS, order, fs, f1, f2 );
  Eigen::MatrixXd result( x.rows(), x.cols() );
  for ( Eigen::Index j = 0; j < x.cols(); ++j )
    {
      iir_t filter = initial;
      result.col(j) = filter.apply( x.col(j) );
    }
  return result;
}

void dsptools::apply_iir( edf_t & edf, param_t & param )
{
  const bool butterworth = param.has( "butterworth" );
  if ( butterworth == param.has( "chebyshev" ) )
    {
      Helper::halt( "IIR requires either butterworth or chebyshev" );
      return;
    }

  int band = -1;
  for ( int j = 0; j < static_cast<int>( std::size(bands) ); ++j )
    if ( param.has( bands[j].name ) )
      {
        if ( band >= 0 )
          {
            Helper::halt( "IIR requires one of lowpass, highpass, bandpass or bandstop" );
            return;
          }
        band = j;
      }
  if ( band < 0 )
    {
      Helper::halt( "IIR requires one of lowpass, highpass, bandpass or bandstop" );
      return;
    }

  const bool two_edges = band >= 2;
  const auto cutoffs = param.dblvector( bands[band].name );
  if ( cutoffs.size() != ( two_edges ? 2 : 1 ) )
    {
      Helper::halt( "invalid cutoff count for IIR " + std::string( bands[band].name ) );
      return;
    }
  const double f1 = cutoffs[0];
  const double f2 = two_edges ? cutoffs[1] : 0;

  const auto spec = param.dblvector( butterworth ? "butterworth" : "chebyshev" );
  if ( spec.size() != ( butterworth ? 1 : 2 ) )
    {
      Helper::halt( butterworth ? "expecting butterworth=<order>" : "expecting chebyshev=<order>,<epsilon>" );
      return;
    }
  if ( ! ( spec[0] >= 1 && spec[0] <= std::numeric_limits<int>::max() && std::floor( spec[0] ) == spec[0] ) )
    {
      Helper::halt( "IIR order must be a positive integer" );
      return;
    }
  const int order = spec[0];
  const double epsilon = butterworth ? 0 : spec[1];
  const auto type = static_cast<iir_type_t>( band + ( butterworth ? BUTTERWORTH_LOWPASS : CHEBYSHEV_LOWPASS ) );
  const bool silent = param.has( "silent" );
  const bool timing = param.has( "timing" );
  const auto signals = edf.header.signal_list( param.requires( "sig" ), true );

  if ( ! silent ) report_filter_channels( signals );

  // Validate and design all filters before replacing any channel.
  std::map<double,iir_t> initial;
  for ( int j = 0; j < signals.size(); ++j )
    {
      const double fs = edf.header.sampling_freq( signals(j) );
      if ( ! std::isfinite( fs ) || fs <= 0 )
        {
          Helper::halt( "FILTER invalid sample rate for " + signals.label(j) );
          return;
        }
      auto entry = initial.try_emplace( fs );
      if ( ! entry.second ) continue;
      try {
        if ( butterworth ) entry.first->second.init( type, order, fs, f1, f2 );
        else entry.first->second.init( type, order, epsilon, fs, f1, f2 );
      } catch ( const std::invalid_argument & e ) {
        Helper::halt( "FILTER " + signals.label(j) + " (" + Helper::dbl2str( fs ) + " Hz): " + e.what() );
        return;
      }

      if ( ! silent )
        {
          logger << "  " << ( butterworth ? "Butterworth" : "Chebyshev type I" ) << " IIR "
                 << bands[band].label << ", order " << order << ", fs " << fs
                 << " Hz, " << ( butterworth ? "-3 dB at " : "passband at " ) << f1;
          if ( two_edges ) logger << " and " << f2;
          logger << " Hz";
          if ( ! butterworth ) logger << ", epsilon " << epsilon;
          logger << "\n";
        }
    }

  for ( int j = 0; j < signals.size(); ++j )
    {
      iir_t filter = initial.at( edf.header.sampling_freq( signals(j) ) );
      filter_signal( edf, signals(j), timing, [&]( luna_fft::buffer<const double> data ) {
        return filter.apply( data );
      } );
    }
}
