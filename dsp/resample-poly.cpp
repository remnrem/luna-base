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

#include "dsp/resample-poly.h"

#include <cmath>
#include <cstdint>
#include <vector>

#include "libsamplerate/samplerate.h"

// libsamplerate's own coefficient tables (unmodified vendored headers)
typedef float coeff_t;
#include "libsamplerate/fastest_coeffs.h"
#include "libsamplerate/mid_qual_coeffs.h"
#include "libsamplerate/high_qual_coeffs.h"


//
// The arithmetic below mirrors dsp/libsamplerate/src_sinc.c
// (sinc_mono_vari_process, calc_output_single, prepare_data) and
// common.h (fmod_one); keep the two in step.
//

//
// Multiply-add: libsamplerate's C code is compiled with floating-point
// contraction (the compiler default), so on targets with hardware FMA its
// "icoeff = c0 + f * dc" and "left += icoeff * x" are fused.  Fuse the same
// operations explicitly here so results stay bit-identical; elsewhere (e.g.
// x86-64 without -mfma) neither side fuses.
//

#if defined(__FP_FAST_FMA) || defined(__FMA__) || defined(__ARM_FEATURE_FMA)
#define LUNA_MADD(a,b,c) std::fma( (a) , (b) , (c) )
#else
#define LUNA_MADD(a,b,c) ( (a) * (b) + (c) )
#endif

namespace {

  typedef int32_t increment_t;                      // as src_sinc.c
  const int    SHIFT_BITS = 12;
  const double FP_ONE     = (double)( ((increment_t)1) << SHIFT_BITS );
  const double INV_FP_ONE = 1.0 / FP_ONE;

  inline increment_t double_to_fp( double x ) { return (increment_t)( lrint( x * FP_ONE ) ); }
  inline increment_t int_to_fp( int x ) { return ((increment_t)(x)) << SHIFT_BITS; }
  inline int fp_to_int( increment_t x ) { return x >> SHIFT_BITS; }
  inline increment_t fp_fraction_part( increment_t x ) { return x & ( (((increment_t)1) << SHIFT_BITS) - 1 ); }
  inline double fp_to_double( increment_t x ) { return fp_fraction_part( x ) * INV_FP_ONE; }

  inline double fmod_one( double x )
  {
    double res = x - lrint( x );
    if ( res < 0.0 ) return res + 1.0;
    return res;
  }

  struct table_t {
    const coeff_t * coeffs;
    int coeff_half_len;
    int index_inc;
  };

  bool sinc_table( int converter , table_t & t )
  {
    // as sinc_set_converter(): coeff_half_len = ARRAY_LEN(coeffs) - 2
    switch ( converter )
      {
      case SRC_SINC_FASTEST :
	t.coeffs = fastest_coeffs.coeffs;
	t.coeff_half_len = (int)( sizeof( fastest_coeffs.coeffs ) / sizeof( coeff_t ) ) - 2;
	t.index_inc = fastest_coeffs.increment;
	return true;
      case SRC_SINC_MEDIUM_QUALITY :
	t.coeffs = slow_mid_qual_coeffs.coeffs;
	t.coeff_half_len = (int)( sizeof( slow_mid_qual_coeffs.coeffs ) / sizeof( coeff_t ) ) - 2;
	t.index_inc = slow_mid_qual_coeffs.increment;
	return true;
      case SRC_SINC_BEST_QUALITY :
	t.coeffs = slow_high_qual_coeffs.coeffs;
	t.coeff_half_len = (int)( sizeof( slow_high_qual_coeffs.coeffs ) / sizeof( coeff_t ) ) - 2;
	t.index_inc = slow_high_qual_coeffs.increment;
	return true;
      default:
	return false;
      }
  }

  // small open-addressing map: filter start index -> phase id
  // (Fibonacci hashing on the high bits: keys are often multiples of a
  // large power of two, so low bits alone would collide)
  struct phase_map_t {
    std::vector<increment_t> keys;
    std::vector<int> ids;
    uint32_t mask = 0;
    int shift = 0;
    int size = 0;

    explicit phase_map_t( int capacity )
    {
      uint32_t m = 16; int bits = 4;
      while ( m < 2u * (uint32_t)capacity ) { m <<= 1; ++bits; }
      keys.assign( m , -1 );
      ids.assign( m , -1 );
      mask = m - 1;
      shift = 32 - bits;
    }

    uint32_t slot( increment_t k ) const { return ( (uint32_t)k * 2654435761u ) >> shift; }

    // returns id; new keys get the next id
    int find_or_add( increment_t k )
    {
      uint32_t h = slot( k );
      while ( true )
	{
	  if ( keys[h] == k ) return ids[h];
	  if ( keys[h] == -1 ) { keys[h] = k; ids[h] = size; return size++; }
	  h = ( h + 1 ) & mask;
	}
    }

    int find( increment_t k ) const
    {
      uint32_t h = slot( k );
      while ( keys[h] != k ) h = ( h + 1 ) & mask;
      return ids[h];
    }
  };

  // libsamplerate's input-position accumulator, one step per output sample
  struct position_t {
    double input_index = 0.0;  // fractional position, in [0,1)
    long   base = 0;           // input sample at/before the output point
    double inv_ratio;
    explicit position_t( double ratio ) : inv_ratio( 1.0 / ratio )
    {
      // last_position = 0 at the start
      const double rem = fmod_one( input_index );
      base += lrint( input_index - rem );
      input_index = rem;
    }
    void next()
    {
      input_index += inv_ratio;
      const double rem = fmod_one( input_index );
      base += lrint( input_index - rem );
      input_index = rem;
    }
  };

  // limits: beyond these, use libsamplerate directly
  const double min_ratio      = 1.0 / 16.0;      // extreme downsampling stays legacy
  const int    max_phases     = 4096;
  const double max_bank_bytes = 64.0 * 1024 * 1024;

} // namespace


dsptools::poly_status dsptools::resample_poly( const std::vector<float> & in , long n_in ,
					       double ratio , long n2 , int converter ,
					       std::vector<float> & out )
{

  table_t table;
  if ( ! sinc_table( converter , table ) ) return poly_status::declined;
  // 256 = libsamplerate SRC_MAX_RATIO (common.h)
  if ( ! ( ratio >= min_ratio && ratio <= 256.0 ) ) return poly_status::declined;
  if ( n2 <= 0 || n_in < (long)in.size() ) return poly_status::declined;
  if ( n_in > 2000000000L || n2 > 2000000000L ) return poly_status::declined;  // int32 positions below

  // the zero-padded tap bank multiplies a few samples just outside each
  // kernel by 0: with NaN/Inf input that would differ from libsamplerate
  for ( size_t i = 0; i < in.size(); ++i )
    if ( ! std::isfinite( in[i] ) ) return poly_status::declined;

  //
  // Filter geometry (sinc_mono_vari_process): constant ratio
  //

  const double float_increment = table.index_inc * ( ratio < 1.0 ? ratio : 1.0 );
  const increment_t increment = double_to_fp( float_increment );
  const double gain = float_increment / table.index_inc;
  const increment_t max_filter_index = int_to_fp( table.coeff_half_len );
  const double terminate = 1.0 / ratio + 1e-20;

  if ( increment <= 0 ) return poly_status::declined;

  // padded tap counts (each phase has at most this many taps per side)
  const int K = max_filter_index / increment + 2;


  //
  // Pass 1: the phase (filter start index) of every output sample, exactly
  // as libsamplerate's accumulator produces it; also apply its termination
  // rule (b_current + input_index + terminate > b_real_end)
  //

  phase_map_t phases( max_phases );
  std::vector<int> phase_of( n2 );
  std::vector<int32_t> base_of( n2 );   // input sample at/before each output point

  {
    position_t pos( ratio );
    for ( long o = 0; o < n2; ++o )
      {
	if ( pos.base + pos.input_index + terminate > n_in )
	  return poly_status::short_output;
	const increment_t start = double_to_fp( pos.input_index * float_increment );
	const int id = phases.find_or_add( start );
	if ( phases.size > max_phases ) return poly_status::declined;
	phase_of[o] = id;
	base_of[o] = (int32_t)pos.base;
	pos.next();
      }
  }

  const int np = phases.size;
  if ( (double)np * 2 * K * sizeof(double) > max_bank_bytes ) return poly_status::declined;


  //
  // Tap bank: for each phase, the left- and right-half coefficients in
  // calc_output_single() order, each padded with leading zeros to K taps
  // (0 * x added to the zero-initialized sum leaves it unchanged)
  //

  std::vector<double> ltaps( (size_t)np * K , 0.0 ) , rtaps( (size_t)np * K , 0.0 );
  std::vector<int> lfirst( np ) , rfirst( np );   // data offset (from base) of padded tap 0

  const coeff_t * coeffs = table.coeffs;

  for ( int s = 0; s < (int)phases.keys.size(); ++s )
    {
      if ( phases.keys[s] == -1 ) continue;
      const increment_t start = phases.keys[s];
      const int id = phases.ids[s];

      // left half: data offsets -coeff_count, ... ascending
      std::vector<double> t;
      increment_t filter_index = start;
      int coeff_count = ( max_filter_index - filter_index ) / increment;
      filter_index = filter_index + coeff_count * increment;
      const int left_first = - coeff_count;
      do
	{
	  const double fraction = fp_to_double( filter_index );
	  const int indx = fp_to_int( filter_index );
	  const double icoeff = LUNA_MADD( fraction , (double)( coeffs [indx + 1] - coeffs [indx] ) , (double)coeffs [indx] );
	  t.push_back( icoeff );
	  filter_index -= increment;
	}
      while ( filter_index >= 0 );

      int pad = K - (int)t.size();
      for ( size_t j = 0; j < t.size(); ++j ) ltaps[ (size_t)id * K + pad + j ] = t[j];
      lfirst[id] = left_first - pad;

      // right half: data offsets 1 + coeff_count, ... descending
      t.clear();
      filter_index = increment - start;
      coeff_count = ( max_filter_index - filter_index ) / increment;
      filter_index = filter_index + coeff_count * increment;
      const int right_first = 1 + coeff_count;
      do
	{
	  const double fraction = fp_to_double( filter_index );
	  const int indx = fp_to_int( filter_index );
	  const double icoeff = LUNA_MADD( fraction , (double)( coeffs [indx + 1] - coeffs [indx] ) , (double)coeffs [indx] );
	  t.push_back( icoeff );
	  filter_index -= increment;
	}
      while ( filter_index > 0 );

      pad = K - (int)t.size();
      for ( size_t j = 0; j < t.size(); ++j ) rtaps[ (size_t)id * K + pad + j ] = t[j];
      rfirst[id] = right_first + pad;
    }


  //
  // Input with zeros before (no history) and after (end-of-input padding)
  //

  const long pad_left = K + 4 , pad_right = K + 4;
  std::vector<float> x( pad_left + n_in + pad_right , 0.0f );
  std::copy( in.begin() , in.end() , x.begin() + pad_left );
  const float * xp = x.data() + pad_left;


  //
  // Pass 2: outputs, four at a time (independent sums, each in libsamplerate's order)
  //

  out.resize( n2 );

  long o = 0;
  for ( ; o + 4 <= n2; o += 4 )
    {
      const long b0 = base_of[o] , b1 = base_of[o+1] , b2 = base_of[o+2] , b3 = base_of[o+3];
      const int p0 = phase_of[o] , p1 = phase_of[o+1] , p2 = phase_of[o+2] , p3 = phase_of[o+3];

      const double * l0 = &ltaps[ (size_t)p0 * K ] , * l1 = &ltaps[ (size_t)p1 * K ];
      const double * l2 = &ltaps[ (size_t)p2 * K ] , * l3 = &ltaps[ (size_t)p3 * K ];
      const float * x0 = xp + b0 + lfirst[p0] , * x1 = xp + b1 + lfirst[p1];
      const float * x2 = xp + b2 + lfirst[p2] , * x3 = xp + b3 + lfirst[p3];
      double a0 = 0.0 , a1 = 0.0 , a2 = 0.0 , a3 = 0.0;
      for ( int j = 0; j < K; ++j )
	{
	  a0 = LUNA_MADD( l0[j] , (double)x0[j] , a0 );
	  a1 = LUNA_MADD( l1[j] , (double)x1[j] , a1 );
	  a2 = LUNA_MADD( l2[j] , (double)x2[j] , a2 );
	  a3 = LUNA_MADD( l3[j] , (double)x3[j] , a3 );
	}

      const double * r0 = &rtaps[ (size_t)p0 * K ] , * r1 = &rtaps[ (size_t)p1 * K ];
      const double * r2 = &rtaps[ (size_t)p2 * K ] , * r3 = &rtaps[ (size_t)p3 * K ];
      const float * y0 = xp + b0 + rfirst[p0] , * y1 = xp + b1 + rfirst[p1];
      const float * y2 = xp + b2 + rfirst[p2] , * y3 = xp + b3 + rfirst[p3];
      double c0 = 0.0 , c1 = 0.0 , c2 = 0.0 , c3 = 0.0;
      for ( int j = 0; j < K; ++j )
	{
	  c0 = LUNA_MADD( r0[j] , (double)y0[-j] , c0 );
	  c1 = LUNA_MADD( r1[j] , (double)y1[-j] , c1 );
	  c2 = LUNA_MADD( r2[j] , (double)y2[-j] , c2 );
	  c3 = LUNA_MADD( r3[j] , (double)y3[-j] , c3 );
	}

      out[o]   = (float)( gain * ( a0 + c0 ) );
      out[o+1] = (float)( gain * ( a1 + c1 ) );
      out[o+2] = (float)( gain * ( a2 + c2 ) );
      out[o+3] = (float)( gain * ( a3 + c3 ) );
    }

  for ( ; o < n2; ++o )
    {
      const long b = base_of[o];
      const int p = phase_of[o];
      const double * l = &ltaps[ (size_t)p * K ];
      const double * r = &rtaps[ (size_t)p * K ];
      const float * xl = xp + b + lfirst[p];
      const float * xr = xp + b + rfirst[p];
      double left = 0.0 , right = 0.0;
      for ( int j = 0; j < K; ++j ) left = LUNA_MADD( l[j] , (double)xl[j] , left );
      for ( int j = 0; j < K; ++j ) right = LUNA_MADD( r[j] , (double)xr[-j] , right );
      out[o] = (float)( gain * ( left + right ) );
    }

  return poly_status::done;
}
