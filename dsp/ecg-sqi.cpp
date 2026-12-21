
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

#include "dsp/ecg-sqi.h"
#include "dsp/ecgsuppression.h"
#include "dsp/fir.h"
#include "defs/defs.h"

#include <algorithm>
#include <cmath>

namespace {

double quantile( std::vector<double> v , double q )
{
  if ( v.empty() ) return -1;
  std::sort( v.begin() , v.end() );
  const double p = q * ( v.size() - 1 );
  const int lo = (int)std::floor( p );
  const int hi = std::min( lo + 1 , (int)v.size() - 1 );
  return v[lo] + ( p - lo ) * ( v[hi] - v[lo] );
}

}

bool ecg_sqi_t::gap_between( int i , int j ) const
{
  // retained samples i < j are contiguous in time if their time difference
  // matches the sample count (allow 1% slack)
  const double expect = ( j - i ) / (double)sr;
  const double actual = ( tp[j] - tp[i] ) * globals::tp_duration;
  return actual > expect * 1.01 + 0.5 / sr;
}

ecg_sqi_t::ecg_sqi_t( const std::vector<double> & x ,
		      const std::vector<uint64_t> & tp_ ,
		      int sr_ ,
		      const rpeaks_t & pk ,
		      const rpeak_opt_t & ropt ,
		      double pmin , double pmax , double unit ,
		      const ecg_sqi_opt_t & o )
  : has_snr( false ) , opt( o ) , sr( sr_ ) , tp( tp_ )
{
  n = x.size();
  const int nb = pk.R_t.size();
  rt = pk.R_t;
  ri.resize( nb );
  for ( int k = 0 ; k < nb ; k++ ) ri[k] = (int)pk.R_i[k];

  //
  // clipping: runs at a rail (header range, or observed extremes)
  //

  clipped.assign( n , 0 );
  if ( n > 0 )
    {
      const double tol = 0.5 * std::fabs( unit ) + 1e-12;
      const double omin = *std::min_element( x.begin() , x.end() );
      const double omax = *std::max_element( x.begin() , x.end() );
      auto at_rail = [&]( double v ) {
	return v >= pmax - tol || v <= pmin + tol || v >= omax - tol || v <= omin + tol ; };
      const int min_run = std::max( 3 , (int)std::lround( 0.02 * sr ) );
      int i = 0;
      while ( i < n )
	{
	  if ( ! at_rail( x[i] ) ) { ++i; continue; }
	  // a run at the same rail
	  const bool hi = x[i] >= std::min( pmax , omax ) - tol;
	  int j = i;
	  while ( j < n && at_rail( x[j] ) && ( ( x[j] >= std::min( pmax , omax ) - tol ) == hi ) ) ++j;
	  if ( j - i >= min_run )
	    for ( int k = i ; k < j ; k++ ) clipped[k] = 1;
	  i = j;
	}
    }

  snr.assign( nb , -1 );
  wander.assign( nb , -1 );
  noisy.assign( nb , false );
  clean.assign( nb > 0 ? nb - 1 : 0 , false );
  rr.assign( nb > 0 ? nb - 1 : 0 , 0 );
  for ( int k = 0 ; k + 1 < nb ; k++ )
    rr[k] = ( rt[k+1] - rt[k] ) * globals::tp_duration;

  if ( nb < 3 ) return;

  //
  // QRS size: |detector band-pass| at each R, median over +/- ref_win s
  //

  std::vector<double> rip( 1 , ropt.ripple ) , tw( 1 , ropt.tw );
  const std::vector<double> bpf = dsptools::apply_fir( x , sr , fir_t::BAND_PASS , 1 , rip , tw , ropt.flwr , ropt.fupr );
  std::vector<double> ramp( nb );
  for ( int k = 0 ; k < nb ; k++ ) ramp[k] = std::fabs( bpf[ ri[k] ] );

  const uint64_t refw = (uint64_t)( opt.ref_win * globals::tp_1sec );
  std::vector<double> qsize( nb );
  {
    int lo = 0 , hi = 0;
    for ( int k = 0 ; k < nb ; k++ )
      {
	while ( rt[lo] + refw < rt[k] ) ++lo;
	while ( hi + 1 < nb && rt[hi+1] <= rt[k] + refw ) ++hi;
	qsize[k] = quantile( std::vector<double>( ramp.begin() + lo , ramp.begin() + hi + 1 ) , 0.5 );
      }
  }

  //
  // wander: SD of the 1-s moving average over +/- ref_win s, relative to QRS size
  //

  std::vector<double> cs( n + 1 , 0 );
  for ( int i = 0 ; i < n ; i++ ) cs[i+1] = cs[i] + x[i];
  const int hb = std::max( 1 , (int)( 0.5 * opt.base_win * sr ) );
  std::vector<double> base( n );
  for ( int i = 0 ; i < n ; i++ )
    {
      const int a = std::max( 0 , i - hb ) , b = std::min( n , i + hb + 1 );
      base[i] = ( cs[b] - cs[a] ) / ( b - a );
    }
  std::vector<double> cb( n + 1 , 0 ) , cb2( n + 1 , 0 );
  for ( int i = 0 ; i < n ; i++ ) { cb[i+1] = cb[i] + base[i]; cb2[i+1] = cb2[i] + base[i] * base[i]; }
  const int rw = (int)( opt.ref_win * sr );
  for ( int k = 0 ; k < nb ; k++ )
    {
      const int a = std::max( 0 , ri[k] - rw ) , b = std::min( n , ri[k] + rw + 1 );
      const double m = ( cb[b] - cb[a] ) / ( b - a );
      const double v = std::max( 0.0 , ( cb2[b] - cb2[a] ) / ( b - a ) - m * m );
      wander[k] = qsize[k] > 0 ? std::sqrt( v ) / qsize[k] : -1;
    }

  //
  // noise: RMS of the noise band outside QRS, +/- noise_win s of each beat
  //

  has_snr = opt.noise_upr + 2.5 < 0.5 * sr;   // band edge + half transition width below Nyquist
  if ( has_snr )
    {
      std::vector<double> rip2( 1 , 0.01 ) , tw2( 1 , 5 );
      const std::vector<double> nz = dsptools::apply_fir( x , sr , fir_t::BAND_PASS , 1 , rip2 , tw2 , opt.noise_lwr , opt.noise_upr );
      std::vector<char> qrs( n , 0 );
      const int qh = (int)std::lround( opt.qrs_half * sr );
      for ( int k = 0 ; k < nb ; k++ )
	for ( int i = std::max( 0 , ri[k] - qh ) ; i <= std::min( n - 1 , ri[k] + qh ) ; i++ ) qrs[i] = 1;
      std::vector<double> c2( n + 1 , 0 ); std::vector<int> cn( n + 1 , 0 );
      for ( int i = 0 ; i < n ; i++ )
	{
	  c2[i+1] = c2[i] + ( qrs[i] ? 0 : nz[i] * nz[i] );
	  cn[i+1] = cn[i] + ( qrs[i] ? 0 : 1 );
	}
      const int nw = (int)( opt.noise_win * sr );
      for ( int k = 0 ; k < nb ; k++ )
	{
	  const int a = std::max( 0 , ri[k] - nw ) , b = std::min( n , ri[k] + nw + 1 );
	  const int cnt = cn[b] - cn[a];
	  if ( cnt < 0.1 * sr ) continue;   // too little signal between beats
	  const double rms = std::sqrt( ( c2[b] - c2[a] ) / cnt );
	  snr[k] = rms > 0 ? qsize[k] / rms : 1e6;
	  noisy[k] = snr[k] < opt.snr_min;
	}
    }

  //
  // clean RR intervals
  //

  std::vector<int> cc( n + 1 , 0 );
  for ( int i = 0 ; i < n ; i++ ) cc[i+1] = cc[i] + clipped[i];
  const int nrr = nb - 1;
  for ( int k = 0 ; k < nrr ; k++ )
    {
      if ( noisy[k] || noisy[k+1] ) continue;
      if ( rr[k] < opt.rr_lwr || rr[k] > opt.rr_upr ) continue;
      if ( cc[ ri[k+1] + 1 ] - cc[ ri[k] ] > 0 ) continue;
      if ( gap_between( ri[k] , ri[k+1] ) ) continue;
      std::vector<double> nbr;
      for ( int j = std::max( 0 , k - opt.rel_n ) ; j <= std::min( nrr - 1 , k + opt.rel_n ) ; j++ )
	if ( j != k && rr[j] >= opt.rr_lwr && rr[j] <= opt.rr_upr ) nbr.push_back( rr[j] );
      if ( nbr.size() < 3 ) continue;
      const double m = quantile( nbr , 0.5 );
      const double r = rr[k] / m;
      clean[k] = r >= opt.rel_lwr && r <= opt.rel_upr;
    }
}


ecg_sqi_sum_t ecg_sqi_t::summarize( uint64_t a , uint64_t b ) const
{
  ecg_sqi_sum_t s;
  const int i0 = std::lower_bound( tp.begin() , tp.end() , a ) - tp.begin();
  const int i1 = std::lower_bound( tp.begin() , tp.end() , b ) - tp.begin();
  if ( i1 <= i0 ) return s;
  s.dur = ( i1 - i0 ) / (double)sr;
  int nc = 0;
  for ( int i = i0 ; i < i1 ; i++ ) nc += clipped[i];
  s.clip = nc / (double)( i1 - i0 );

  const int k0 = std::lower_bound( rt.begin() , rt.end() , a ) - rt.begin();
  const int k1 = std::lower_bound( rt.begin() , rt.end() , b ) - rt.begin();
  s.nbeats = k1 - k0;
  if ( s.nbeats == 0 ) return s;

  std::vector<double> sv , wv;
  int nn = 0 , ns = 0;
  double tclean = 0;
  for ( int k = k0 ; k < k1 ; k++ )
    {
      if ( snr[k] >= 0 ) { sv.push_back( snr[k] ); ++ns; if ( noisy[k] ) ++nn; }
      if ( wander[k] >= 0 ) wv.push_back( wander[k] );
      if ( k < (int)clean.size() && clean[k] ) tclean += rr[k];
    }
  if ( has_snr && ns > 0 )
    {
      s.snr = quantile( sv , 0.5 );
      s.snr10 = quantile( sv , 0.1 );
      s.noisy = nn / (double)ns;
    }
  if ( ! wv.empty() ) s.wander = quantile( wv , 0.5 );
  s.clean = std::min( 1.0 , tclean / s.dur );
  return s;
}


std::vector<interval_t> ecg_sqi_t::bad() const
{
  // mark bad samples, then convert runs to time intervals (split at gaps)
  std::vector<char> b( clipped );
  const int pad = (int)( opt.clip_pad * sr );
  for ( int i = 0 ; i < n ; i++ )
    if ( clipped[i] && ( i == 0 || ! clipped[i-1] ) )
      for ( int j = std::max( 0 , i - pad ) ; j < i ; j++ ) b[j] = 1;
  for ( int i = n - 1 ; i >= 0 ; i-- )
    if ( clipped[i] && ( i == n - 1 || ! clipped[i+1] ) )
      for ( int j = i + 1 ; j <= std::min( n - 1 , i + pad ) ; j++ ) b[j] = 1;

  const int nb = ri.size();
  const int nw = (int)( opt.noise_win * sr );
  for ( int k = 0 ; k < nb ; k++ )
    {
      if ( ! noisy[k] ) continue;
      const int a = k > 0 ? std::max( ri[k] - nw , ( ri[k-1] + ri[k] ) / 2 ) : std::max( 0 , ri[k] - nw );
      const int e = k + 1 < nb ? std::min( ri[k] + nw , ( ri[k] + ri[k+1] ) / 2 ) : std::min( n - 1 , ri[k] + nw );
      for ( int j = a ; j <= e ; j++ ) b[j] = 1;
    }

  std::vector<interval_t> out;
  const uint64_t one = globals::tp_1sec / sr;
  int i = 0;
  while ( i < n )
    {
      if ( ! b[i] ) { ++i; continue; }
      int j = i;
      while ( j + 1 < n && b[j+1] && ! gap_between( j , j + 1 ) ) ++j;
      out.push_back( interval_t( tp[i] , tp[j] + one ) );
      i = j + 1;
    }
  return out;
}
