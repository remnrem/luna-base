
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
#include "helper/helper.h"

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
		      const std::vector<double> & qrs_amplitudes ,
		      double pmin , double pmax , double unit ,
		      const ecg_sqi_opt_t & o ,
		      const std::vector<double> & beat_shape )
  : has_snr( false ) , shape( beat_shape ) , opt( o ) , sr( sr_ ) , tp( tp_ )
{
  n = x.size();
  const int nb = pk.R_t.size();
  if ( qrs_amplitudes.size() != pk.R_t.size() )
    Helper::halt( "ECG SQI requires one filtered amplitude per R-peak" );
  if ( ! shape.empty() && shape.size() != pk.R_t.size() )
    Helper::halt( "ECG SQI requires one shape value per R-peak" );
  rt = pk.R_t;
  ri.resize( nb );
  for ( int k = 0 ; k < nb ; k++ ) ri[k] = (int)pk.R_i[k];

  // EDF headers can have physical min > max (i.e. inverted polarity)
  if ( pmin > pmax ) std::swap( pmin , pmax );

  //
  // Flatlines can occur at any amplitude. Clipping requires a rail.
  //

  clipped.assign( n , 0 );
  flat.assign( n , 0 );
  if ( n > 0 )
    {
      const double tol = 0.5 * std::fabs( unit ) + 1e-12;
      const int flat_min_run = std::max( 2 , sr ); // one second of samples
      for ( int i = 0 ; i < n ; )
	{
	  double lo = x[i] , hi = x[i];
	  int j = i + 1;
	  for ( ; j < n ; ++j )
	    {
	      if ( ! ( x[j] >= hi - tol && x[j] <= lo + tol ) || gap_between( j - 1 , j ) ) break;
	      lo = std::min( lo , x[j] );
	      hi = std::max( hi , x[j] );
	    }
	  if ( j - i >= flat_min_run )
	    std::fill( flat.begin() + i , flat.begin() + j , 1 );
	  i = j;
	}

      const double omin = *std::min_element( x.begin() , x.end() );
      const double omax = *std::max_element( x.begin() , x.end() );
      const bool distinct_extremes = omax - omin > 2 * tol;
      auto at_rail = [&]( double v ) {
	return v >= pmax - tol || v <= pmin + tol
	  || ( distinct_extremes && ( v >= omax - tol || v <= omin + tol ) ); };
      const double hi_rail = distinct_extremes ? std::min( pmax , omax ) : pmax;
      const int min_run = std::max( 3 , (int)std::lround( 0.02 * sr ) );
      int i = 0;
      while ( i < n )
	{
	  if ( ! at_rail( x[i] ) ) { ++i; continue; }
	  // a run at the same rail
	  const bool hi = x[i] >= hi_rail - tol;
	  int j = i;
	  while ( j < n && at_rail( x[j] ) && ( ( x[j] >= hi_rail - tol ) == hi ) ) ++j;
	  if ( j - i >= min_run )
	    for ( int k = i ; k < j ; k++ ) clipped[k] = 1;
	  i = j;
	}
    }

  // status of samples outside any RR interval; see below for the others
  status.assign( n , SQI_IS_OTHER );
  for ( int i = 0 ; i < n ; i++ )
    if ( flat[i] ) status[i] = SQI_IS_FLAT;
    else if ( clipped[i] ) status[i] = SQI_IS_CLIP;

  snr.assign( nb , -1 );
  wander.assign( nb , -1 );
  noisy.assign( nb , false );
  clean.assign( nb > 0 ? nb - 1 : 0 , false );
  rr.assign( nb > 0 ? nb - 1 : 0 , 0 );
  for ( int k = 0 ; k + 1 < nb ; k++ )
    rr[k] = ( rt[k+1] - rt[k] ) * globals::tp_duration;

  if ( nb < 3 ) return;

  //
  // QRS size: median detector amplitude over +/- ref_win s
  //

  const uint64_t refw = (uint64_t)( opt.ref_win * globals::tp_1sec );
  std::vector<double> qsize( nb );
  {
    int lo = 0 , hi = 0;
    for ( int k = 0 ; k < nb ; k++ )
      {
	while ( rt[lo] + refw < rt[k] ) ++lo;
	while ( hi + 1 < nb && rt[hi+1] <= rt[k] + refw ) ++hi;
	qsize[k] = quantile( std::vector<double>( qrs_amplitudes.begin() + lo , qrs_amplitudes.begin() + hi + 1 ) , 0.5 );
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
      const std::vector<double> nz = dsptools::apply_fir( x , sr , fir_t::BAND_PASS , 1 , rip2 , tw2 , opt.noise_lwr , opt.noise_upr ,
							 0 , fir_t::HAMMING , true ); // use FFT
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

  std::vector<int> cflat( n + 1 , 0 ) , cclip( n + 1 , 0 );
  for ( int i = 0 ; i < n ; i++ )
    {
      cflat[i+1] = cflat[i] + ( flat[i] != 0 );
      cclip[i+1] = cclip[i] + ( clipped[i] != 0 );
    }

  // ratio of each RR to the local median; -1 if too few neighbours
  auto rel_rr = [&]( int k , int nrr ) {
    std::vector<double> nbr;
    for ( int j = std::max( 0 , k - opt.rel_n ) ; j <= std::min( nrr - 1 , k + opt.rel_n ) ; j++ )
      if ( j != k && rr[j] >= opt.rr_lwr && rr[j] <= opt.rr_upr ) nbr.push_back( rr[j] );
    return nbr.size() < 3 ? -1.0 : rr[k] / quantile( nbr , 0.5 );
  };

  const int nrr = nb - 1;
  std::vector<double> rel( nrr );
  for ( int k = 0 ; k < nrr ; k++ ) rel[k] = rel_rr( k , nrr );
  auto is_early = [&]( int k ) { return k >= 0 && k < nrr && rel[k] >= 0 && rel[k] < opt.rel_lwr; };
  auto rr_is_regular = [&]( int k ) {
    if ( rr[k] < opt.rr_lwr || rr[k] > opt.rr_upr ) return false;
    const double upr = is_early( k - 1 ) || is_early( k + 1 ) ? opt.rel_upr_early : opt.rel_upr;
    return rel[k] >= opt.rel_lwr && rel[k] <= upr;
  };
  for ( int k = 0 ; k < nrr ; k++ )
    {
      ecg_sqi_status_t st = SQI_IS_CLEAN;
      if ( cflat[ ri[k+1] + 1 ] > cflat[ ri[k] ] ) st = SQI_IS_FLAT;
      else if ( cclip[ ri[k+1] + 1 ] > cclip[ ri[k] ] ) st = SQI_IS_CLIP;
      else if ( noisy[k] || noisy[k+1] ) st = SQI_IS_NOISE;
      else if ( gap_between( ri[k] , ri[k+1] ) ) st = SQI_IS_OTHER;
      else if ( ! rr_is_regular( k ) ) st = SQI_IS_RR;
      clean[k] = st == SQI_IS_CLEAN;
      std::fill( status.begin() + ri[k] , status.begin() + ri[k+1] , st );
    }
}


ecg_sqi_sum_t ecg_sqi_t::summarize( uint64_t a , uint64_t b ) const
{
  ecg_sqi_sum_t s;
  const int i0 = std::lower_bound( tp.begin() , tp.end() , a ) - tp.begin();
  const int i1 = std::lower_bound( tp.begin() , tp.end() , b ) - tp.begin();
  if ( i1 <= i0 ) return s;
  s.dur = ( i1 - i0 ) / (double)sr;
  int nc = 0 , nf = 0;
  int ns_status[ SQI_N_STATUS ] = { 0 };
  for ( int i = i0 ; i < i1 ; i++ )
    {
      nc += clipped[i];
      nf += flat[i];
      ++ns_status[ (int)status[i] ];
    }
  for ( int j = 1 ; j < SQI_N_STATUS ; j++ ) s.lost[j] = ns_status[j] / (double)( i1 - i0 );
  s.clip = nc / (double)( i1 - i0 );
  s.flat = nf / (double)( i1 - i0 );

  const int k0 = std::lower_bound( rt.begin() , rt.end() , a ) - rt.begin();
  const int k1 = std::lower_bound( rt.begin() , rt.end() , b ) - rt.begin();
  s.nbeats = k1 - k0;
  if ( s.nbeats == 0 ) return s;

  std::vector<double> sv , wv , hv;
  int nn = 0 , ns = 0;
  double tclean = 0;
  for ( int k = k0 ; k < k1 ; k++ )
    {
      if ( snr[k] >= 0 ) { sv.push_back( snr[k] ); ++ns; if ( noisy[k] ) ++nn; }
      if ( wander[k] >= 0 ) wv.push_back( wander[k] );
      if ( ! shape.empty() && shape[k] != -1 ) hv.push_back( shape[k] );
      if ( k < (int)clean.size() && clean[k] ) tclean += rr[k];
    }
  if ( has_snr && ns > 0 )
    {
      s.snr = quantile( sv , 0.5 );
      s.snr10 = quantile( sv , 0.1 );
      s.noisy = nn / (double)ns;
    }
  if ( ! wv.empty() ) s.wander = quantile( wv , 0.5 );
  if ( ! hv.empty() ) s.shape = quantile( hv , 0.5 );
  s.clean = std::min( 1.0 , tclean / s.dur );
  return s;
}


std::vector<double> ecg_sqi_t::beat_shapes( const std::vector<double> & x , const rpeaks_t & pk ,
					    int sr , const ecg_sqi_opt_t & opt )
{
  const int nb = pk.R_i.size();
  const int hw = std::max( 1 , (int)( opt.shape_win * sr ) );
  const int nw = 2 * hw + 1;
  const int m = opt.shape_n;
  std::vector<double> shape( nb , -1 );

  // ring of the last m+1 beats, each centred and scaled to unit norm
  std::vector<std::vector<float> > z( m + 1 , std::vector<float>( nw ) );
  std::vector<char> valid( m + 1 , 0 );
  std::vector<std::vector<double> > r( nb );
  for ( int k = 0 ; k < nb ; k++ )
    {
      std::vector<float> & zk = z[ k % ( m + 1 ) ];
      const long p = (long)pk.R_i[k];
      bool ok = p - hw >= 0 && p + hw < (long)x.size();
      if ( ok )
	{
	  double mean = 0 , ss = 0;
	  for ( int i = 0 ; i < nw ; i++ ) mean += x[ p - hw + i ];
	  mean /= nw;
	  for ( int i = 0 ; i < nw ; i++ ) { const double d = x[ p - hw + i ] - mean; ss += d * d; }
	  ok = ss > 0;
	  if ( ok )
	    {
	      const double f = 1.0 / std::sqrt( ss );
	      for ( int i = 0 ; i < nw ; i++ ) zk[i] = ( x[ p - hw + i ] - mean ) * f;
	    }
	}
      valid[ k % ( m + 1 ) ] = ok;
      if ( ! ok ) continue;
      for ( int j = std::max( 0 , k - m ) ; j < k ; j++ )
	{
	  if ( ! valid[ j % ( m + 1 ) ] ) continue;
	  const std::vector<float> & zj = z[ j % ( m + 1 ) ];
	  float c = 0;
	  for ( int i = 0 ; i < nw ; i++ ) c += zk[i] * zj[i];
	  r[k].push_back( c );
	  r[j].push_back( c );
	}
      // beat k - m has now been compared with all its neighbours
      if ( k >= m && r[k-m].size() >= 4 )
	{
	  shape[k-m] = quantile( r[k-m] , 0.75 );
	  std::vector<double>().swap( r[k-m] );
	}
    }
  for ( int k = 0 ; k < nb ; k++ )
    if ( r[k].size() >= 4 ) shape[k] = quantile( r[k] , 0.75 );
  return shape;
}


std::string ecg_sqi_sum_t::dx( double th , bool not_ecg ) const
{
  static const char * labels[] = { "OK" , "FLAT" , "CLIP" , "NOISE" , "IRREG" , "OTHER" };
  double tot = 0;
  int mx = 1;
  for ( int j = 1 ; j < SQI_N_STATUS ; j++ )
    {
      tot += lost[j];
      if ( lost[j] > lost[mx] ) mx = j;
    }
  const bool ok = 1 - tot >= th;
  if ( not_ecg && ( ok || ( mx != SQI_IS_FLAT && mx != SQI_IS_CLIP ) ) ) return "NOT_ECG";
  return labels[ ok ? 0 : mx ];
}


std::vector<interval_t> ecg_sqi_t::intervals( ecg_sqi_status_t st ) const
{
  return runs( status , st );
}


std::vector<interval_t> ecg_sqi_t::bad() const
{
  std::vector<char> b( n );
  for ( int i = 0 ; i < n ; i++ )
    b[i] = status[i] == SQI_IS_FLAT || status[i] == SQI_IS_CLIP || status[i] == SQI_IS_NOISE;
  return runs( b , 1 );
}


std::vector<interval_t> ecg_sqi_t::runs( const std::vector<char> & b , char v ) const
{
  std::vector<interval_t> out;
  const uint64_t one = globals::tp_1sec / sr;
  int i = 0;
  while ( i < n )
    {
      if ( b[i] != v ) { ++i; continue; }
      int j = i;
      while ( j + 1 < n && b[j+1] == v && ! gap_between( j , j + 1 ) ) ++j;
      out.push_back( interval_t( tp[i] , tp[j] + one ) );
      i = j + 1;
    }
  return out;
}
