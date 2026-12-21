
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

#include "dsp/rpeak-refine.h"
#include "dsp/ecgsuppression.h"
#include "defs/defs.h"

#include <algorithm>
#include <cmath>

namespace {

const int NBR = 5;            // neighbours each side for local references

double median_of( std::vector<double> v )
{
  if ( v.empty() ) return -1;
  const size_t h = v.size() / 2;
  std::nth_element( v.begin() , v.begin() + h , v.end() );
  if ( v.size() % 2 ) return v[h];
  return 0.5 * ( v[h] + *std::max_element( v.begin() , v.begin() + h ) );
}

// median of x over [i-NBR, i+NBR] excluding i (and values < 0); -1 if < 3
double nbr_median( const std::vector<double> & x , int i )
{
  std::vector<double> v;
  for ( int k = std::max( 0 , i - NBR ) ; k <= std::min( (int)x.size() - 1 , i + NBR ) ; k++ )
    if ( k != i && x[k] >= 0 ) v.push_back( x[k] );
  return v.size() < 3 ? -1 : median_of( v );
}

// half-amplitude width (s) of the raw deflection at a peak, sign from the band-passed value
double half_width( const std::vector<double> & x , const std::vector<double> & bpf , int r , int sr )
{
  const int n = x.size();
  const double sg = bpf[r] >= 0 ? 1 : -1;
  const int sw = std::max( 1 , (int)std::lround( 0.03 * sr ) );
  int p = r;
  for ( int j = std::max( 0 , r - sw ) ; j <= std::min( n - 1 , r + sw ) ; j++ )
    if ( sg * x[j] > sg * x[p] ) p = j;
  const int bw = std::max( 3 , (int)std::lround( 0.15 * sr ) );
  std::vector<double> win( x.begin() + std::max( 0 , p - bw ) , x.begin() + std::min( n , p + bw + 1 ) );
  const double base = median_of( win );
  const double amp = sg * ( x[p] - base );
  if ( amp <= 0 ) return -1;
  const double half = 0.5 * amp;
  const int lim = std::max( 2 , (int)std::lround( 0.1 * sr ) );
  auto above = [&]( int j ) { return sg * ( x[j] - base ) >= half; };
  int l = p; while ( l > 0 && p - l < lim && above( l - 1 ) ) --l;
  int u = p; while ( u < n - 1 && u - p < lim && above( u + 1 ) ) ++u;
  // linear interpolation of the crossings
  double fl = l , fu = u;
  if ( l > 0 ) { const double a = sg * ( x[l] - base ) , b = sg * ( x[l-1] - base ); if ( a != b ) fl = l - ( a - half ) / ( a - b ); }
  if ( u < n - 1 ) { const double a = sg * ( x[u] - base ) , b = sg * ( x[u+1] - base ); if ( a != b ) fu = u + ( a - half ) / ( a - b ); }
  return ( fu - fl ) / sr;
}

double max_slope( const std::vector<double> & y , int r , int sr )
{
  const int sw = std::max( 1 , (int)( 0.05 * sr ) );
  const int a = std::max( 1 , r - sw ) , b = std::min( (int)y.size() - 1 , r + sw );
  double mx = 0;
  for ( int j = a ; j <= b ; j++ ) mx = std::max( mx , std::fabs( y[j] - y[j-1] ) );
  return mx * sr;
}

// does peak k, following kept peak prev, split one local RR? (intervals before
// and after sum to 0.7-1.3 x the local median RR, which excludes the two
// intervals around k); sets *m to that median (-1 if too few intervals)
bool splits_rr( const std::vector<double> & t , int prev , int k , double * m )
{
  const int nb = t.size();
  *m = -1;
  if ( k < 1 || k + 1 >= nb ) return false;
  std::vector<double> v;
  for ( int j = std::max( 0 , k - 1 - NBR ) ; j <= std::min( nb - 2 , k + NBR ) ; j++ )
    if ( j != k - 1 && j != k ) v.push_back( t[j+1] - t[j] );
  if ( v.size() < 3 ) return false;
  *m = median_of( v );
  const double s = t[k+1] - t[prev];
  return s >= 0.7 * *m && s <= 1.3 * *m;
}

void keep_only( rpeaks_t & pk , const std::vector<bool> & keep )
{
  std::vector<uint64_t> t , i;
  for ( size_t k = 0 ; k < keep.size() ; k++ )
    if ( keep[k] ) { t.push_back( pk.R_t[k] ); i.push_back( pk.R_i[k] ); }
  pk.R_t = t; pk.R_i = i;
}

}


rpeak_refine_stats_t rpeak_refine( rpeaks_t & pk ,
				   const std::vector<double> & x ,
				   const std::vector<double> & bpf ,
				   int sr ,
				   const rpeak_opt_t & opt )
{
  rpeak_refine_stats_t st;
  if ( pk.R_i.size() != pk.R_t.size() ) return st;

  //
  // narrow spikes
  //

  if ( opt.narrow_max > 0 && pk.R_t.size() >= 10 )
    {
      const int nb = pk.R_t.size();
      std::vector<double> w( nb ) , t( nb );
      for ( int k = 0 ; k < nb ; k++ )
	{
	  w[k] = half_width( x , bpf , pk.R_i[k] , sr );
	  t[k] = pk.R_t[k] * globals::tp_duration;
	}
      std::vector<bool> keep( nb , true );
      int prev = 0;
      for ( int k = 1 ; k + 1 < nb ; k++ )
	{
	  const double ref = nbr_median( w , k );
	  double m;
	  // narrow in absolute terms (spikes are a sample or two wide) and relative to
	  // neighbours, and splitting one local RR (so a premature beat with its
	  // compensatory pause, e.g. in bigeminy, is never dropped)
	  const bool spike = w[k] >= 0 && ref > 0 && w[k] < opt.narrow_max && w[k] < 0.5 * ref
	    && splits_rr( t , prev , k , &m );
	  if ( spike ) { keep[k] = false; ++st.n_narrow; }
	  else prev = k;
	}
      keep_only( pk , keep );
    }

  //
  // T-waves
  //

  if ( opt.twave_slope > 0 && pk.R_t.size() >= 10 )
    {
      const int nb = pk.R_t.size();
      std::vector<double> t( nb ) , sl( nb );
      for ( int k = 0 ; k < nb ; k++ )
	{
	  t[k] = pk.R_t[k] * globals::tp_duration;
	  sl[k] = max_slope( bpf , pk.R_i[k] , sr );
	}

      std::vector<bool> keep( nb , true );
      int prev = 0;
      for ( int k = 1 ; k + 1 < nb ; k++ )
	{
	  double m;
	  const bool split = splits_rr( t , prev , k , &m );
	  const double ref = nbr_median( sl , k );
	  const bool is_t = split && ref > 0
	    && t[k] - t[prev] <= opt.twave_rr * m
	    && sl[k] < opt.twave_slope * ref;
	  if ( is_t ) { keep[k] = false; ++st.n_twave; }
	  else prev = k;
	}
      keep_only( pk , keep );
    }

  pk.npks = pk.R_t.size();
  return st;
}
