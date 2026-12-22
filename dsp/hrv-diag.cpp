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

#include "dsp/hrv-diag.h"
#include "dsp/ecgsuppression.h"
#include "edf/edf.h"
#include "annot/annot.h"
#include "helper/logger.h"
#include "defs/defs.h"

#include <algorithm>
#include <cmath>

extern logger_t logger;

hrv_diag_opt_t::hrv_diag_opt_t()
{
  prefix = "DX_";
  rr_lwr = 0.3; rr_upr = 2.0;
  nbr = 5;
  long_r = 1.75;
  short_r = 0.55;
  split_s_lwr = 0.7; split_s_upr = 1.3;
  ect_short = 0.85; ect_pre = 0.70; ect_comp = 1.10; ect_back = 0.15;
  ect_s_lwr = 1.8;  ect_s_upr = 2.25;
  early_max_dt = 0.45;
  low_slope = 0.5;
  slope_win = 0.05;
  sb_slope = 0.4;
  sb_edge = 0.25;
}

namespace {

double median_of( std::vector<double> v )
{
  if ( v.empty() ) return -1;
  const size_t h = v.size() / 2;
  std::nth_element( v.begin() , v.begin() + h , v.end() );
  if ( v.size() % 2 ) return v[h];
  const double hi = v[h];
  return 0.5 * ( hi + *std::max_element( v.begin() , v.begin() + h ) );
}

// Median of usable neighbours outside the beat, interval or pair being tested.
double local_median( const std::vector<double> & x , const std::vector<bool> & use , int i , int n , int count = 1 )
{
  std::vector<double> nb;
  const int lo = std::max( 0 , i - n ) , hi = std::min( (int)x.size() - 1 , i + count - 1 + n );
  for ( int k = lo ; k <= hi ; k++ )
    if ( ( k < i || k >= i + count ) && use[k] ) nb.push_back( x[k] );
  return nb.size() < 3 ? -1 : median_of( nb );
}

// max |first difference| (per second) of y over [a, b], clipped
double max_slope( const std::vector<double> & y , int a , int b , int sr , int * at = NULL )
{
  a = std::max( 1 , a );
  b = std::min( (int)y.size() - 1 , b );
  double mx = 0; int w = a;
  for ( int j = a ; j <= b ; j++ )
    {
      const double d = std::fabs( y[j] - y[j-1] );
      if ( d > mx ) { mx = d; w = j; }
    }
  if ( at ) *at = w;
  return mx * sr;
}

}


hrv_diag_t::hrv_diag_t( edf_t & edf ,
			const std::string & ch ,
			const std::vector<double> & bpf ,
			const std::vector<uint64_t> & tp ,
			int sr ,
			const rpeaks_t & pk ,
			const hrv_diag_opt_t & o )
  : opt( o )
{

  const char * classes[] = { "RANGE" , "SPLIT_RR" , "EARLY_LOW_SLOPE" , "ECTOPIC" , "MISSED" , "LONG" , "SHORT" };
  for ( const char * c : classes ) counts[ c ] = 0;

  const int nb = pk.R_t.size();
  if ( nb < 10 ) return;
  const int nrr = nb - 1;

  //
  // per-beat QRS slope, and per-beat reference (neighbours' median)
  //

  const int sw = std::max( 1 , (int)( opt.slope_win * sr ) );
  std::vector<double> slope( nb );
  for ( int k = 0 ; k < nb ; k++ )
    slope[k] = max_slope( bpf , (int)pk.R_i[k] - sw , (int)pk.R_i[k] + sw , sr );
  const std::vector<bool> all_beats( nb , true );
  std::vector<double> slope_ref( nb );
  for ( int k = 0 ; k < nb ; k++ )
    slope_ref[k] = local_median( slope , all_beats , k , opt.nbr );

  //
  // intervals, HRV validity, and local median of valid neighbours
  //

  std::vector<double> rr( nrr ) , m( nrr );
  std::vector<bool> gap( nrr ) , in_range( nrr );
  for ( int i = 0 ; i < nrr ; i++ )
    {
      rr[i] = ( pk.R_t[i+1] - pk.R_t[i] ) * globals::tp_duration;
      const double sampled = ( pk.R_i[i+1] - pk.R_i[i] ) / (double)sr;
      gap[i] = rr[i] > sampled + 0.5 / sr;
      in_range[i] = ! gap[i] && rr[i] >= opt.rr_lwr && rr[i] <= opt.rr_upr;
    }
  for ( int i = 0 ; i < nrr ; i++ )
    m[i] = local_median( rr , in_range , i , opt.nbr );

  auto slope_ratio = [&]( int k ) -> double {
    return slope_ref[k] > 0 ? slope[k] / slope_ref[k] : -1;
  };

  // An early, shallow deflection can be a T wave, artifact or a real beat.
  auto early_low_slope = [&]( int k ) -> bool {
    const double sl = slope_ratio( k );
    return rr[k-1] <= opt.early_max_dt && sl >= 0 && sl < opt.low_slope;
  };

  //
  // classify, left to right; each interval is used by at most one event
  //

  std::vector<bool> used( nrr , false );

  for ( int i = 0 ; i < nrr ; i++ )
    {
      if ( used[i] || gap[i] ) continue;

      const uint64_t t0 = pk.R_t[i] , t1 = pk.R_t[i+1];

      if ( ! in_range[i] )
	{
	  used[i] = true;
	  annotate( edf , ch , "RANGE" , t0 , t1 , { { "rr" , rr[i] } } );
	  continue;
	}

      if ( m[i] <= 0 ) continue;   // too few valid neighbours to judge
      const double r = rr[i] / m[i];

      // pair tests on intervals i, i+1 (middle beat i+1)
      if ( i + 1 < nrr && ! used[i+1] && in_range[i+1] )
	{
	  const double r2 = rr[i+1] / m[i];
	  const double s = r + r2;
	  const uint64_t t2 = pk.R_t[i+2];

	  const double pair_ref = local_median( rr , in_range , i , opt.nbr , 2 );
	  if ( pair_ref > 0 && std::min( rr[i] , rr[i+1] ) < opt.short_r * pair_ref
	       && std::max( rr[i] , rr[i+1] ) < 0.9 * pair_ref )
	    {
	      const double split_ratio = ( rr[i] + rr[i+1] ) / pair_ref;
	      if ( split_ratio >= opt.split_s_lwr && split_ratio <= opt.split_s_upr )
		{
		  used[i] = used[i+1] = true;
		  const std::string cls = early_low_slope( i + 1 ) ? "EARLY_LOW_SLOPE" : "SPLIT_RR";
		  annotate( edf , ch , cls , t0 , t2 ,
			    { { "r" , rr[i] / pair_ref } , { "s" , split_ratio } , { "sl" , slope_ratio( i + 1 ) } , { "dt" , rr[i] } } );
		  continue;
		}
	    }

	  if ( i >= 1 && in_range[i-1] && r < opt.ect_short && s >= opt.ect_s_lwr && s <= opt.ect_s_upr )
	    {
	      const double pre = rr[i] / rr[i-1] , comp = rr[i+1] / rr[i-1];
	      const bool back = i + 2 >= nrr || ( ! gap[i+2] && std::fabs( rr[i+2] / rr[i-1] - 1 ) < opt.ect_back );
	      if ( pre < opt.ect_pre && comp > opt.ect_comp && back )
		{
		  used[i] = used[i+1] = true;
		  annotate( edf , ch , "ECTOPIC" , t0 , t2 ,
			    { { "r" , r } , { "r2" , r2 } , { "s" , s } , { "pre" , pre } ,
			      { "comp" , comp } , { "sl" , slope_ratio( i + 1 ) } } );
		  continue;
		}
	    }
	}

      // long interval: search inside it for a QRS-like deflection
      if ( r > opt.long_r )
	{
	  used[i] = true;
	  const int edge = std::max( (int)( opt.sb_edge * sr ) , (int)( 0.3 * m[i] * sr ) );
	  const int a = (int)pk.R_i[i] + edge , b = (int)pk.R_i[i+1] - edge;
	  double sl = 0; int at = -1;
	  if ( b > a )
	    {
	      const double ref = 0.5 * ( std::max( 0.0 , slope_ref[i] ) + std::max( 0.0 , slope_ref[i+1] ) );
	      const double mx = max_slope( bpf , a , b , sr , &at );
	      sl = ref > 0 ? mx / ref : 0;
	    }
	  if ( sl >= opt.sb_slope )
	    annotate( edf , ch , "MISSED" , t0 , t1 ,
		      { { "r" , r } , { "sl" , sl } , { "at" , ( tp[at] - t0 ) * globals::tp_duration } } );
	  else
	    annotate( edf , ch , "LONG" , t0 , t1 , { { "r" , r } , { "sl" , sl } } );
	  continue;
	}

      // Short interval or early, shallow deflection without a matching pair.
      const bool shallow = early_low_slope( i + 1 );
      if ( r < opt.short_r || shallow )
	{
	  used[i] = true;
	  annotate( edf , ch , shallow ? "EARLY_LOW_SLOPE" : "SHORT" , t0 , t1 ,
		    { { "r" , r } , { "sl" , slope_ratio( i + 1 ) } , { "dt" , rr[i] } } );
	  continue;
	}
    }

}


void hrv_diag_t::annotate( edf_t & edf , const std::string & ch , const std::string & cls ,
			   uint64_t start , uint64_t stop ,
			   const std::map<std::string,double> & meta )
{
  ++counts[ cls ];
  annot_t * a = edf.annotations->add( opt.prefix + cls );
  instance_t * inst = a->add( "." , interval_t( start , stop ) , ch );
  for ( const auto & kv : meta )
    inst->set( kv.first , kv.second );
}


void hrv_diag_t::report() const
{
  logger << "   emit-diag:";
  for ( const auto & kv : counts )
    logger << " " << opt.prefix << kv.first << "=" << kv.second;
  logger << "\n";
}
