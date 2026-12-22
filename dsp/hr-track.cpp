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

#include "dsp/hr-track.h"

#include "defs/defs.h"
#include "dsp/fir.h"
#include "dsp/spline.h"
#include "helper/helper.h"

#include <algorithm>
#include <cmath>

namespace {

  // linear piece of the value function, times in seconds from grid.origin
  struct piece_t {
    double t0, t1, v0, v1;
  };

  // integral of a linear piece over [a,b] (clipped to the piece)
  double integrate( const piece_t & p , double a , double b )
  {
    const double lo = std::max( a , p.t0 ) , hi = std::min( b , p.t1 );
    if ( hi <= lo ) return 0;
    const double w = p.t1 - p.t0;
    auto at = [&]( double t ) { return w > 0 ? p.v0 + ( p.v1 - p.v0 ) * ( t - p.t0 ) / w : p.v0; };
    return 0.5 * ( at( lo ) + at( hi ) ) * ( hi - lo );
  }

  double median( std::vector<double> x )
  {
    const size_t n = x.size();
    std::nth_element( x.begin() , x.begin() + n / 2 , x.end() );
    double m = x[ n / 2 ];
    if ( n % 2 == 0 )
      m = 0.5 * ( m + *std::max_element( x.begin() , x.begin() + n / 2 ) );
    return m;
  }

  // merge sorted-or-not [a,b) intervals (seconds)
  std::vector<std::pair<double,double> > merge( std::vector<std::pair<double,double> > x )
  {
    std::sort( x.begin() , x.end() );
    std::vector<std::pair<double,double> > r;
    for ( const auto & i : x )
      {
	if ( i.second <= i.first ) continue;
	if ( r.empty() || i.first > r.back().second ) r.push_back( i );
	else r.back().second = std::max( r.back().second , i.second );
      }
    return r;
  }

}


hr_track_t::hr_track_t( const std::vector<uint64_t> & R_t ,
			const track_grid_t & grid ,
			const hr_track_opt_t & opt )
  : n_beats( R_t.size() ) , n_extra( 0 ) , n_rr( 0 ) , n_rr_range( 0 ) , n_rr_rel( 0 ) , n_rr_guard( 0 ) ,
    bad_sec( 0 ) , longest_gap_sec( 0 ) , n_bad_samples( 0 ) , n_taps( 0 ) ,
    median_hr( 0 ) , lp_used( 0 ) , tw_used( 0 ) , capped( false )
{

  const double tp2sec = 1.0 / (double)globals::tp_1sec;
  const double inc = grid.inc_tp * tp2sec;
  const double T = grid.n * inc;    // track span, seconds from origin

  hr.assign( grid.n , 0 );
  cov.assign( grid.n , 0 );

  //
  // RR intervals (seconds from origin) and validity
  //

  std::vector<double> rs;           // beat times
  for ( uint64_t t : R_t )
    if ( t >= grid.origin )
      rs.push_back( ( t - grid.origin ) * tp2sec );

  const bool use_rel = opt.rel_lwr > 0 || opt.rel_upr > 0;

  // Median of in-range neighbours outside the interval or pair being tested.
  auto local_median = [&]( const std::vector<double> & r , int i , int count ) -> double {
    std::vector<double> nb;
    for ( int k = std::max( 0 , i - opt.rel_n ) ; k < std::min( (int)r.size() , i + count + opt.rel_n ) ; k++ )
      if ( ( k < i || k >= i + count ) && r[k] >= opt.rr_lwr && r[k] <= opt.rr_upr ) nb.push_back( r[k] );
    return nb.size() < 3 ? -1 : median( nb );
  };

  //
  // Only merge a pair of short intervals that plausibly splits one local RR.
  // Require both intervals to be short so a premature beat next to a normal
  // interval or a compensatory pause is less likely to trigger a deletion.
  //

  if ( opt.rel_lwr > 0 && rs.size() > 2 )
    {
      const int n0 = rs.size() - 1;
      std::vector<double> r0( n0 );
      for ( int i = 0 ; i < n0 ; i++ ) r0[i] = rs[i+1] - rs[i];
      std::vector<std::pair<double,int> > candidates; // distance from one local RR, middle beat index
      for ( int i = 0 ; i + 1 < n0 ; i++ )
	{
	  const double merged = r0[i] + r0[i+1];
	  if ( merged < opt.rr_lwr || merged > opt.rr_upr ) continue;
	  const double m = local_median( r0 , i , 2 );
	  if ( m <= 0 || std::min( r0[i] , r0[i+1] ) >= opt.rel_lwr * m
	       || std::max( r0[i] , r0[i+1] ) >= 0.9 * m ) continue;
	  const double ratio = merged / m;
	  if ( ratio < std::max( 0.7 , opt.rel_lwr ) || ratio > 1.3
	       || ( opt.rel_upr > 0 && ratio > opt.rel_upr ) ) continue;
	  candidates.emplace_back( std::fabs( ratio - 1 ) , i + 1 );
	}

      // Prefer the closest fit and reserve both original intervals in each merge.
      std::sort( candidates.begin() , candidates.end() );
      std::vector<bool> drop( rs.size() , false );
      for ( const auto & candidate : candidates )
	{
	  const int k = candidate.second;
	  if ( drop[k-1] || drop[k+1] ) continue;
	  drop[k] = true;
	  ++n_extra;
	}
      if ( n_extra )
	{
	  std::vector<double> kept;
	  for ( size_t k = 0 ; k < rs.size() ; k++ ) if ( ! drop[k] ) kept.push_back( rs[k] );
	  rs.swap( kept );
	}
    }

  const int nrr = rs.size() > 1 ? rs.size() - 1 : 0;
  n_rr = nrr;

  std::vector<double> rr( nrr );
  std::vector<bool> in_range( nrr ) , valid( nrr );
  for ( int i = 0 ; i < nrr ; i++ )
    {
      rr[i] = rs[i+1] - rs[i];
      in_range[i] = rr[i] >= opt.rr_lwr && rr[i] <= opt.rr_upr;
      if ( ! in_range[i] ) ++n_rr_range;
    }

  // local-median check, aimed at detection errors rather than real variability:
  // compare with in-range neighbours (excluding self); a missed beat gives a
  // ratio ~2, an extra beat two ratios ~0.5. Large respiratory sinus arrhythmia
  // (e.g. children) routinely gives 0.7-1.5, which must be kept.
  for ( int i = 0 ; i < nrr ; i++ )
    {
      valid[i] = in_range[i];
      if ( ! valid[i] || ! use_rel ) continue;
      const double m = local_median( rr , i , 1 );
      if ( m <= 0 ) continue;
      const double ratio = rr[i] / m;
      if ( ( opt.rel_lwr > 0 && ratio < opt.rel_lwr ) || ( opt.rel_upr > 0 && ratio > opt.rel_upr ) )
	{
	  valid[i] = false;
	  ++n_rr_rel;
	}
    }

  //
  // Covered stretches (valid RR intervals, merged) and gaps
  //

  std::vector<std::pair<double,double> > covered , gaps;

  auto build_cover = [&]() {
    covered.clear(); gaps.clear();
    for ( int i = 0 ; i < nrr ; i++ )
      if ( valid[i] ) covered.push_back( std::make_pair( rs[i] , rs[i+1] ) );
    covered = merge( covered );
    double prev = 0;
    for ( const auto & c : covered )
      {
	if ( c.first > prev ) gaps.push_back( std::make_pair( prev , c.first ) );
	prev = std::max( prev , c.second );
      }
    if ( T > prev ) gaps.push_back( std::make_pair( prev , T ) );
  };

  build_cover();

  // guard: beats next to a long gap (artifact, signal loss) are often spurious yet
  // in range, e.g. a noise peak ending a flat stretch; treat intervals within
  // 'guard' seconds of a long gap as invalid too (bridged, uncovered)
  if ( opt.guard > 0 )
    {
      int n_guard = 0;
      for ( const auto & g : gaps )
	{
	  if ( g.second - g.first <= opt.max_gap ) continue;
	  const double a = g.first - opt.guard , b = g.second + opt.guard;
	  for ( int i = 0 ; i < nrr ; i++ )
	    if ( valid[i] && rs[i+1] > a && rs[i] < b ) { valid[i] = false; ++n_guard; }
	}
      if ( n_guard ) build_cover();
      n_rr_guard = n_guard;
    }

  for ( const auto & g : gaps )
    longest_gap_sec = std::max( longest_gap_sec , g.second - g.first );

  //
  // Value function: linear pieces spanning [0,T]
  //

  std::vector<piece_t> pieces;

  if ( covered.empty() )
    {
      // nothing usable: all bad, zeros (the mask is the authority)
      bad.push_back( interval_t( grid.origin , grid.origin + (uint64_t)grid.n * grid.inc_tp ) );
      bad_sec = T;
      n_bad_samples = grid.n;
      return;
    }

  // anchor points (time, value) and the pieces between them
  std::vector<std::pair<double,double> > anchors;

  if ( opt.interp == INTERP_SPLINE )
    {
      // 60/RR at each valid interval's midpoint; natural cubic spline through
      // each run of consecutive valid intervals (as fine linear pieces, so the
      // bin means below stay exact integrals); linear bridges between runs
      const int sub = 16;
      std::vector<double> x , y;
      auto flush = [&]() {
	if ( x.empty() ) return;
	if ( ! anchors.empty() )   // bridge from the previous run
	  pieces.push_back( { anchors.back().first , x.front() , anchors.back().second , y.front() } );
	if ( x.size() >= 3 )
	  {
	    tk::spline sp;
	    sp.set_points( x , y );
	    for ( size_t q = 0 ; q + 1 < x.size() ; q++ )
	      for ( int u = 0 ; u < sub ; u++ )
		{
		  const double ta = x[q] + ( x[q+1] - x[q] ) * u / sub;
		  const double tb = u + 1 == sub ? x[q+1] : x[q] + ( x[q+1] - x[q] ) * ( u + 1 ) / sub;
		  pieces.push_back( { ta , tb , u == 0 ? y[q] : sp( ta ) , u + 1 == sub ? y[q+1] : sp( tb ) } );
		}
	  }
	else if ( x.size() == 2 )
	  pieces.push_back( { x[0] , x[1] , y[0] , y[1] } );
	anchors.push_back( std::make_pair( x.back() , y.back() ) );   // end of run: next bridge starts here
	x.clear(); y.clear();
      };
      for ( int i = 0 ; i < nrr ; i++ )
	{
	  if ( ! valid[i] ) { flush(); continue; }
	  x.push_back( 0.5 * ( rs[i] + rs[i+1] ) );
	  y.push_back( 60.0 / rr[i] );
	}
      flush();
    }
  else
    {
      // flat within each valid interval; linear bridge across invalid stretches
      int last = -1;
      for ( int i = 0 ; i < nrr ; i++ )
	{
	  if ( ! valid[i] ) continue;
	  const double v = 60.0 / rr[i];
	  if ( last != -1 && rs[i] > rs[last+1] )
	    pieces.push_back( { rs[last+1] , rs[i] , 60.0 / rr[last] , v } );
	  pieces.push_back( { rs[i] , rs[i+1] , v , v } );
	  last = i;
	}
      anchors.push_back( std::make_pair( pieces.front().t0 , pieces.front().v0 ) );
      anchors.push_back( std::make_pair( pieces.back().t1 , pieces.back().v1 ) );
    }

  // hold the first/last value out to the ends of the track
  if ( pieces.empty() ) // spline mode, a single valid interval
    pieces.push_back( { anchors[0].first , anchors[0].first , anchors[0].second , anchors[0].second } );
  if ( pieces.front().t0 > 0 )
    pieces.insert( pieces.begin() , { 0 , pieces.front().t0 , pieces.front().v0 , pieces.front().v0 } );
  if ( pieces.back().t1 < T )
    pieces.push_back( { pieces.back().t1 , T , pieces.back().v1 , pieces.back().v1 } );

  //
  // Fine grid: exact mean of HR(t), and covered fraction, over bins of width h
  // centred on i*h (clipped to the recording; coverage over the nominal bin).
  // Every m-th fine sample is an output sample.
  //

  const int m = (int)std::llround( opt.fs_fine * inc );
  const double h = 1.0 / opt.fs_fine;
  const int nf = grid.n * m;
  std::vector<double> fh( nf ) , fc( nf );

  size_t p0 = 0 , c0 = 0;
  for ( int i = 0 ; i < nf ; i++ )
    {
      const double ctr = i * h;
      const double a = std::max( 0.0 , ctr - h / 2.0 ) , b = std::min( T , ctr + h / 2.0 );

      while ( p0 < pieces.size() && pieces[p0].t1 <= a ) ++p0;
      double s = 0;
      for ( size_t p = p0 ; p < pieces.size() && pieces[p].t0 < b ; p++ )
	s += integrate( pieces[p] , a , b );
      fh[i] = b > a ? s / ( b - a ) : pieces[ std::min( p0 , pieces.size() - 1 ) ].v0;

      while ( c0 < covered.size() && covered[c0].second <= a ) ++c0;
      double c = 0;
      for ( size_t k = c0 ; k < covered.size() && covered[k].first < b ; k++ )
	c += std::max( 0.0 , std::min( b , covered[k].second ) - std::max( a , covered[k].first ) );
      fc[i] = c / h;
    }

  //
  // Zero-phase low-pass, evaluated only at output samples (filter + decimate).
  // Beyond the recording, HR holds its end values and coverage is 0.
  //

  {
    std::vector<double> vr;
    for ( int i = 0 ; i < nrr ; i++ ) if ( valid[i] ) vr.push_back( rr[i] );
    median_hr = vr.empty() ? 60.0 : 60.0 / median( vr );
  }
  const double nyq = 0.5 / inc;
  if ( opt.lp > 0 )
    {
      lp_used = opt.lp;
      tw_used = opt.tw > 0 ? opt.tw : 0.5 * opt.lp;
    }
  else
    {
      lp_used = 0.5 * median_hr / 60.0;
      tw_used = 0.5 * lp_used;
      if ( lp_used + tw_used / 2.0 > nyq )
	{
	  capped = true;
	  lp_used = 0.8 * nyq;
	  tw_used = 0.4 * nyq;
	}
    }

  std::vector<double> k = dsptools::design_lowpass_fir( opt.ripple , tw_used , opt.fs_fine , lp_used );
  double ksum = 0;
  for ( double x : k ) ksum += x;
  for ( double & x : k ) x /= ksum;     // unit DC gain: bpm levels preserved
  n_taps = k.size();
  const int L = n_taps / 2;             // odd length: centre tap = no delay

  // coverage: mean of fine-bin coverage over a cov_win window (nominal length:
  // windows running off the recording lose coverage), via prefix sums
  std::vector<double> cs( nf + 1 , 0 );
  for ( int i = 0 ; i < nf ; i++ ) cs[i+1] = cs[i] + fc[i];
  const int W = std::max( 1 , (int)std::llround( opt.cov_win * opt.fs_fine ) );

  std::vector<std::pair<double,double> > bad_sec_ints;

  for ( int j = 0 ; j < grid.n ; j++ )
    {
      const int i = j * m;
      double sh = 0;
      for ( int q = 0 ; q < n_taps ; q++ )
	sh += k[q] * fh[ std::min( std::max( i + q - L , 0 ) , nf - 1 ) ];
      hr[j] = sh;

      const int lo = std::max( 0 , i - W / 2 ) , hi = std::min( nf , i - W / 2 + W );
      cov[j] = hi > lo ? ( cs[hi] - cs[lo] ) / W : 0;

      if ( cov[j] < opt.min_cov )
	{
	  ++n_bad_samples;
	  const double ctr = j * inc;
	  bad_sec_ints.push_back( std::make_pair( std::max( 0.0 , ctr - inc / 2.0 ) , std::min( T , ctr + inc / 2.0 ) ) );
	}
    }

  //
  // Bad intervals: long gaps, plus low-coverage samples
  //

  for ( const auto & g : gaps )
    if ( g.second - g.first > opt.max_gap )
      bad_sec_ints.push_back( g );

  bad_sec_ints = merge( bad_sec_ints );

  for ( const auto & b : bad_sec_ints )
    {
      bad_sec += b.second - b.first;
      bad.push_back( interval_t( grid.origin + (uint64_t)std::llround( b.first * globals::tp_1sec ) ,
				 grid.origin + (uint64_t)std::llround( b.second * globals::tp_1sec ) ) );
    }

}


int hr_track_t::fine_rate( double inc )
{
  const int lo = (int)std::ceil( std::max( 4.0 , 4.0 / inc ) - 1e-9 );
  for ( int f = lo ; f <= 100000 ; f++ )
    {
      const double m = f * inc;
      if ( std::fabs( m - std::llround( m ) ) < 1e-6 ) return f;
    }
  return 0;
}
