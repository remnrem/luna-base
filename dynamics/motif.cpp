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

#include "dynamics/motif.h"
#include "dynamics/motif-core.h"

#include "edf/edf.h"
#include "edf/slice.h"
#include "annot/annot.h"
#include "timeline/timeline.h"
#include "param.h"
#include "helper/helper.h"
#include "helper/logger.h"
#include "db/db.h"
#include "defs/defs.h"

#include <vector>
#include <string>
#include <set>
#include <map>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <random>
#include <cctype>

extern writer_t writer;
extern logger_t logger;

//
// MOTIF : Luna interface to the motif engine (dynamics/motif-core.*)
//
// The input is any set of already-derived channels (HILBERT/PSD/POPS/
// HRV/HDSTATS outputs, etc.) sharing one sampling rate.  No signal-type
// specific processing happens here.  This layer:
//
//   - pulls each contiguous EDF(+D) segment (timeline_t::segments()) with
//     slice_t, never concatenating across gaps;
//   - marks samples invalid if any feature is non-finite, the sample lies
//     in a masked epoch, an excl= annotation, outside incl= annotations,
//     or (if strata= is given) outside every stratum annotation;
//   - splits the remaining valid runs into blocks at stratum changes and
//     (optionally) every block-sec seconds -- windows never span blocks
//     and surrogates are generated within blocks;
//   - fits the normalization on the observed data (or uses the motif
//     file's normalization when applying fixed motifs);
//   - calls motif::discover() / motif::apply(), and writes results,
//     occurrence annotations and an optional motif file.
//

namespace {

  typedef std::vector<std::pair<uint64_t,uint64_t> > ivec_t; // merged, sorted [start,stop)

  ivec_t merge_intervals( std::vector<std::pair<uint64_t,uint64_t> > v )
  {
    std::sort( v.begin() , v.end() );
    ivec_t out;
    for (size_t i=0; i<v.size(); i++)
      {
	if ( v[i].second <= v[i].first ) continue;
	if ( ! out.empty() && v[i].first <= out.back().second )
	  out.back().second = std::max( out.back().second , v[i].second );
	else out.push_back( v[i] );
      }
    return out;
  }

  ivec_t annot_intervals( edf_t & edf , const std::vector<std::string> & names , const std::string & opt )
  {
    std::vector<std::pair<uint64_t,uint64_t> > v;
    for (size_t k=0; k<names.size(); k++)
      {
	annot_t * a = edf.annotations->find( names[k] );
	if ( a == NULL )
	  {
	    logger << "  ** warning: " << opt << " annotation " << names[k] << " not found\n";
	    continue;
	  }
	for (annot_map_t::const_iterator ii = a->interval_events.begin(); ii != a->interval_events.end(); ++ii)
	  v.push_back( std::make_pair( ii->first.interval.start , ii->first.interval.stop ) );
      }
    return merge_intervals( v );
  }

  inline bool in_ivec( const ivec_t & iv , uint64_t tp )
  {
    if ( iv.empty() ) return false;
    ivec_t::const_iterator it = std::upper_bound( iv.begin() , iv.end() ,
						  std::make_pair( tp , std::numeric_limits<uint64_t>::max() ) );
    if ( it == iv.begin() ) return false;
    --it;
    return tp >= it->first && tp < it->second;
  }

  std::string join( const std::vector<std::string> & v , const std::string & d )
  {
    std::string s;
    for (size_t i=0; i<v.size(); i++) { if ( i ) s += d; s += v[i]; }
    return s;
  }

}


void dsptools::motif_discovery( edf_t & edf , param_t & param )
{

  //
  // Mode: discovery (default) or application of fixed motifs
  //

  const bool apply_mode = param.has( "motifs" );

  motif::motif_file_t mf;
  if ( apply_mode )
    {
      std::string err;
      const std::string fn = Helper::expand( param.requires( "motifs" ) );
      if ( ! motif::load_motifs( fn , &mf , &err ) )
	Helper::halt( "MOTIF: problem reading motifs=" + fn + " : " + err );
      if ( mf.motifs.empty() )
	Helper::halt( "MOTIF: no motifs in " + fn );
    }

  //
  // Features
  //

  std::vector<std::string> feat_labels;
  std::vector<int> feat_slot;

  if ( apply_mode )
    {
      // features are taken, in order, from the motif file
      signal_list_t all = edf.header.signal_list( join( mf.features , "," ) , true );
      for (size_t f=0; f<mf.features.size(); f++)
	{
	  int k = -1;
	  for (int j=0; j<all.size(); j++)
	    if ( Helper::iequals( all.label(j) , mf.features[f] ) ) { k = all(j); break; }
	  if ( k == -1 ) Helper::halt( "MOTIF: motif-file feature not found: " + mf.features[f] );
	  feat_labels.push_back( mf.features[f] );
	  feat_slot.push_back( k );
	}
    }
  else
    {
      signal_list_t signals = edf.header.signal_list( param.requires( "sig" ) , true );
      for (int s=0; s<signals.size(); s++)
	{
	  feat_labels.push_back( signals.label(s) );
	  feat_slot.push_back( signals(s) );
	}
    }

  const int nf = feat_labels.size();
  if ( nf == 0 ) Helper::halt( "MOTIF: no signals found" );

  //
  // Common sampling rate (required)
  //

  const double sr = edf.header.sampling_freq( feat_slot[0] );
  if ( ! ( sr > 0 ) ) Helper::halt( "MOTIF: " + feat_labels[0] + " has no valid sampling rate" );
  for (int f=1; f<nf; f++)
    {
      const double sr2 = edf.header.sampling_freq( feat_slot[f] );
      if ( std::fabs( sr2 - sr ) > 1e-6 * sr )
	Helper::halt( "MOTIF: all signals must share one sampling rate: "
		      + feat_labels[0] + "=" + Helper::dbl2str( sr ) + " Hz, "
		      + feat_labels[f] + "=" + Helper::dbl2str( sr2 ) + " Hz (use RESAMPLE first)" );
    }
  if ( apply_mode && std::fabs( mf.sr - sr ) > 1e-6 * sr )
    Helper::halt( "MOTIF: motif file sampling rate (" + Helper::dbl2str( mf.sr )
		  + " Hz) does not match the data (" + Helper::dbl2str( sr ) + " Hz)" );

  if ( sr > 32 )
    logger << "  ** note: MOTIF is designed for derived, low-rate (~1 Hz) feature channels; sr="
	   << sr << " Hz\n";

  //
  // Log-transform flags and weights
  //

  std::vector<bool> logx( nf , false );
  std::vector<double> weights( nf , 1.0 );

  if ( apply_mode )
    {
      logx = mf.norm.logx;
      weights = mf.weights;
    }
  else
    {
      if ( param.has( "log" ) )
	{
	  if ( param.empty( "log" ) ) logx.assign( nf , true );
	  else
	    {
	      std::vector<std::string> l = param.strvector( "log" );
	      for (size_t k=0; k<l.size(); k++)
		{
		  bool fnd = false;
		  for (int f=0; f<nf; f++)
		    if ( Helper::iequals( l[k] , feat_labels[f] ) ) { logx[f] = true; fnd = true; }
		  if ( ! fnd ) Helper::halt( "MOTIF: log= signal not in sig=: " + l[k] );
		}
	    }
	}

      if ( param.has( "w" ) )
	{
	  weights = param.dblvector( "w" );
	  if ( (int)weights.size() != nf )
	    Helper::halt( "MOTIF: w= must give one weight per signal (" + Helper::int2str( nf ) + ")" );
	}
    }

  //
  // Validity intervals: masked epochs, excl=, incl=, strata=
  //

  std::vector<std::pair<uint64_t,uint64_t> > excl_raw;

  if ( param.has( "excl" ) )
    {
      ivec_t a = annot_intervals( edf , param.strvector( "excl" ) , "excl=" );
      excl_raw.insert( excl_raw.end() , a.begin() , a.end() );
    }

  int n_masked_epochs = 0;
  if ( edf.timeline.is_epoch_mask_set() )
    {
      edf.timeline.first_epoch();
      while ( 1 )
	{
	  const int e = edf.timeline.next_epoch_ignoring_mask();
	  if ( e == -1 ) break;
	  if ( edf.timeline.masked_epoch( e ) )
	    {
	      interval_t iv = edf.timeline.epoch( e );
	      excl_raw.push_back( std::make_pair( iv.start , iv.stop ) );
	      ++n_masked_epochs;
	    }
	}
    }

  const ivec_t excl = merge_intervals( excl_raw );

  const bool has_incl = param.has( "incl" );
  const ivec_t incl = has_incl ? annot_intervals( edf , param.strvector( "incl" ) , "incl=" ) : ivec_t();

  std::vector<std::string> strata_labels;
  std::vector<ivec_t> strata;
  const bool has_strata = param.has( "strata" );
  if ( has_strata )
    {
      strata_labels = param.strvector( "strata" );
      for (size_t k=0; k<strata_labels.size(); k++)
	strata.push_back( annot_intervals( edf , std::vector<std::string>( 1 , strata_labels[k] ) , "strata=" ) );
    }
  else
    strata_labels.push_back( "." );
  const int nstrata = strata_labels.size();

  const double block_sec = param.has( "block-sec" ) ? param.requires_dbl( "block-sec" ) : 0;
  const int block_n = block_sec > 0 ? (int)std::floor( block_sec * sr + 0.5 ) : 0;

  //
  // Build the block-structured series from each contiguous segment
  //

  motif::series_t S;
  S.names = feat_labels;
  S.X.resize( nf );
  std::vector<uint64_t> tps;           // per stored sample

  const uint64_t sample_tp = (uint64_t)( (double)globals::tp_1sec / sr + 0.5 );

  long n_total = 0 , n_nonfinite = 0 , n_excl = 0 , n_nonpos = 0 , n_nostrat = 0;

  std::set<interval_t> segs = edf.timeline.segments();

  for (std::set<interval_t>::const_iterator si = segs.begin(); si != segs.end(); ++si)
    {
      std::vector<std::vector<double> > d( nf );
      std::vector<uint64_t> tp;
      for (int f=0; f<nf; f++)
	{
	  slice_t slice( edf , feat_slot[f] , *si );
	  d[f] = *slice.pdata();
	  if ( f == 0 ) tp = *slice.ptimepoints();
	  if ( d[f].size() != d[0].size() )
	    Helper::halt( "MOTIF: internal error, signals differ in length within a segment" );
	}

      const int n = d[0].size();
      if ( (int)tp.size() != n ) Helper::halt( "MOTIF: internal error, time-points/samples mismatch" );
      n_total += n;

      std::vector<char> valid( n , 1 );
      std::vector<int> st( n , 0 );

      for (int i=0; i<n; i++)
	{
	  bool ok = true;
	  for (int f=0; f<nf; f++)
	    if ( ! std::isfinite( d[f][i] ) ) { ok = false; ++n_nonfinite; break; }
	  if ( ok )
	    for (int f=0; f<nf; f++)
	      if ( logx[f] && ! ( d[f][i] > 0 ) ) { ok = false; ++n_nonpos; break; }
	  if ( ok && ( in_ivec( excl , tp[i] ) || ( has_incl && ! in_ivec( incl , tp[i] ) ) ) )
	    { ok = false; ++n_excl; }
	  if ( ok && has_strata )
	    {
	      int s = -1;
	      for (int k=0; k<nstrata; k++)
		if ( in_ivec( strata[k] , tp[i] ) ) { s = k; break; }
	      if ( s == -1 ) { ok = false; ++n_nostrat; }
	      else st[i] = s;
	    }
	  valid[i] = ok;
	}

      // runs of valid samples with a constant stratum and regular spacing
      int i = 0;
      while ( i < n )
	{
	  if ( ! valid[i] ) { ++i; continue; }
	  int j = i + 1;
	  while ( j < n && valid[j] && st[j] == st[i] )
	    {
	      const uint64_t dt = tp[j] - tp[j-1];
	      const uint64_t err = dt > sample_tp ? dt - sample_tp : sample_tp - dt;
	      if ( 2 * err > sample_tp ) break;
	      ++j;
	    }

	  const int len = j - i;
	  const int npieces = block_n > 0 ? std::max( 1 , (int)std::floor( (double)len / block_n + 0.5 ) ) : 1;
	  for (int p=0; p<npieces; p++)
	    {
	      const int a = i + (int)( (long)len * p / npieces );
	      const int b = i + (int)( (long)len * ( p + 1 ) / npieces );
	      if ( b <= a ) continue;
	      motif::block_t blk;
	      blk.start = S.n();
	      blk.len = b - a;
	      blk.stratum = st[i];
	      S.blocks.push_back( blk );
	      for (int f=0; f<nf; f++)
		S.X[f].insert( S.X[f].end() , d[f].begin() + a , d[f].begin() + b );
	      tps.insert( tps.end() , tp.begin() + a , tp.begin() + b );
	    }
	  i = j;
	}
    }

  const long n_valid = S.n();

  logger << "  MOTIF: " << nf << " feature(s) at " << sr << " Hz, "
	 << segs.size() << " segment(s), " << S.blocks.size() << " block(s)\n"
	 << "  valid samples " << n_valid << " of " << n_total
	 << " (" << n_valid / sr / 3600.0 << " h)";
  if ( n_nonfinite ) logger << "; " << n_nonfinite << " non-finite";
  if ( n_nonpos ) logger << "; " << n_nonpos << " non-positive (log)";
  if ( n_excl ) logger << "; " << n_excl << " excluded (masks/annotations)";
  if ( n_nostrat ) logger << "; " << n_nostrat << " outside strata";
  logger << "\n";
  if ( n_masked_epochs ) logger << "  " << n_masked_epochs << " masked epoch(s) treated as invalid\n";

  if ( n_valid == 0 )
    {
      logger << "  ** no valid data, MOTIF skipped\n";
      return;
    }

  //
  // Normalization: fitted on these data (discovery; or apply with
  // renorm=T), else taken from the motif file
  //

  motif::norm_t nm;
  const bool renorm = apply_mode && param.has( "renorm" ) && param.yesno( "renorm" );
  if ( apply_mode && ! renorm ) nm = mf.norm;
  else
    {
      motif::norm_method_t method = apply_mode ? mf.norm.method : motif::NORM_ROBUST;
      if ( ! apply_mode && param.has( "norm" ) && ! motif::parse_norm( param.value( "norm" ) , &method ) )
	Helper::halt( "MOTIF: norm= must be none, z or robust, but found: " + param.value( "norm" ) );
      nm = motif::fit_norm( S , method , logx );
      int nconst = 0;
      for (int f=0; f<nf; f++)
	if ( nm.constant[f] )
	  {
	    logger << "  ** warning: " << feat_labels[f] << " is (near-)constant over valid data;"
		   << " it carries no information and is given zero weight\n";
	    weights[f] = 0;
	    ++nconst;
	  }
      if ( nconst == nf ) Helper::halt( "MOTIF: all features are constant" );
      if ( renorm ) logger << "  renorm=T: normalization refitted on this recording (" << motif::norm_label( method ) << ")\n";
    }

  if ( ! motif::apply_norm( S , nm ) )
    Helper::halt( "MOTIF: internal error, log-transform of non-positive value" );

  //
  // Options
  //

  motif::options_t opt;
  opt.weights = weights;
  opt.nstrata = nstrata;
  opt.stride = param.has( "stride" ) ? param.requires_int( "stride" ) : 1;
  opt.ncand = param.has( "cands" ) ? param.requires_int( "cands" ) : 500;
  opt.nreps = param.has( "nreps" ) ? param.requires_int( "nreps" ) : 20;
  opt.min_occ = param.has( "min-occ" ) ? param.requires_int( "min-occ" ) : 20;
  opt.min_blocks = param.has( "min-blocks" ) ? param.requires_int( "min-blocks" ) : 1;
  opt.min_fold = param.has( "min-fold" ) ? param.requires_dbl( "min-fold" ) : 1.0;
  opt.ngrid = param.has( "ngrid" ) ? param.requires_int( "ngrid" ) : 40;
  opt.pmin = param.has( "pmin" ) ? param.requires_dbl( "pmin" ) : 0.0005;
  opt.pmax = param.has( "pmax" ) ? param.requires_dbl( "pmax" ) : 0.1;
  opt.pc = param.has( "pc" ) ? param.requires_dbl( "pc" ) : 1.0;
  opt.top = param.has( "top" ) ? param.requires_int( "top" ) : 20;
  opt.redund = param.has( "redund" ) ? param.requires_dbl( "redund" ) : 0.5;
  opt.seed = param.has( "seed" ) ? (uint64_t)param.requires_int( "seed" ) : 12345;

  if ( opt.nreps < 1 && ! ( param.has( "null" ) && param.value( "null" ) == "none" ) )
    Helper::halt( "MOTIF: nreps must be >= 1, but found: " + Helper::int2str( (int)opt.nreps ) );
  if ( opt.stride < 1 ) Helper::halt( "MOTIF: stride must be >= 1, but found: " + Helper::int2str( (int)opt.stride ) );
  if ( ! ( opt.pmin > 0 && opt.pmax > opt.pmin && opt.pmax < 1 ) )
    Helper::halt( "MOTIF: require 0 < pmin < pmax < 1, but found pmin=" + Helper::dbl2str( opt.pmin ) + " pmax=" + Helper::dbl2str( opt.pmax ) );
  if ( opt.pc < 0 ) Helper::halt( "MOTIF: pc must be >= 0, but found: " + Helper::dbl2str( opt.pc ) );

  // selection: recurrence (default; null-free) or null-adjusted enrichment
  opt.select = motif::SELECT_RECUR;
  if ( param.has( "select" ) && ! motif::parse_select( param.value( "select" ) , &opt.select ) )
    Helper::halt( "MOTIF: select= must be recur or enrich, but found: " + param.value( "select" ) );
  opt.rec_r = 0;   // automatic
  if ( param.has( "rec-r" ) && param.value( "rec-r" ) != "auto" )
    {
      opt.rec_r = param.requires_dbl( "rec-r" );
      if ( ! ( opt.rec_r > 0 ) ) Helper::halt( "MOTIF: rec-r must be > 0 or auto, but found: " + Helper::dbl2str( opt.rec_r ) );
    }

  // null models: the first is the primary null (drives select=enrich);
  // all are reported; null=none: no surrogates (recurrence only)
  std::vector<motif::null_method_t> nulls;
  bool no_null = false;
  if ( param.has( "null" ) )
    {
      std::vector<std::string> nl = param.strvector( "null" );
      for (size_t k=0; k<nl.size(); k++)
	{
	  if ( nl[k] == "none" ) { no_null = true; continue; }
	  motif::null_method_t x;
	  if ( ! motif::parse_null( nl[k] , &x ) )
	    Helper::halt( "MOTIF: null= values must be iaaft, mphase, phase, shift or none, but found: " + nl[k] );
	  if ( std::find( nulls.begin() , nulls.end() , x ) == nulls.end() ) nulls.push_back( x );
	}
      if ( no_null && ! nulls.empty() ) Helper::halt( "MOTIF: null=none cannot be combined with other nulls" );
    }
  if ( nulls.empty() && ! no_null ) nulls.push_back( apply_mode ? mf.null : motif::NULL_IAAFT );
  opt.null = nulls.empty() ? motif::NULL_IAAFT : nulls[0];
  if ( no_null )
    {
      if ( opt.select == motif::SELECT_ENRICH && ! apply_mode )
	Helper::halt( "MOTIF: select=enrich requires a null model" );
      opt.nreps = 0;
    }

  // multivariate IAAFT settings (see docs/motif-design.md): preset first,
  // then individual overrides
  if ( param.has( "iaaft-tisean" ) && param.yesno( "iaaft-tisean" ) )
    opt.iaaft = motif::iaaft_param_t::tisean();
  if ( param.has( "iaaft-iter" ) ) opt.iaaft.max_iter = param.requires_int( "iaaft-iter" );
  if ( param.has( "iaaft-tol" ) ) opt.iaaft.tol = param.requires_dbl( "iaaft-tol" );
  if ( param.has( "iaaft-out" ) )
    {
      const std::string v = param.value( "iaaft-out" );
      if ( v == "marg" ) opt.iaaft.exact_spectrum = false;
      else if ( v == "spec" ) opt.iaaft.exact_spectrum = true;
      else Helper::halt( "MOTIF: iaaft-out= must be marg (exact marginals) or spec (exact spectra), but found: " + v );
    }
  if ( param.has( "iaaft-rot" ) )
    {
      const std::string v = param.value( "iaaft-rot" );
      if ( v == "ls" ) opt.iaaft.weighted = true;
      else if ( v == "eq20" ) opt.iaaft.weighted = false;
      else Helper::halt( "MOTIF: iaaft-rot= must be ls (amplitude-weighted least squares) or eq20 (unweighted), but found: " + v );
    }
  if ( param.has( "iaaft-init" ) )
    {
      const std::string v = param.value( "iaaft-init" );
      if ( v == "phase" ) opt.iaaft.shuffle_init = false;
      else if ( v == "shuffle" ) opt.iaaft.shuffle_init = true;
      else Helper::halt( "MOTIF: iaaft-init= must be phase or shuffle, but found: " + v );
    }
  if ( opt.iaaft.max_iter < 0 ) Helper::halt( "MOTIF: iaaft-iter must be >= 0, but found: " + Helper::int2str( (int)opt.iaaft.max_iter ) );
  if ( opt.iaaft.tol < 0 ) Helper::halt( "MOTIF: iaaft-tol must be >= 0, but found: " + Helper::dbl2str( opt.iaaft.tol ) );

  if ( param.has( "score" ) && ! motif::parse_score( param.value( "score" ) , &opt.score ) )
    Helper::halt( "MOTIF: score= must be kl, cdf, excess, logfold or soft, but found: " + param.value( "score" ) );

  if ( param.has( "dist" ) )
    {
      const std::string dm = param.value( "dist" );
      if ( dm == "auto" ) opt.dist = motif::DIST_AUTO;
      else if ( dm == "direct" ) opt.dist = motif::DIST_DIRECT;
      else if ( dm == "fft" ) opt.dist = motif::DIST_FFT;
      else Helper::halt( "MOTIF: dist= must be auto, direct or fft, but found: " + dm );
    }

  const double valid_hrs = n_valid / sr / 3600.0;

  if ( std::find( nulls.begin() , nulls.end() , motif::NULL_IAAFT ) != nulls.end() )
    logger << "  iaaft: rotation=" << ( opt.iaaft.weighted ? "ls" : "eq20" )
	   << " init=" << ( opt.iaaft.shuffle_init ? "shuffle" : "phase" )
	   << " iter<=" << opt.iaaft.max_iter
	   << ( opt.iaaft.tol > 0 ? " tol=" + Helper::dbl2str( opt.iaaft.tol ) : std::string( "" ) )
	   << ( opt.iaaft.converge ? " stop=no-decrease" : "" )
	   << " out=" << ( opt.iaaft.exact_spectrum ? "spec" : "marg" ) << "\n";

  //
  // Surrogate diagnostics (optional): observed vs each null
  //

  if ( param.has( "diag" ) && param.yesno( "diag" ) )
    {
      const int dn = param.has( "diag-nreps" ) ? param.requires_int( "diag-nreps" ) : 3;
      const int maxlag = param.has( "diag-lag" ) ? (int)std::floor( param.requires_dbl( "diag-lag" ) * sr + 0.5 ) : (int)std::floor( 60 * sr + 0.5 );
      const int seglen = param.has( "diag-seg" ) ? param.requires_int( "diag-seg" ) : 256;
      const int envw = param.has( "diag-env" ) ? (int)std::floor( param.requires_dbl( "diag-env" ) * sr + 0.5 ) : (int)std::floor( 30 * sr + 0.5 );

      std::vector<std::string> src;
      std::vector<motif::diag_t> dg;
      src.push_back( "OBS" );
      dg.push_back( motif::describe( S , maxlag , seglen , envw ) );
      for (size_t k=0; k<nulls.size(); k++)
	{
	  std::vector<motif::diag_t> reps;
	  for (int r=1; r<=dn; r++)
	    {
	      std::seed_seq sq{ (uint32_t)( opt.seed & 0xffffffffu ) , (uint32_t)( opt.seed >> 32 ) , (uint32_t)r , 0x6d6f7469u };
	      std::mt19937_64 rng( sq );
	      motif::series_t sur;
	      motif::make_surrogate( S , sur , nulls[k] , rng , opt.iaaft );
	      reps.push_back( motif::describe( sur , maxlag , seglen , envw ) );
	    }
	  std::string lab = motif::null_label( nulls[k] );
	  for (size_t c=0; c<lab.size(); c++) lab[c] = toupper( lab[c] );
	  src.push_back( lab );
	  dg.push_back( motif::average( reps ) );
	}

      for (size_t k=0; k<src.size(); k++)
	{
	  const motif::diag_t & D = dg[k];
	  writer.level( src[k] , "SRC" );
	  for (int f=0; f<nf; f++)
	    {
	      writer.level( feat_labels[f] , globals::signal_strat );
	      const motif::diag_feature_t & F = D.f[f];
	      writer.value( "MEAN" , F.mean ); writer.value( "SD" , F.sd );
	      writer.value( "SKEW" , F.skew ); writer.value( "KURT" , F.kurt );
	      writer.value( "Q05" , F.q05 ); writer.value( "Q50" , F.q50 ); writer.value( "Q95" , F.q95 );
	      for (size_t l=0; l<D.lags.size(); l++)
		{
		  writer.level( D.lags[l] / sr , "LAG" );
		  writer.value( "ACF" , F.acf[l] );
		}
	      if ( ! D.lags.empty() ) writer.unlevel( "LAG" );
	      for (size_t b=0; b<D.band_lo.size(); b++)
		{
		  writer.level( Helper::dbl2str( D.band_lo[b] * sr , 4 ) + "-" + Helper::dbl2str( D.band_hi[b] * sr , 4 ) , globals::band_strat );
		  writer.value( "LOGP" , F.logpow[b] );
		}
	      if ( ! D.band_lo.empty() ) writer.unlevel( globals::band_strat );
	    }
	  writer.unlevel( globals::signal_strat );

	  for (int a=0; a<nf; a++)
	    for (int c=a+1; c<nf; c++)
	      {
		writer.level( feat_labels[a] , globals::signal1_strat );
		writer.level( feat_labels[c] , globals::signal2_strat );
		const motif::diag_pair_t & P = D.p[a][c];
		writer.value( "R0" , P.r0 ); writer.value( "XC" , P.xc ); writer.value( "XLAG" , P.xlag / sr );
		writer.value( "ENV_R" , P.env_r ); writer.value( "SQ_R" , P.sq_r );
		for (size_t b=0; b<D.band_lo.size(); b++)
		  {
		    writer.level( Helper::dbl2str( D.band_lo[b] * sr , 4 ) + "-" + Helper::dbl2str( D.band_hi[b] * sr , 4 ) , globals::band_strat );
		    writer.value( "COH" , P.coh[b] );
		  }
		if ( ! D.band_lo.empty() ) writer.unlevel( globals::band_strat );
	      }
	  if ( nf > 1 ) { writer.unlevel( globals::signal2_strat ); writer.unlevel( globals::signal1_strat ); }
	}
      writer.unlevel( "SRC" );
      logger << "  surrogate diagnostics written for " << nulls.size() << " null(s), " << dn << " realization(s) each\n";
    }

  if ( param.has( "diag-only" ) && param.yesno( "diag-only" ) ) return;

  //
  // Run
  //

  std::vector<motif::motif_result_t> res;
  motif::timing_t tm;

  try
    {
      if ( apply_mode )
	{
	  logger << "  applying " << mf.motifs.size() << " fixed motif(s); null="
		 << ( nulls.empty() ? std::string( "none" ) : motif::null_label( opt.null ) )
		 << " nreps=" << opt.nreps << "\n";
	  res = motif::apply( S , mf.motifs , opt , &tm );
	}
      else
	{
	  const std::vector<double> durs = param.dblvector( "dur" );
	  if ( durs.empty() ) Helper::halt( "MOTIF: requires dur=" );
	  std::vector<int> ms;
	  for (size_t di=0; di<durs.size(); di++)
	    {
	      const int m = (int)std::floor( durs[di] * sr + 0.5 );
	      if ( m < 2 ) Helper::halt( "MOTIF: dur=" + Helper::dbl2str( durs[di] ) + " spans fewer than 2 samples" );
	      ms.push_back( m );
	    }

	  logger << "  select=" << motif::select_label( opt.select );
	  if ( opt.select == motif::SELECT_RECUR ) logger << " rec-r=" << ( opt.rec_r > 0 ? Helper::dbl2str( opt.rec_r ) : std::string( "auto" ) );
	  logger << " null=" << ( nulls.empty() ? std::string( "none" ) : motif::null_label( opt.null ) )
		 << " nreps=" << opt.nreps
		 << " cands=" << opt.ncand
		 << " norm=" << motif::norm_label( nm.method )
		 << " score=" << motif::score_label( opt.score )
		 << " min-occ=" << opt.min_occ
		 << " pmax=" << opt.pmax
		 << " seed=" << opt.seed << "\n";

	  std::vector<motif::run_stats_t> rs;
	  res = motif::discover( S , opt , ms , &rs , &tm );

	  std::vector<int> nper( ms.size() , 0 );
	  for (size_t k=0; k<res.size(); k++)
	    for (size_t di=0; di<ms.size(); di++)
	      if ( res[k].def.q.m == ms[di] ) { nper[di]++; break; }

	  for (size_t di=0; di<ms.size(); di++)
	    {
	      logger << "  dur=" << durs[di] << "s (" << ms[di] << " samples): "
		     << rs[di].nwin << " windows (all evaluated), " << rs[di].ncand << " candidates, "
		     << rs[di].npass << " passing, " << nper[di] << " motif families"
		     << " [" << ( rs[di].dist_fft ? "fft L=" + Helper::int2str( rs[di].fft_len ) : std::string( "direct" ) ) << "]\n";
	      writer.level( durs[di] , "MDUR" );
	      writer.value( "NWIN" , (double)rs[di].nwin );
	      writer.value( "NCAND" , rs[di].ncand );
	      writer.value( "NPASS" , rs[di].npass );
	      writer.value( "NM" , nper[di] );
	      if ( opt.select == motif::SELECT_RECUR )
		{
		  writer.value( "REC_R" , rs[di].rec_r );
		  logger << "    recurrence radius = " << rs[di].rec_r << " x D_ref" << ( opt.rec_r > 0 ? "" : " (auto)" ) << "\n";
		}
	      writer.unlevel( "MDUR" );
	    }

	  for (size_t k=0; k<res.size(); k++)
	    res[k].def.id = "M" + Helper::int2str( (int)k + 1 );
	}
    }
  catch ( std::exception & e )
    {
      Helper::halt( std::string( "MOTIF: " ) + e.what() );
    }

  logger << "  timing (s): total " << tm.total << " | surrogates " << tm.surrogate
	 << " | prepare " << tm.prepare << " | profiles " << tm.profile
	 << " | counting " << tm.counting << " | select " << tm.select << " | final " << tm.final_ << "\n"
	 << "  " << (long)tm.n_profiles << " distance profiles, " << tm.n_dist << " template-window distances\n";

  //
  // Exposure per stratum (valid time)
  //

  std::vector<double> s_hrs( nstrata , 0 );
  for (size_t b=0; b<S.blocks.size(); b++)
    s_hrs[ S.blocks[b].stratum ] += S.blocks[b].len / sr / 3600.0;

  //
  // Output
  //

  writer.value( "NFEAT" , nf );
  writer.value( "NBLOCKS" , (int)S.blocks.size() );
  writer.value( "VALID_HRS" , valid_hrs );
  writer.value( "NM" , (int)res.size() );
  if ( param.has( "timing" ) && param.yesno( "timing" ) )
    {
      writer.value( "T_TOTAL" , tm.total );
      writer.value( "T_SURR" , tm.surrogate );
      writer.value( "T_PREP" , tm.prepare );
      writer.value( "T_PROF" , tm.profile );
      writer.value( "T_COUNT" , tm.counting );
      writer.value( "T_SELECT" , tm.select );
      writer.value( "T_FINAL" , tm.final_ );
      writer.value( "NPROF" , tm.n_profiles );
      writer.value( "NDIST" , tm.n_dist );
    }

  const bool out_occ = param.has( "occ" ) ? param.yesno( "occ" ) : false;
  const bool out_tpl = param.has( "tpl" ) ? param.yesno( "tpl" ) : true;
  const bool out_curves = param.has( "curves" ) ? param.yesno( "curves" ) : false;
  const bool do_annot = param.has( "annot" );
  const std::string annot_prefix = do_annot && ! param.empty( "annot" ) ? param.value( "annot" ) : "MOTIF";

  std::vector<std::string> used;
  for (int f=0; f<nf; f++) if ( weights[f] > 0 ) used.push_back( feat_labels[f] );
  const std::string feat_str = join( used , "," );

  //
  // Evaluate the final motifs against each null (at the selected radius),
  // and optionally over a wide radius grid (curves)
  //

  std::vector<std::vector<motif::grid_t> > at_null( nulls.size() ) , curves( nulls.size() );
  if ( ! res.empty() )
    {
      std::vector<motif::eval_item_t> it_r( res.size() ) , it_c( res.size() );
      for (size_t k=0; k<res.size(); k++)
	{
	  it_r[k].q = it_c[k].q = res[k].def.q;
	  it_r[k].seed_win = it_c[k].seed_win = res[k].seed_win;
	  it_r[k].thr.assign( 1 , res[k].def.radius );
	}
      motif::options_t copt = opt;
      copt.pmin = param.has( "curve-pmin" ) ? param.requires_dbl( "curve-pmin" ) : 1e-4;
      copt.pmax = param.has( "curve-pmax" ) ? param.requires_dbl( "curve-pmax" ) : 0.5;
      copt.ngrid = param.has( "curve-n" ) ? param.requires_int( "curve-n" ) : 30;
      try
	{
	  for (size_t k=0; k<nulls.size(); k++)
	    {
	      if ( k > 0 ) at_null[k] = motif::evaluate( S , it_r , opt , nulls[k] );
	      if ( out_curves ) curves[k] = motif::evaluate( S , it_c , copt , nulls[k] );
	    }
	}
      catch ( std::exception & e ) { Helper::halt( std::string( "MOTIF: " ) + e.what() ); }
    }

  for (size_t k=0; k<res.size(); k++)
    {
      const motif::motif_result_t & r = res[k];
      const motif::stats_t & st = r.st;
      const int m = r.def.q.m;

      writer.level( r.def.id , "MOTIF" );

      writer.value( "DUR" , m / sr );
      writer.value( "NS" , m );
      writer.value( "FEATURES" , feat_str );
      writer.value( "NFEAT" , (int)used.size() );
      writer.value( "RADIUS" , r.def.radius );
      writer.value( "N" , (int)r.occ.size() );
      writer.value( "N_EST" , st.ev_obs );
      writer.value( "P_OBS" , st.p_obs );
      // recurrence (null-free): radius and occurrence distances relative to
      // the template's median distance to all windows
      const double dref = r.grid.dref;
      if ( dref > 0 )
	{
	  writer.value( "D_REF" , dref );
	  writer.value( "REL_RADIUS" , r.def.radius / dref );
	  writer.value( "REL_DIST" , r.mean_dist / dref );
	}
      if ( r.has_null )
	{
	  writer.value( "EXP" , st.ev_null_mean );
	  writer.value( "EXP_SD" , st.ev_null_sd );
	  writer.value( "P_NULL" , st.p_null );
	  writer.value( "FOLD" , st.fold );
	  writer.value( "LOGFOLD" , st.logfold );
	  writer.value( "EVENT_FOLD" , st.event_fold );
	  writer.value( "EXCESS" , st.excess );
	  writer.value( "KL" , st.kl );
	  writer.value( "CDF" , st.cdf );
	  writer.value( "SOFT" , st.soft );
	}
      writer.value( "SCORE" , r.score );
      writer.value( "COVERAGE" , r.coverage );
      writer.value( "BLOCKS" , r.nblocks );
      writer.value( "MEAN_DIST" , r.mean_dist );
      writer.value( "RATE" , r.occ.size() / valid_hrs );

      const motif::windows_t W = motif::make_windows( S , m , opt.stride );

      if ( r.discovered )
	{
	  writer.value( "NRED" , r.nred );
	  writer.value( "SEED_SEC" , tps[ W.start[ r.seed_win ] ] / (double)globals::tp_1sec );
	}

      // statistics under each null at the selected radius
      for (size_t nk=0; nk<nulls.size(); nk++)
	{
	  const motif::stats_t s2 = nk == 0 ? st : at_null[nk][k].stats( 0 , opt.pc );
	  writer.level( motif::null_label( nulls[nk] ) , "NULL" );
	  writer.value( "P_NULL" , s2.p_null );
	  writer.value( "EXP" , s2.ev_null_mean );
	  writer.value( "EXP_SD" , s2.ev_null_sd );
	  writer.value( "FOLD" , s2.fold );
	  writer.value( "LOGFOLD" , s2.logfold );
	  writer.value( "EVENT_FOLD" , s2.event_fold );
	  writer.value( "EXCESS" , s2.excess );
	  writer.value( "KL" , s2.kl );
	  writer.value( "CDF" , s2.cdf );
	  writer.value( "SOFT" , s2.soft );

	  if ( out_curves )
	    {
	      const motif::grid_t & G = curves[nk][k];
	      for (int g=0; g<G.size(); g++)
		{
		  const motif::stats_t c = G.stats( g , opt.pc );
		  writer.level( g + 1 , "RIDX" );
		  writer.value( "R" , c.radius );
		  writer.value( "P_OBS" , c.p_obs );
		  writer.value( "P_NULL" , c.p_null );
		  writer.value( "N_OBS" , c.ev_obs );
		  writer.value( "EXP" , c.ev_null_mean );
		  writer.value( "FOLD" , c.fold );
		  writer.value( "LOGFOLD" , c.logfold );
		  writer.value( "KL" , c.kl );
		  writer.value( "CDF" , c.cdf );
		  writer.value( "EXCESS" , c.excess );
		  writer.value( "SOFT" , c.soft );
		}
	      if ( G.size() ) writer.unlevel( "RIDX" );
	    }
	}
      if ( ! nulls.empty() ) writer.unlevel( "NULL" );

      // per-stratum summaries
      if ( has_strata )
	{
	  const motif::grid_t & G = r.grid;
	  const int g = r.g;
	  const double R = G.nreps > 0 ? G.nreps : 1;
	  for (int s=0; s<nstrata; s++)
	    {
	      writer.level( strata_labels[s] , "STRAT" );
	      writer.value( "HRS" , s_hrs[s] );
	      writer.value( "NWIN" , G.s_n[s] );
	      writer.value( "N" , G.s_obs_ev[g*G.S+s] );
	      if ( r.has_null ) writer.value( "EXP" , G.s_null_ev[g*G.S+s] / R );
	      if ( s_hrs[s] > 0 ) writer.value( "RATE" , G.s_obs_ev[g*G.S+s] / s_hrs[s] );
	      if ( G.s_n[s] > 0 )
		{
		  const double po = G.s_obs_win[g*G.S+s] / G.s_n[s];
		  const double pn = ( G.s_null_win[g*G.S+s] + opt.pc ) / ( G.s_n_null[s] + 2 * opt.pc );
		  writer.value( "P_OBS" , po );
		  if ( r.has_null )
		    {
		      writer.value( "P_NULL" , pn );
		      writer.value( "FOLD" , po / pn );
		    }
		}
	    }
	  writer.unlevel( "STRAT" );
	}

      // occurrences: window start -> stored sample index
      std::vector<size_t> occ_start( r.occ.size() );
      std::vector<int> occ_block( r.occ.size() );
      for (size_t e=0; e<r.occ.size(); e++)
	{
	  occ_start[e] = W.start[ r.occ[e].win ];
	  occ_block[e] = W.block[ r.occ[e].win ];
	}

      if ( out_occ )
	{
	  for (size_t e=0; e<r.occ.size(); e++)
	    {
	      writer.level( (int)( e + 1 ) , "OCC" );
	      const uint64_t t0 = tps[ occ_start[e] ];
	      const uint64_t t1 = tps[ occ_start[e] + m - 1 ] + sample_tp;
	      writer.value( "START" , t0 / (double)globals::tp_1sec );
	      writer.value( "STOP" , t1 / (double)globals::tp_1sec );
	      writer.value( "DIST" , r.occ[e].d );
	      writer.value( "BLOCK" , occ_block[e] + 1 );
	      if ( has_strata ) writer.value( "STRAT" , strata_labels[ S.blocks[ occ_block[e] ].stratum ] );
	    }
	  writer.unlevel( "OCC" );
	}

      if ( out_tpl )
	{
	  for (int f=0; f<nf; f++)
	    {
	      if ( weights[f] == 0 ) continue;
	      writer.level( feat_labels[f] , globals::signal_strat );
	      for (int i=0; i<m; i++)
		{
		  writer.level( i / sr , globals::sec_strat );
		  const double z = r.def.q.q[f][i];
		  double raw = motif::unscale( nm , f , z );
		  if ( nm.logx[f] ) raw = std::exp( raw );
		  double sm = 0 , ss = 0;
		  const int no = r.occ.size();
		  for (int e=0; e<no; e++) sm += S.X[f][ occ_start[e] + i ];
		  const double mean = no ? sm / no : 0;
		  for (int e=0; e<no; e++) { const double v = S.X[f][ occ_start[e] + i ] - mean; ss += v * v; }
		  writer.value( "T" , z );
		  writer.value( "T_RAW" , raw );
		  if ( no ) writer.value( "MEAN" , mean );
		  if ( no > 1 ) writer.value( "SD" , std::sqrt( ss / ( no - 1 ) ) );
		}
	      writer.unlevel( globals::sec_strat );
	    }
	  writer.unlevel( globals::signal_strat );
	}

      if ( do_annot )
	{
	  annot_t * a = edf.annotations->add( annot_prefix + "_" + r.def.id );
	  a->description = "MOTIF occurrence";
	  for (size_t e=0; e<r.occ.size(); e++)
	    {
	      const uint64_t t0 = tps[ occ_start[e] ];
	      const uint64_t t1 = tps[ occ_start[e] + m - 1 ] + sample_tp;
	      instance_t * inst = a->add( "." , interval_t( t0 , t1 ) , "." );
	      inst->set( "DIST" , r.occ[e].d );
	    }
	}
    }

  if ( ! res.empty() ) writer.unlevel( "MOTIF" );

  //
  // Save fixed motif definitions (templates are in scaled units; the
  // normalization used is stored alongside)
  //

  if ( param.has( "save" ) )
    {
      motif::motif_file_t out;
      out.sr = sr;
      out.features = feat_labels;
      out.weights = weights;
      out.norm = nm;
      out.null = opt.null;
      for (size_t k=0; k<res.size(); k++) out.motifs.push_back( res[k].def );
      const std::string fn = Helper::expand( param.value( "save" ) );
      try { motif::save_motifs( fn , out ); }
      catch ( std::exception & e ) { Helper::halt( std::string( "MOTIF: " ) + e.what() ); }
      logger << "  saved " << out.motifs.size() << " motif definition(s) to " << fn << "\n";
    }

}
