// MOTIF simulation study (dynamics/motif-core.*): null-model and ranking
// comparisons, seed stability, sensitivity, and cross-recording transfer on
// synthetic 1 Hz multivariate data.
//
// Build (from luna-base, after `make`):
//   g++ -O2 -std=gnu++17 -I. -I/opt/homebrew/include tests/motif_sim.cc \
//       dynamics/motif-core.o -L/opt/homebrew/lib -lfftw3 -o motif_sim
// Run:
//   ./motif_sim [score=kl|cdf|excess|logfold|soft] [experiment ...]
//   experiments: nulls seeds sens block transfer (default all)
//   iaaft[=<matrix>[,<matrix>...],<n annot cols>;<log,features>]   iaaft-hos       (E7, E8)
//   iaaft-disc=<matrix>,<n annot cols>[,<log feature>...]                          (E9)
//   iaaft-conv[=<matrix>[,<matrix>...],<n annot cols>;<log,features>]             (E10)
//   iaaft-enrich=<matrix>,<n annot cols>;<log,features>                           (E11)
//   recur                                                                          (E12)
//   calib=<luna MATRIX file>,<n annot cols>,<K>,<block-samples>,<min-blocks>[,<log feature>...]  (E6)
// See tests/motif/README.md and tests/motif/run_eval.sh.
//
// Not part of `luna __LUNA_TESTS__`: this is an evaluation harness whose
// output is a report, not pass/fail assertions.

#include "dynamics/motif-core.h"

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <string>
#include <vector>
#include <set>
#include <algorithm>
#include <chrono>
#include <complex>
#include <map>
#include <fftw3.h>

using namespace motif;

namespace {

  const int SR = 1;

  double rnorm( std::mt19937_64 & r )
  {
    double u1 = runif( r ) , u2 = runif( r );
    if ( u1 < 1e-300 ) u1 = 1e-300;
    return std::sqrt( -2.0 * std::log( u1 ) ) * std::cos( 2.0 * M_PI * u2 );
  }

  std::vector<double> ar1( int n , double phi , std::mt19937_64 & r )
  {
    std::vector<double> x( n );
    const double s = std::sqrt( 1 - phi * phi );
    x[0] = rnorm( r );
    for (int i=1; i<n; i++) x[i] = phi * x[i-1] + s * rnorm( r );
    return x;
  }

  // AR(2) with a spectral peak at 1/period (cycles/sample), pole radius rho;
  // unit variance
  std::vector<double> ar2( int n , double period , double rho , std::mt19937_64 & r )
  {
    const double a1 = 2 * rho * std::cos( 2 * M_PI / period ) , a2 = -rho * rho;
    std::vector<double> x( n , 0 );
    for (int i=2; i<n; i++) x[i] = a1 * x[i-1] + a2 * x[i-2] + rnorm( r );
    double m = 0 , v = 0;
    for (double z : x) m += z; m /= n;
    for (double z : x) v += ( z - m ) * ( z - m ); v = std::sqrt( v / n );
    for (double & z : x) z = ( z - m ) / v;
    return x;
  }

  struct event_t2 { int start , len; };

  struct sim_t {
    std::vector<std::vector<double> > X;
    std::vector<event_t2> ev;
  };

  struct spec_t {
    int n = 14400;
    bool narrowband = true;     // continuous narrowband activity (A) with lagged copy in B
    double ampmod = 0;          // depth of slow (90 min) amplitude modulation of the background
    int nev = 0;                // number of planted events
    double amp = 4;             // event amplitude (background SD units)
    bool warp = true;           // variable event duration (0.7-1.4 x 20 s) and amplitude (0.6-1.4)
    double gain[4] = { 1 , 1 , 1 , 1 };    // per-feature gain (cross-recording)
    double offset[4] = { 0 , 0 , 0 , 0 };
    double noise = 1;           // background level multiplier
  };

  // Features: A (EEG-like envelope: narrowband + chirped bursts),
  // B (autonomic-like: AR(1) + lagged response bump),
  // C (respiratory-like: AR(1) + dip during the event), D (pure AR(1) noise)
  sim_t simulate( const spec_t & sp , uint64_t seed )
  {
    std::mt19937_64 r( seed );
    const int n = sp.n;
    sim_t s;
    std::vector<double> nb = sp.narrowband ? ar2( n , 30 , 0.97 , r ) : std::vector<double>( n , 0 );
    std::vector<double> A = ar1( n , 0.7 , r ) , B = ar1( n , 0.9 , r ) , C = ar1( n , 0.8 , r ) , D = ar1( n , 0.8 , r );
    for (int i=0; i<n; i++)
      {
	const double mod = 1 + sp.ampmod * std::sin( 2 * M_PI * i / 5400.0 );
	A[i] = sp.noise * mod * ( 0.6 * A[i] + 0.8 * nb[i] );
	// B carries a lagged copy of the narrowband process (continuous coupling)
	B[i] = sp.noise * mod * ( 0.7 * B[i] + ( i >= 5 ? 0.5 * nb[i-5] : 0 ) );
	C[i] = sp.noise * mod * C[i];
	D[i] = sp.noise * D[i];
      }

    // planted events, non-overlapping
    std::vector<char> used( n , 0 );
    int tries = 0;
    while ( (int)s.ev.size() < sp.nev && tries++ < 200000 )
      {
	const double w = sp.warp ? 0.7 + 0.7 * runif( r ) : 1.0;
	const int len = (int)std::lround( 20 * w );
	const int p = 60 + (int)rand_index( r , n - 120 - len );
	bool ok = true;
	for (int i=p-40; i<p+len+40; i++) if ( used[i] ) { ok = false; break; }
	if ( ! ok ) continue;
	for (int i=p; i<p+len; i++) used[i] = 1;
	const double a = sp.amp * ( sp.warp ? 0.6 + 0.8 * runif( r ) : 1.0 );
	// A: Hann-windowed chirp 0.05 -> 0.15 cycles/sample
	double ph = 0;
	for (int i=0; i<len; i++)
	  {
	    const double t = (double)i / ( len - 1 );
	    const double f = 0.05 + 0.10 * t;
	    ph += 2 * M_PI * f;
	    A[p+i] += a * 0.5 * ( 1 - std::cos( 2 * M_PI * t ) ) * ( 0.5 + 0.5 * std::sin( ph ) );
	  }
	// B: lagged bump (lag scales with duration, +/- 2 s jitter)
	const int lag = (int)std::lround( 0.5 * len + ( runif( r ) * 4 - 2 ) );
	for (int i=-8; i<=8; i++)
	  if ( p + lag + i >= 0 && p + lag + i < n ) B[p+lag+i] += a * std::exp( -0.5 * i * i / 9.0 );
	// C: dip over the event
	for (int i=0; i<len; i++)
	  C[p+i] -= 0.6 * a * std::sin( M_PI * i / ( len - 1 ) );
	event_t2 e; e.start = p; e.len = len;
	s.ev.push_back( e );
      }
    std::sort( s.ev.begin() , s.ev.end() , []( const event_t2 & a , const event_t2 & b ) { return a.start < b.start; } );

    s.X = { A , B , C , D };
    for (int f=0; f<4; f++) for (double & v : s.X[f]) v = sp.gain[f] * v + sp.offset[f];
    return s;
  }

  series_t to_series( const sim_t & s )
  {
    series_t x;
    x.names = { "A" , "B" , "C" , "D" };
    x.X = s.X;
    block_t b; b.start = 0; b.len = s.X[0].size(); b.stratum = 0;
    x.blocks.push_back( b );
    return x;
  }

  // split a single block into pieces of ~len samples (nonstationary nulls)
  void split_blocks( series_t & s , int len )
  {
    if ( len <= 0 ) return;
    std::vector<block_t> nb;
    for (const block_t & b : s.blocks)
      {
	const int k = std::max( 1 , (int)std::lround( (double)b.len / len ) );
	for (int i=0; i<k; i++)
	  {
	    block_t x = b;
	    x.start = b.start + (size_t)( (long)b.len * i / k );
	    x.len = (int)( (long)b.len * ( i + 1 ) / k - (long)b.len * i / k );
	    nb.push_back( x );
	  }
      }
    s.blocks = nb;
  }

  struct perf_t { double prec , rec; int n; };

  // precision: fraction of occurrences overlapping a planted event by >= half the shorter;
  // recall: fraction of planted events hit
  perf_t perf( const motif_result_t & r , const series_t & s , const std::vector<event_t2> & ev )
  {
    windows_t W = make_windows( s , r.def.q.m , 1 );
    perf_t p; p.n = r.occ.size(); p.prec = 0; p.rec = 0;
    std::vector<char> hit( ev.size() , 0 );
    int good = 0;
    for (const event_t & e : r.occ)
      {
	const int a = W.start[ e.win ] , b = a + r.def.q.m;
	bool g = false;
	for (size_t k=0; k<ev.size(); k++)
	  {
	    const int ov = std::min( b , ev[k].start + ev[k].len ) - std::max( a , ev[k].start );
	    if ( 2 * ov >= std::min( r.def.q.m , ev[k].len ) ) { g = true; hit[k] = 1; }
	  }
	good += g;
      }
    p.prec = p.n ? (double)good / p.n : 0;
    int h = 0; for (char c : hit) h += c;
    p.rec = ev.empty() ? 0 : (double)h / ev.size();
    return p;
  }

  void normalize( series_t & s , norm_t * out = NULL )
  {
    norm_t nm = fit_norm( s , NORM_ROBUST , std::vector<bool>( s.nf() , false ) );
    apply_norm( s , nm );
    if ( out ) *out = nm;
  }

  double now()
  {
    return std::chrono::duration<double>( std::chrono::steady_clock::now().time_since_epoch() ).count();
  }

  score_t g_score = SCORE_KL;

  options_t base_opt()
  {
    options_t o;
    o.score = g_score;
    o.m = 20; o.ncand = 200; o.nreps = 8; o.min_occ = 15; o.top = 5; o.seed = 1;
    return o;
  }

  // ---------------------------------------------------------------------------

  void exp_nulls()
  {
    printf( "\n=== E1: null model x ranking statistic (m=20, cands=200, nreps=8) ===\n" );
    printf( "scenarios: EVENTS = narrowband background + 60 warped/chirped events w/ lagged B, dip C\n"
	    "           BG     = same background, no events (any discovery is a false positive)\n"
	    "           AM-BG  = background with 50%% slow amplitude modulation, no events\n" );
    printf( "%-7s %-7s %-8s | %5s %5s %5s %6s %7s | %s\n" , "scen" , "null" , "score" , "npass" , "prec1" , "rec1" , "fold1" , "score1" , "top-5 precision" );

    struct sc_t { const char * name; spec_t sp; };
    std::vector<sc_t> scen;
    { spec_t s; s.nev = 60; scen.push_back( { "EVENTS" , s } ); }
    { spec_t s; s.nev = 0; scen.push_back( { "BG" , s } ); }
    { spec_t s; s.nev = 0; s.ampmod = 0.5; scen.push_back( { "AM-BG" , s } ); }

    for (auto & sc : scen)
      {
	sim_t sim = simulate( sc.sp , 11 );
	series_t s = to_series( sim );
	normalize( s );
	for (null_method_t nl : { NULL_IAAFT , NULL_MPHASE , NULL_PHASE , NULL_SHIFT })
	  for (score_t scr : { SCORE_KL , SCORE_CDF , SCORE_EXCESS , SCORE_LOGFOLD , SCORE_SOFT })
	    {
	      options_t o = base_opt(); o.null = nl; o.score = scr;
	      run_stats_t rs;
	      auto res = discover( s , o , &rs );
	      perf_t p1 = res.empty() ? perf_t{0,0,0} : perf( res[0] , s , sim.ev );
	      printf( "%-7s %-7s %-8s | %5d %5.2f %5.2f %6.2f %7.3g |" , sc.name , null_label( nl ).c_str() , score_label( scr ).c_str() ,
		      rs.npass , p1.prec , p1.rec , res.empty() ? 0 : res[0].st.fold , res.empty() ? 0 : res[0].score );
	      for (auto & r : res) printf( " %.2f" , perf( r , s , sim.ev ).prec );
	      printf( "\n" );
	    }
      }
  }

  void exp_seeds()
  {
    printf( "\n=== E2: seed stability (EVENTS, iaaft, %s; 6 seeds) ===\n" , score_label( g_score ).c_str() );
    spec_t sp; sp.nev = 60;
    sim_t sim = simulate( sp , 11 );
    series_t s = to_series( sim );
    normalize( s );
    std::vector<std::vector<int> > tops;
    for (uint64_t sd : { 1 , 2 , 3 , 4 , 5 , 6 })
      {
	options_t o = base_opt(); o.seed = sd;
	auto res = discover( s , o );
	windows_t W = make_windows( s , 20 , 1 );
	std::vector<int> st;
	for (auto & e : res[0].occ) st.push_back( W.start[ e.win ] );
	std::sort( st.begin() , st.end() );
	tops.push_back( st );
	perf_t p = perf( res[0] , s , sim.ev );
	printf( "seed=%d  top1: N=%d prec=%.2f rec=%.2f fold=%.2f radius=%.3f  | n motifs=%d, mean top-5 prec=%.2f\n" ,
		(int)sd , p.n , p.prec , p.rec , res[0].st.fold , res[0].def.radius , (int)res.size() ,
		[&]{ double a=0; for (auto & r : res) a += perf( r , s , sim.ev ).prec; return a / res.size(); }() );
      }
    // pairwise agreement of top-1 occurrence sets (fraction of smaller set within 10 s)
    double mn = 1 , mean = 0; int np = 0;
    for (size_t i=0; i<tops.size(); i++)
      for (size_t j=i+1; j<tops.size(); j++)
	{
	  const auto & a = tops[i].size() <= tops[j].size() ? tops[i] : tops[j];
	  const auto & b = tops[i].size() <= tops[j].size() ? tops[j] : tops[i];
	  int h = 0;
	  for (int x : a) for (int y : b) if ( std::abs( x - y ) <= 10 ) { ++h; break; }
	  const double f = a.empty() ? 0 : (double)h / a.size();
	  mn = std::min( mn , f ); mean += f; ++np;
	}
    printf( "top-1 occurrence-set agreement across seeds: mean=%.2f min=%.2f\n" , mean / np , mn );
  }

  void exp_sens()
  {
    printf( "\n=== E3: sensitivity (EVENTS vs BG; iaaft, %s) ===\n" , score_label( g_score ).c_str() );
    spec_t sp; sp.nev = 60;
    sim_t sim = simulate( sp , 11 );
    series_t s = to_series( sim ); normalize( s );
    spec_t sb; sb.nev = 0;
    sim_t bg = simulate( sb , 12 );
    series_t b = to_series( bg ); normalize( b );

    auto row = [&]( const char * lab , options_t o ) {
      double t0 = now();
      auto r1 = discover( s , o );
      double t1 = now();
      auto r0 = discover( b , o );
      perf_t p = r1.empty() ? perf_t{0,0,0} : perf( r1[0] , s , sim.ev );
      printf( "%-14s | EVENTS: n=%d prec1=%.2f rec1=%.2f fold1=%.2f kl1=%.4f (%.1fs) | BG: n=%d max-fold=%.2f max-kl=%.4f\n" ,
	      lab , (int)r1.size() , p.prec , p.rec , r1.empty() ? 0 : r1[0].st.fold , r1.empty() ? 0 : r1[0].st.kl , t1 - t0 ,
	      (int)r0.size() ,
	      [&]{ double m=0; for (auto & r : r0) m = std::max( m , r.st.fold ); return m; }() ,
	      r0.empty() ? 0 : r0[0].st.kl );
    };
    char buf[64];
    for (int c : { 50 , 100 , 200 , 500 }) { options_t o = base_opt(); o.ncand = c; snprintf( buf , 64 , "cands=%d" , c ); row( buf , o ); }
    for (int r : { 2 , 4 , 8 , 20 }) { options_t o = base_opt(); o.nreps = r; snprintf( buf , 64 , "nreps=%d" , r ); row( buf , o ); }
    for (double pm : { 0.02 , 0.05 , 0.1 , 0.25 }) { options_t o = base_opt(); o.pmax = pm; snprintf( buf , 64 , "pmax=%.2f" , pm ); row( buf , o ); }
    for (int mo : { 5 , 15 , 40 }) { options_t o = base_opt(); o.min_occ = mo; snprintf( buf , 64 , "min-occ=%d" , mo ); row( buf , o ); }
    for (double mf : { 1.0 , 2.0 , 3.0 }) { options_t o = base_opt(); o.min_fold = mf; snprintf( buf , 64 , "min-fold=%.0f" , mf ); row( buf , o ); }
    for (int m : { 10 , 20 , 40 }) { options_t o = base_opt(); o.m = m; snprintf( buf , 64 , "m=%d" , m ); row( buf , o ); }
  }

  void exp_block()
  {
    printf( "\n=== E4: nonstationary amplitude (AM 0.7) -- whole-record vs block-wise nulls (iaaft, %s) ===\n" , score_label( g_score ).c_str() );
    for (int nev : { 0 , 60 })
      {
	spec_t sp; sp.nev = nev; sp.ampmod = 0.7;
	sim_t sim = simulate( sp , 13 );
	for (int bl : { 0 , 3600 , 900 , 300 })
	  {
	    series_t s = to_series( sim ); normalize( s ); split_blocks( s , bl );
	    options_t o = base_opt();
	    auto r = discover( s , o );
	    perf_t p = r.empty() ? perf_t{0,0,0} : perf( r[0] , s , sim.ev );
	    double mf = 0; for (auto & x : r) mf = std::max( mf , x.st.fold );
	    printf( "%s block-sec=%-5d | n=%d top1 prec=%.2f rec=%.2f fold=%.2f kl=%.4f | max fold=%.2f | top-5 prec/fold:" ,
		    nev ? "EVENTS" : "AM-BG " , bl , (int)r.size() , p.prec , p.rec , r.empty() ? 0 : r[0].st.fold , r.empty() ? 0 : r[0].st.kl , mf );
	    for (auto & x : r) printf( " %.2f/%.1f" , perf( x , s , sim.ev ).prec , x.st.fold );
	    printf( "\n" );
	  }
      }
  }

  void exp_transfer()
  {
    printf( "\n=== E5: transfer -- discover in A, apply unchanged to B (iaaft, nreps=8) ===\n" );
    printf( "B differs in per-feature gain/offset (x1.8/x0.6/x1.3/x1, offsets), 30%% more background, 40 events (A: 60)\n" );
    spec_t sa; sa.nev = 60;
    sim_t A = simulate( sa , 21 );
    spec_t sbv; sbv.nev = 40; sbv.noise = 1.3;
    sbv.gain[0] = 1.8; sbv.gain[1] = 0.6; sbv.gain[2] = 1.3; sbv.offset[0] = 5; sbv.offset[2] = -2;
    sim_t B = simulate( sbv , 22 );
    spec_t sbn = sbv; sbn.nev = 0;
    sim_t B0 = simulate( sbn , 23 );

    series_t a = to_series( A ); norm_t na; normalize( a , &na );
    options_t o = base_opt();
    auto res = discover( a , o );
    printf( "discovery in A: %d motifs; top1 prec=%.2f rec=%.2f fold=%.2f\n" , (int)res.size() ,
	    perf( res[0] , a , A.ev ).prec , perf( res[0] , a , A.ev ).rec , res[0].st.fold );

    std::vector<motif_def_t> defs;
    for (auto & r : res) defs.push_back( r.def );

    for (int mode=0; mode<2; mode++)
      for (int tgt=0; tgt<2; tgt++)
	{
	  const sim_t & T = tgt == 0 ? B : B0;
	  series_t b = to_series( T );
	  if ( mode == 0 ) apply_norm( b , na );   // A's normalization (fixed)
	  else normalize( b );                      // refit on B
	  auto ap = apply( b , defs , o );
	  printf( "%-14s -> %-8s |" , mode == 0 ? "norm from A" : "renorm on B" , tgt == 0 ? "B" : "B(no ev)" );
	  for (size_t k=0; k<ap.size() && k<3; k++)
	    {
	      perf_t p = perf( ap[k] , b , T.ev );
	      printf( "  M%d: N=%d EXP=%.1f fold=%.2f prec=%.2f rec=%.2f" , (int)k+1 , p.n , ap[k].st.ev_null_mean , ap[k].st.fold , p.prec , p.rec );
	    }
	  printf( "\n" );
	}
    // self-application to A as reference
    auto aa = apply( a , defs , o );
    perf_t p = perf( aa[0] , a , A.ev );
    printf( "reference: apply to A itself: M1 N=%d fold=%.2f prec=%.2f rec=%.2f\n" , p.n , aa[0].st.fold , p.prec , p.rec );
  }

  // ---------------------------------------------------------------------------
  // E6: empirical calibration on a real recording. Reads a Luna MATRIX export
  // (columns: ID E S SP T <annotation 0/1 columns...> <features...>); a sample
  // is valid if all annotation columns are 0 and features are finite (and >0
  // where logged). Runs the identical discovery on the observed series and on
  // K IAAFT surrogates of it ("discovery under the null"), so the observed
  // scores can be read against the distribution of best-of-selection scores
  // when no motif structure beyond the null's exists.

  // Load a Luna MATRIX export (ID E S SP T <nann annotation 0/1 columns> <features>)
  // as a block-structured, log/robust-normalized series.  Valid samples: all
  // annotation columns 0, features finite (and > 0 where logged); blocks =
  // valid runs split every `block` samples, keeping blocks >= 150 samples.
  bool load_matrix( const std::string & fn , int nann , const std::string & logspec , int block , series_t & s )
  {
    FILE * fp = fopen( fn.c_str() , "r" );
    if ( ! fp ) { printf( "cannot open %s\n" , fn.c_str() ); return false; }
    char * line = NULL; size_t cap = 0;
    std::vector<std::string> hdr;
    if ( getline( &line , &cap , fp ) > 0 )
      {
	std::string h( line ); std::string tok;
	for (char c : h) { if ( c == '\t' || c == '\n' ) { hdr.push_back( tok ); tok.clear(); } else tok += c; }
	if ( ! tok.empty() ) hdr.push_back( tok );
      }
    const int f0 = 5 + nann , nf = (int)hdr.size() - f0;
    std::vector<std::vector<double> > X( nf );
    std::vector<char> valid;
    while ( getline( &line , &cap , fp ) > 0 )
      {
	std::vector<double> v; char * p = line; int col = 0; bool ok = true;
	while ( *p && *p != '\n' )
	  {
	    char * q = p; while ( *q && *q != '\t' && *q != '\n' ) ++q;
	    if ( col >= 5 ) { double z = strtod( p , NULL ); if ( col < f0 ) { if ( z != 0 ) ok = false; } else v.push_back( z ); }
	    ++col; p = ( *q == '\t' ) ? q + 1 : q;
	  }
	for (int f=0; f<nf; f++) { const double z = f < (int)v.size() ? v[f] : NAN; if ( ! std::isfinite( z ) ) ok = false; X[f].push_back( z ); }
	valid.push_back( ok );
      }
    fclose( fp ); free( line );

    std::vector<bool> logx( nf , false );
    for (int f=0; f<nf; f++) if ( logspec.find( "," + hdr[f0+f] + "," ) != std::string::npos ) logx[f] = true;
    const int n = valid.size();
    for (int i=0; i<n; i++) for (int f=0; f<nf; f++) if ( logx[f] && X[f][i] <= 0 ) valid[i] = 0;

    // compact valid samples, blocks = valid runs split every `block` samples
    s = series_t();
    for (int f=0; f<nf; f++) s.names.push_back( hdr[f0+f] );
    s.X.assign( nf , std::vector<double>() );
    int i = 0;
    while ( i < n )
      {
	if ( ! valid[i] ) { ++i; continue; }
	int j = i; while ( j < n && valid[j] ) ++j;
	const size_t base = s.X[0].size();
	for (int k=i; k<j; k++) for (int f=0; f<nf; f++) s.X[f].push_back( X[f][k] );
	block_t b; b.start = base; b.len = j - i; b.stratum = 0;
	s.blocks.push_back( b );
	i = j;
      }
    if ( block > 0 ) split_blocks( s , block );
    std::vector<block_t> keep;
    for (auto & b : s.blocks) if ( b.len >= 150 ) keep.push_back( b );
    s.blocks = keep;
    norm_t nm = fit_norm( s , NORM_ROBUST , logx );
    apply_norm( s , nm );
    return true;
  }

  void exp_calib( const std::string & fn , int nann , const std::string & logspec , int K , int block , int minblk )
  {
    series_t s;
    if ( ! load_matrix( fn , nann , logspec , block , s ) ) return;
    const int nf = s.nf();
    long nv = 0; for (auto & b : s.blocks) nv += b.len;
    printf( "\n=== E6: calibration on %s: %d features, %ld valid samples, %d blocks, %s, K=%d null-discoveries ===\n" ,
	    fn.c_str() , nf , nv , (int)s.blocks.size() , score_label( g_score ).c_str() , K );

    options_t o; o.ncand = 300; o.nreps = 10; o.min_occ = 20; o.min_blocks = minblk; o.top = 5; o.score = g_score; o.seed = 7;
    const std::vector<int> ms = { 15 , 30 , 60 , 120 };

    auto summarize = [&]( const std::vector<motif_result_t> & r , std::vector<std::vector<double> > & best_score ,
			  std::vector<std::vector<double> > & best_fold ) {
      best_score.assign( ms.size() , std::vector<double>() ); best_fold.assign( ms.size() , std::vector<double>() );
      for (auto & x : r)
	for (size_t d=0; d<ms.size(); d++)
	  if ( x.def.q.m == ms[d] ) { best_score[d].push_back( x.score ); best_fold[d].push_back( x.st.fold ); }
    };

    std::vector<std::vector<double> > os , of;
    auto ro = discover( s , o , ms );
    summarize( ro , os , of );

    std::vector<std::vector<double> > ns_top( ms.size() ) , nf_top( ms.size() ) , ns_all( ms.size() );
    for (int k=0; k<K; k++)
      {
	std::mt19937_64 r( 1000 + k );
	series_t sur; make_surrogate( s , sur , NULL_IAAFT , r );
	options_t ok = o; ok.seed = 100 + k;
	auto rn = discover( sur , ok , ms );
	std::vector<std::vector<double> > a , b;
	summarize( rn , a , b );
	for (size_t d=0; d<ms.size(); d++)
	  {
	    if ( ! a[d].empty() ) { ns_top[d].push_back( *std::max_element( a[d].begin() , a[d].end() ) ); nf_top[d].push_back( *std::max_element( b[d].begin() , b[d].end() ) ); }
	    for (double z : a[d]) ns_all[d].push_back( z );
	  }
      }

    for (size_t d=0; d<ms.size(); d++)
      {
	std::vector<double> t = ns_top[d]; std::sort( t.begin() , t.end() );
	std::vector<double> ft = nf_top[d]; std::sort( ft.begin() , ft.end() );
	printf( "dur=%-4d observed scores:" , ms[d] );
	for (double z : os[d]) printf( " %6.3f" , z );
	printf( "  (folds:" ); for (double z : of[d]) printf( " %.2f" , z ); printf( ")\n" );
	printf( "          null-discovery max score: min=%.3f median=%.3f max=%.3f | max fold: median=%.2f max=%.2f\n" ,
		t.empty() ? 0 : t.front() , t.empty() ? 0 : t[t.size()/2] , t.empty() ? 0 : t.back() ,
		ft.empty() ? 0 : ft[ft.size()/2] , ft.empty() ? 0 : ft.back() );
	int nab = 0; for (double z : os[d]) nab += ! t.empty() && z > t.back();
	printf( "          observed motifs exceeding every null-discovery maximum: %d of %d\n" , nab , (int)os[d].size() );
      }
  }

  // ---------------------------------------------------------------------------
  // E7: multivariate IAAFT -- accuracy, convergence, diversity, higher-order bias
  //
  // Variants (see iaaft_param_t):
  //   cur20    : MOTIF default (weighted alpha, common-phase init, 19 Fourier steps, remap last)
  //   cur-conv : as cur20, stop when discrepancy no longer decreases (cap 1000)
  //   eq20-conv: unweighted alpha (eq. 20), common-phase init, converge
  //   tisean   : unweighted alpha, independent shuffles, converge, remap stage (TISEAN default)
  //   tisean-S : as tisean, Fourier stage returned (TISEAN -S)
  //   mphase   : reference: common-phase Fourier surrogate (exact spectra, Gaussianized)

  struct ivar_t { std::string name; null_method_t nl; iaaft_param_t ip; };

  std::vector<ivar_t> iaaft_variants()
  {
    std::vector<ivar_t> v;
    { ivar_t x; x.name = "cur20"; x.nl = NULL_IAAFT; v.push_back( x ); }
    { ivar_t x; x.name = "cur-conv"; x.nl = NULL_IAAFT; x.ip.converge = true; x.ip.max_iter = 1000; v.push_back( x ); }
    { ivar_t x; x.name = "eq20-conv"; x.nl = NULL_IAAFT; x.ip.converge = true; x.ip.max_iter = 1000; x.ip.weighted = false; v.push_back( x ); }
    { ivar_t x; x.name = "tisean"; x.nl = NULL_IAAFT; x.ip = iaaft_param_t::tisean(); v.push_back( x ); }
    { ivar_t x; x.name = "tisean-S"; x.nl = NULL_IAAFT; x.ip = iaaft_param_t::tisean(); x.ip.exact_spectrum = true; v.push_back( x ); }
    { ivar_t x; x.name = "mphase"; x.nl = NULL_MPHASE; v.push_back( x ); }
    return v;
  }

  // per-block DFTs, bins 0..n/2
  typedef std::vector<std::complex<double> > cvec_t;
  std::vector<std::vector<cvec_t> > block_dft( const series_t & s )
  {
    std::vector<std::vector<cvec_t> > out( s.blocks.size() , std::vector<cvec_t>( s.nf() ) );
    for (size_t b=0; b<s.blocks.size(); b++)
      {
	const int n = s.blocks[b].len;
	double * x = (double*)fftw_malloc( sizeof(double) * n );
	fftw_complex * X = (fftw_complex*)fftw_malloc( sizeof(fftw_complex) * ( n/2 + 1 ) );
	fftw_plan pl = fftw_plan_dft_r2c_1d( n , x , X , FFTW_ESTIMATE );
	for (int f=0; f<s.nf(); f++)
	  {
	    for (int i=0; i<n; i++) x[i] = s.X[f][ s.blocks[b].start + i ];
	    fftw_execute( pl );
	    out[b][f].resize( n/2 + 1 );
	    for (int k=0; k<=n/2; k++) out[b][f][k] = std::complex<double>( X[k][0] , X[k][1] );
	  }
	fftw_destroy_plan( pl ); fftw_free( x ); fftw_free( X );
      }
    return out;
  }

  // within-block lagged correlation of features a,b (b shifted by lag)
  double lag_corr( const series_t & s , int a , int b , int lag )
  {
    double sx=0,sy=0,sxx=0,syy=0,sxy=0; long n=0;
    for (const block_t & bl : s.blocks)
      for (int i=0; i<bl.len; i++)
	{
	  const int j = i + lag;
	  if ( j < 0 || j >= bl.len ) continue;
	  const double x = s.X[a][bl.start+i] , y = s.X[b][bl.start+j];
	  sx+=x; sy+=y; sxx+=x*x; syy+=y*y; sxy+=x*y; ++n;
	}
    if ( n < 3 ) return 0;
    const double cx = sxx - sx*sx/n , cy = syy - sy*sy/n;
    return cx > 0 && cy > 0 ? ( sxy - sx*sy/n ) / std::sqrt( cx * cy ) : 0;
  }

  // higher-order statistics on per-feature z-scores (within valid blocks):
  // cross-bicorrelation B_ab(tau) = E[ z_a(t)^2 z_b(t+tau) ], time asymmetry
  // A_a(tau) = E[ (z_a(t+tau) - z_a(t))^3 ]
  struct hos_t { std::vector<double> bic , tasym; };
  hos_t higher_order( const series_t & s , const std::vector<std::pair<int,int> > & pairs )
  {
    const int nf = s.nf();
    std::vector<double> mu( nf , 0 ) , sd( nf , 0 ); long n = 0;
    for (const block_t & bl : s.blocks) n += bl.len;
    for (int f=0; f<nf; f++)
      {
	double a=0,q=0;
	for (const block_t & bl : s.blocks) for (int i=0; i<bl.len; i++) { const double v = s.X[f][bl.start+i]; a+=v; q+=v*v; }
	mu[f] = a/n; sd[f] = std::sqrt( std::max( 1e-300 , q/n - mu[f]*mu[f] ) );
      }
    auto z = [&]( int f , size_t i ) { return ( s.X[f][i] - mu[f] ) / sd[f]; };
    hos_t h;
    for (auto & pr : pairs)
      for (int tau : { 0 , 5 , 20 })
	for (int dir=0; dir<2; dir++)
	  {
	    const int a = dir ? pr.second : pr.first , b = dir ? pr.first : pr.second;
	    double acc=0; long m=0;
	    for (const block_t & bl : s.blocks)
	      for (int i=0; i+tau<bl.len; i++) { const double za = z(a,bl.start+i); acc += za*za*z(b,bl.start+i+tau); ++m; }
	    h.bic.push_back( m ? acc/m : 0 );
	  }
    for (int f=0; f<nf; f++)
      for (int tau : { 1 , 5 })
	{
	  double acc=0; long m=0;
	  for (const block_t & bl : s.blocks)
	    for (int i=0; i+tau<bl.len; i++) { const double d = z(f,bl.start+i+tau) - z(f,bl.start+i); acc += d*d*d; ++m; }
	  h.tasym.push_back( m ? acc/m : 0 );
	}
    return h;
  }

  struct imet_t {
    double marg=0, aspec=0, aband=0, xspec=0, xphase=0, r0=0, r0max=0, xclag=0, coh=0, envr=0, sqr=0;
    double cobs=0, cseed=0, iters=0, dfin=0, d1=0, secs=0;
    int n=0;
    void add( const imet_t & o ) { marg+=o.marg; aspec+=o.aspec; aband+=o.aband; xspec+=o.xspec; xphase+=o.xphase; r0+=o.r0; r0max=std::max(r0max,o.r0max);
      xclag+=o.xclag; coh+=o.coh; envr+=o.envr; sqr+=o.sqr; cobs+=o.cobs; cseed+=o.cseed; iters+=o.iters; dfin+=o.dfin; d1+=o.d1; secs+=o.secs; ++n; }
  };

  double pearson( const std::vector<double> & a , const std::vector<double> & b , const series_t & s )
  {
    double sx=0,sy=0,sxx=0,syy=0,sxy=0; long n=0;
    for (const block_t & bl : s.blocks) for (int i=0; i<bl.len; i++)
      { const double x=a[bl.start+i], y=b[bl.start+i]; sx+=x; sy+=y; sxx+=x*x; syy+=y*y; sxy+=x*y; ++n; }
    const double cx = sxx - sx*sx/n , cy = syy - sy*sy/n;
    return cx > 0 && cy > 0 ? ( sxy - sx*sy/n ) / std::sqrt( cx*cy ) : 0;
  }

  // compare one surrogate (and a second, independent one for diversity) to the observed series
  imet_t compare_sur( const series_t & o , const std::vector<std::vector<cvec_t> > & O , const diag_t & Do ,
		      const series_t & s , const series_t & s2 , const std::vector<std::pair<int,int> > & pairs ,
		      const std::vector<std::pair<int,int> > & lpairs )
  {
    imet_t m;
    const int nf = o.nf();
    auto S = block_dft( s );
    // marginals: max |sorted difference| / SD, per feature, averaged
    for (int f=0; f<nf; f++)
      {
	double worst = 0 , sd = 0 , mu = 0; long nn = 0;
	for (const block_t & bl : o.blocks)
	  {
	    std::vector<double> a( o.X[f].begin()+bl.start , o.X[f].begin()+bl.start+bl.len ) , c( s.X[f].begin()+bl.start , s.X[f].begin()+bl.start+bl.len );
	    std::sort( a.begin() , a.end() ); std::sort( c.begin() , c.end() );
	    for (int i=0; i<bl.len; i++) { worst = std::max( worst , std::fabs( a[i]-c[i] ) ); mu += a[i]; sd += a[i]*a[i]; ++nn; }
	  }
	sd = std::sqrt( std::max( 1e-300 , sd/nn - (mu/nn)*(mu/nn) ) );
	m.marg += worst / sd / nf;
      }
    // auto-spectra
    double num=0, den=0, bsum=0; int bcount=0;
    for (size_t b=0; b<o.blocks.size(); b++)
      {
	const int kmax = ( o.blocks[b].len - 1 ) / 2;
	for (int f=0; f<nf; f++)
	  {
	    std::map<int,std::pair<double,double> > band;
	    for (int k=1; k<=kmax; k++)
	      {
		const double ao = std::abs( O[b][f][k] ) , as = std::abs( S[b][f][k] );
		num += (as-ao)*(as-ao); den += ao*ao;
		int j = 0; while ( ( 2 << j ) <= k ) ++j;
		band[j].first += as*as; band[j].second += ao*ao;
	      }
	    double worst = 0;
	    for (auto & bb : band) if ( bb.second.second > 0 && bb.second.first > 0 ) worst = std::max( worst , std::fabs( std::log10( bb.second.first / bb.second.second ) ) );
	    bsum += worst; ++bcount;
	  }
      }
    m.aspec = std::sqrt( num / den ); m.aband = bsum / bcount;
    // cross-spectra and relative phases
    num=0; den=0; double pw=0, pe=0;
    for (size_t b=0; b<o.blocks.size(); b++)
      {
	const int kmax = ( o.blocks[b].len - 1 ) / 2;
	for (auto & pr : pairs)
	  for (int k=1; k<=kmax; k++)
	    {
	      const std::complex<double> co = O[b][pr.first][k] * std::conj( O[b][pr.second][k] );
	      const std::complex<double> cs = S[b][pr.first][k] * std::conj( S[b][pr.second][k] );
	      num += std::norm( cs - co ); den += std::norm( co );
	      const double w = std::abs( co );
	      double d = std::arg( cs ) - std::arg( co );
	      while ( d > M_PI ) d -= 2*M_PI; while ( d < -M_PI ) d += 2*M_PI;
	      pw += w; pe += w * std::fabs( d );
	    }
      }
    m.xspec = std::sqrt( num / den ); m.xphase = pe / pw;
    // zero-lag and lagged correlations
    for (auto & pr : pairs)
      {
	const double e = std::fabs( lag_corr( s , pr.first , pr.second , 0 ) - lag_corr( o , pr.first , pr.second , 0 ) );
	m.r0 += e / pairs.size(); m.r0max = std::max( m.r0max , e );
      }
    for (auto & pr : lpairs)
      {
	double worst = 0;
	for (int lag : { -60 , -30 , -10 , -5 , -2 , -1 , 1 , 2 , 5 , 10 , 30 , 60 })
	  worst = std::max( worst , std::fabs( lag_corr( s , pr.first , pr.second , lag ) - lag_corr( o , pr.first , pr.second , lag ) ) );
	m.xclag += worst / lpairs.size();
      }
    // coherence, envelope and squared-deviation couplings (describe)
    diag_t Ds = describe( s , 60 , 256 , 30 );
    int np = 0;
    for (int a=0; a<nf; a++) for (int c=a+1; c<nf; c++)
      {
	const diag_pair_t & po = Do.p[a][c] , & ps = Ds.p[a][c];
	double ce = 0; for (size_t k=0; k<po.coh.size(); k++) ce += std::fabs( ps.coh[k] - po.coh[k] ) / po.coh.size();
	m.coh += ce; m.envr += ps.env_r - po.env_r; m.sqr += ps.sq_r - po.sq_r; ++np;
      }
    if ( np ) { m.coh /= np; m.envr /= np; m.sqr /= np; }
    // diversity
    for (int f=0; f<nf; f++) { m.cobs += std::fabs( pearson( s.X[f] , o.X[f] , o ) ) / nf; m.cseed += std::fabs( pearson( s.X[f] , s2.X[f] , o ) ) / nf; }
    return m;
  }

  void iaaft_report( const series_t & o , int R , const char * label )
  {
    const int nf = o.nf();
    std::vector<std::pair<int,int> > pairs , lpairs;
    for (int a=0; a<nf; a++) for (int c=a+1; c<nf; c++) pairs.push_back( std::make_pair( a , c ) );
    for (int a=0; a+1<nf && (int)lpairs.size() < 40; a++) lpairs.push_back( std::make_pair( a , a+1 ) );
    for (int a=0; a+4<nf && (int)lpairs.size() < 60; a+=2) lpairs.push_back( std::make_pair( a , a+4 ) );
    if ( nf == 2 ) lpairs = pairs;
    auto O = block_dft( o );
    diag_t Do = describe( o , 60 , 256 , 30 );
    double mr = 0; int npr = 0;
    for (auto & pr : pairs) { mr += std::fabs( lag_corr( o , pr.first , pr.second , 0 ) ); ++npr; }
    long nv = 0; for (auto & b : o.blocks) nv += b.len;
    printf( "\n-- %s: %d features, %ld samples, %d blocks, mean |r0| obs = %.3f, R=%d surrogates per variant\n" ,
	    label , nf , nv , (int)o.blocks.size() , mr / npr , R );
    printf( "%-10s %6s %6s %6s %6s %6s %6s %6s %6s %6s %7s %7s %5s %5s %7s %7s %7s %6s\n" ,
	    "variant" , "marg" , "aspec" , "aband" , "xspec" , "xphase" , "r0" , "r0max" , "xclag" , "coh" , "dENV_R" , "dSQ_R" ,
	    "|cO|" , "|cS|" , "iters" , "d1" , "dfinal" , "sec" );
    for (auto & v : iaaft_variants())
      {
	imet_t acc;
	for (int r=0; r<R; r++)
	  {
	    std::mt19937_64 g1( 5000 + 2*r ) , g2( 5001 + 2*r );
	    series_t s1 , s2; iaaft_trace_t tr;
	    const double t0 = now();
	    make_surrogate( o , s1 , v.nl , g1 , v.ip , &tr );
	    const double t1 = now();
	    make_surrogate( o , s2 , v.nl , g2 , v.ip );
	    imet_t m = compare_sur( o , O , Do , s1 , s2 , pairs , lpairs );
	    m.secs = t1 - t0;
	    double it=0, df=0, d1=0; int nb=0;
	    for (auto & d : tr.disc) if ( ! d.empty() ) { it += d.size(); df += d.back(); d1 += d.front(); ++nb; }
	    if ( nb ) { m.iters = it/nb; m.dfin = df/nb; m.d1 = d1/nb; }
	    acc.add( m );
	  }
	const double k = 1.0 / acc.n;
	printf( "%-10s %6.3f %6.3f %6.3f %6.3f %6.3f %6.3f %6.3f %6.3f %6.3f %+7.3f %+7.3f %5.3f %5.3f %7.1f %7.4f %7.4f %6.2f\n" ,
		v.name.c_str() , acc.marg*k , acc.aspec*k , acc.aband*k , acc.xspec*k , acc.xphase*k , acc.r0*k , acc.r0max ,
		acc.xclag*k , acc.coh*k , acc.envr*k , acc.sqr*k , acc.cobs*k , acc.cseed*k , acc.iters*k , acc.d1*k , acc.dfin*k , acc.secs*k );
      }
  }

  // synthetic, highly correlated "spectral envelopes": M features loading on
  // two latent AR processes (slow phi=.98; fast phi=.8 with feature-specific
  // lag 0-2 s) plus idiosyncratic AR(1); common share rho^2
  series_t corr_envelopes( int M , int n , int blk , double rho , bool expo , uint64_t seed )
  {
    std::mt19937_64 r( seed );
    std::vector<double> L1 = ar1( n + 8 , 0.98 , r ) , L2 = ar1( n + 8 , 0.8 , r );
    series_t s;
    s.X.assign( M , std::vector<double>( n ) );
    for (int f=0; f<M; f++)
      {
	const double th = M > 1 ? 0.5 * M_PI * f / ( M - 1 ) * 0.6 : 0;
	const int lag = f % 3;
	std::vector<double> e = ar1( n , 0.7 , r );
	for (int i=0; i<n; i++)
	  {
	    const double g = rho * ( std::cos( th ) * L1[i+8] + std::sin( th ) * L2[i+8-lag] ) + std::sqrt( 1 - rho*rho ) * e[i];
	    s.X[f][i] = expo ? std::exp( 0.8 * g ) : g;
	  }
	s.names.push_back( "F" + std::to_string( f ) );
      }
    for (int st=0; st+blk<=n; st+=blk) { block_t b; b.start = st; b.len = blk; b.stratum = 0; s.blocks.push_back( b ); }
    return s;
  }

  void exp_iaaft( const std::vector<std::string> & mats , int nann , const std::string & logspec )
  {
    printf( "\n=== E7: multivariate IAAFT -- accuracy / convergence / diversity ===\n" );
    printf( "marg: max|sorted diff|/SD; aspec: rel. rms Fourier-amplitude error; aband: mean max |log10 octave power ratio|;\n"
	    "xspec: rel. rms complex cross-spectrum error; xphase: amplitude-weighted |rel.-phase error| (rad);\n"
	    "r0/r0max: mean/max |r0 sur - r0 obs|; xclag: mean over pairs of max |xc(lag) err|, lags 1..60 s;\n"
	    "coh: mean |coherence err| (octave bands); dENV_R/dSQ_R: mean sur - obs; |cO|: |corr(sur,obs)|; |cS|: |corr(sur,sur')|;\n"
	    "iters: Fourier steps per block; d1/dfinal: discrepancy after first/last step (SD units)\n" );

    for (int M : { 2 , 8 , 32 })
      for (int blk : { 300 , 3600 })
	{
	  series_t s = corr_envelopes( M , 3600 , blk , 0.95 , true , 77 + M );
	  norm_t nm = fit_norm( s , NORM_ROBUST , std::vector<bool>( M , true ) );
	  apply_norm( s , nm );
	  char lab[128]; snprintf( lab , 128 , "synthetic log-envelopes M=%d rho=0.95, block=%d" , M , blk );
	  iaaft_report( s , 4 , lab );
	  if ( M == 32 && blk == 300 )
	    {
	      series_t sr = corr_envelopes( M , 3600 , blk , 0.95 , true , 77 + M );
	      norm_t nr = fit_norm( sr , NORM_ROBUST , std::vector<bool>( M , false ) );
	      apply_norm( sr , nr );
	      snprintf( lab , 128 , "synthetic RAW (skewed, no log) envelopes M=%d rho=0.95, block=%d" , M , blk );
	      iaaft_report( sr , 4 , lab );
	    }
	}

    for (const std::string & fn : mats)
      {
	series_t s;
	if ( ! load_matrix( fn , nann , logspec , 300 , s ) ) continue;
	iaaft_report( s , 3 , fn.c_str() );
      }
  }

  // E8: higher-order bias on data for which the IAAFT null is exactly true
  // (monotone transform of a linear Gaussian multivariate process): any
  // systematic difference between surrogate and observed higher-order
  // statistics is an artefact of the algorithm.
  void exp_iaaft_hos()
  {
    printf( "\n=== E8: higher-order statistics, null-true data (exp of linear Gaussian, rho=0.95), 10 datasets x 4 surrogates ===\n" );
    printf( "B: cross-bicorrelation E[z_a^2 z_b(t+tau)], tau 0/5/20 s; A: time asymmetry E[(z(t+tau)-z(t))^3], tau 1/5 s\n"
	    "bias = mean(sur - obs) over datasets, averaged over statistics; |obs| = mean |statistic| in data; t = bias / (sd of sur-obs / sqrt(n))\n" );
    for (int M : { 2 , 8 , 32 })
      for (bool logged : { false , true })
	{
	  printf( "-- M=%d, block=300, %s\n" , M , logged ? "log-normalized (Gaussian marginals)" : "raw skewed marginals" );
	  printf( "   %-10s %9s %9s %7s | %9s %9s %7s\n" , "variant" , "B bias" , "|B obs|" , "t" , "A bias" , "|A obs|" , "t" );
	  std::vector<std::pair<int,int> > pairs;
	  for (int a=0; a+1<M && (int)pairs.size()<12; a++) pairs.push_back( std::make_pair( a , a+1 ) );
	  for (auto & v : iaaft_variants())
	    {
	      std::vector<double> db , da; double ob = 0 , oa = 0; int no = 0;
	      for (int d=0; d<10; d++)
		{
		  series_t s = corr_envelopes( M , 3600 , 300 , 0.95 , true , 900 + 31*d + M );
		  norm_t nm = fit_norm( s , NORM_ROBUST , std::vector<bool>( M , logged ) );
		  apply_norm( s , nm );
		  hos_t ho = higher_order( s , pairs );
		  for (double x : ho.bic) ob += std::fabs( x ); for (double x : ho.tasym) oa += std::fabs( x ); ++no;
		  for (int r=0; r<4; r++)
		    {
		      std::mt19937_64 g( 7000 + 97*d + r );
		      series_t su; make_surrogate( s , su , v.nl , g , v.ip );
		      hos_t hs = higher_order( su , pairs );
		      double b=0,a=0;
		      for (size_t k=0; k<ho.bic.size(); k++) b += ( hs.bic[k] - ho.bic[k] ) / ho.bic.size();
		      for (size_t k=0; k<ho.tasym.size(); k++) a += ( hs.tasym[k] - ho.tasym[k] ) / ho.tasym.size();
		      db.push_back( b ); da.push_back( a );
		    }
		}
	      auto mean_sd = []( const std::vector<double> & x , double & m , double & sd ) {
		m = 0; for (double z : x) m += z; m /= x.size();
		sd = 0; for (double z : x) sd += (z-m)*(z-m); sd = std::sqrt( sd / ( x.size() - 1 ) ); };
	      double mb, sb, ma, sa; mean_sd( db , mb , sb ); mean_sd( da , ma , sa );
	      const double nb = std::sqrt( 10.0 );   // datasets are the independent units
	      const int nbs = (int)pairs.size() * 6 , nas = M * 2;
	      printf( "   %-10s %+9.4f %9.4f %7.1f | %+9.4f %9.4f %7.1f\n" , v.name.c_str() ,
		      mb , ob / no / nbs , sb > 0 ? mb / ( sb / nb ) : 0 , ma , oa / no / nas , sa > 0 ? ma / ( sa / nb ) : 0 );
	    }
	}
  }

  // E9: does the IAAFT variant change discovery? same data, same seeds,
  // only opt.iaaft differs
  void exp_iaaft_disc( const std::string & fn , int nann , const std::string & logspec )
  {
    series_t s;
    if ( ! load_matrix( fn , nann , logspec , 300 , s ) ) return;
    printf( "\n=== E9: discovery under IAAFT variants: %s (%d features, %d blocks), soft, dur 15/30/60/120, cands 300, nreps 10 ===\n" ,
	    fn.c_str() , s.nf() , (int)s.blocks.size() );
    std::vector<std::vector<int> > ref;
    for (auto & v : iaaft_variants())
      {
	if ( v.nl != NULL_IAAFT || v.ip.exact_spectrum ) continue;
	options_t o; o.ncand = 300; o.nreps = 10; o.min_occ = 20; o.top = 5; o.score = SCORE_SOFT; o.seed = 7; o.iaaft = v.ip;
	timing_t tm; std::vector<run_stats_t> rs;
	auto r = discover( s , o , { 15 , 30 , 60 , 120 } , &rs , &tm );
	printf( "%-10s T_SURR=%6.1fs | top fold per duration:" , v.name.c_str() , tm.surrogate );
	std::vector<int> seeds;
	for (int m : { 15 , 30 , 60 , 120 })
	  {
	    double best = 0;
	    for (auto & x : r) if ( x.def.q.m == m ) best = std::max( best , x.st.fold );
	    printf( " %5.2f" , best );
	  }
	for (auto & x : r) seeds.push_back( (int)x.seed_win );
	printf( " | median fold %.2f" , [&]{ std::vector<double> f; for (auto & x : r) f.push_back( x.st.fold ); std::sort( f.begin() , f.end() ); return f.empty() ? 0 : f[f.size()/2]; }() );
	if ( ref.empty() ) { ref.push_back( seeds ); printf( "\n" ); }
	else
	  {
	    int same = 0; for (int x : seeds) for (int y : ref[0]) if ( x == y ) { ++same; break; }
	    printf( " | same seeds as cur20: %d/%d\n" , same , (int)seeds.size() );
	  }
      }
  }


  // E10: IAAFT error vs iterations / tolerance, resolved by frequency band
  // (Hz at 1 Hz sampling), with run time; all variants use the default
  // least-squares rotation and common-phase start, remap stage returned

  struct cvar_t { std::string name; iaaft_param_t ip; };

  std::vector<cvar_t> conv_variants()
  {
    std::vector<cvar_t> v;
    for (int it : { 19 , 50 , 100 , 200 })
      { cvar_t x; x.name = "iter" + std::to_string( it == 19 ? 20 : it ); x.ip.max_iter = it; v.push_back( x ); }
    for (double tol : { 1e-3 , 1e-4 })
      { cvar_t x; char b[32]; snprintf( b , 32 , "tol%g" , tol ); x.name = b; x.ip.max_iter = 1000; x.ip.tol = tol; v.push_back( x ); }
    { cvar_t x; x.name = "fixedpt"; x.ip.max_iter = 3000; x.ip.tol = 1e-7; v.push_back( x ); }
    { cvar_t x; x.name = "spec-out"; x.ip.exact_spectrum = true; v.push_back( x ); }
    return v;
  }

  const double FB[] = { 0.0 , 0.01 , 0.02 , 0.05 , 0.1 , 0.2 , 0.51 };
  const int NFB = 6;

  // per-band relative rms errors of Fourier amplitudes and complex cross-spectra
  void band_errors( const series_t & o , const std::vector<std::vector<cvec_t> > & O , const series_t & s ,
		    const std::vector<std::pair<int,int> > & pairs , std::vector<double> & aerr , std::vector<double> & xerr ,
		    std::vector<double> & perr )
  {
    auto S = block_dft( s );
    std::vector<double> an( NFB , 0 ) , ad( NFB , 0 ) , xn( NFB , 0 ) , xd( NFB , 0 ) , pw( NFB , 0 ) , pe( NFB , 0 );
    for (size_t b=0; b<o.blocks.size(); b++)
      {
	const int n = o.blocks[b].len , kmax = ( n - 1 ) / 2;
	for (int k=1; k<=kmax; k++)
	  {
	    const double fr = (double)k / n;
	    int j = 0; while ( j < NFB - 1 && fr >= FB[j+1] ) ++j;
	    for (int f=0; f<o.nf(); f++)
	      {
		const double ao = std::abs( O[b][f][k] ) , as = std::abs( S[b][f][k] );
		an[j] += ( as - ao ) * ( as - ao ); ad[j] += ao * ao;
	      }
	    for (auto & pr : pairs)
	      {
		const std::complex<double> co = O[b][pr.first][k] * std::conj( O[b][pr.second][k] );
		const std::complex<double> cs = S[b][pr.first][k] * std::conj( S[b][pr.second][k] );
		xn[j] += std::norm( cs - co ); xd[j] += std::norm( co );
		double d = std::arg( cs ) - std::arg( co );
		while ( d > M_PI ) d -= 2*M_PI; while ( d < -M_PI ) d += 2*M_PI;
		pw[j] += std::abs( co ); pe[j] += std::abs( co ) * std::fabs( d );
	      }
	  }
      }
    aerr.resize( NFB ); xerr.resize( NFB ); perr.resize( NFB );
    for (int j=0; j<NFB; j++)
      {
	aerr[j] = ad[j] > 0 ? std::sqrt( an[j] / ad[j] ) : NAN;
	xerr[j] = xd[j] > 0 ? std::sqrt( xn[j] / xd[j] ) : NAN;
	perr[j] = pw[j] > 0 ? pe[j] / pw[j] : NAN;
      }
  }

  void conv_report( const series_t & o , int R , const char * label )
  {
    const int nf = o.nf();
    std::vector<std::pair<int,int> > pairs , lpairs;
    for (int a=0; a<nf; a++) for (int c=a+1; c<nf; c++) pairs.push_back( std::make_pair( a , c ) );
    for (int a=0; a+1<nf && (int)lpairs.size() < 40; a++) lpairs.push_back( std::make_pair( a , a+1 ) );
    if ( nf == 2 ) lpairs = pairs;
    auto O = block_dft( o );
    diag_t Do = describe( o , 60 , 256 , 30 );
    long nv = 0; for (auto & b : o.blocks) nv += b.len;
    printf( "\n-- %s: %d features, %ld samples, %d blocks; R=%d surrogates per variant (mean, and SD across surrogates in [])\n" ,
	    label , nf , nv , (int)o.blocks.size() , R );
    printf( "%-9s %7s %8s %6s %15s %15s %6s %6s %6s %8s\n" , "variant" , "iters" , "sec/sur" , "marg" , "aspec" , "xspec" , "xphase" , "r0" , "xclag" , "dfinal" );
    std::vector<std::vector<double> > A , X , P;
    std::vector<std::string> names;
    for (auto & v : conv_variants())
      {
	std::vector<double> ab( NFB , 0 ) , xb( NFB , 0 ) , pb( NFB , 0 );
	std::vector<double> asv , xsv;
	imet_t acc;
	for (int r=0; r<R; r++)
	  {
	    std::mt19937_64 g1( 5000 + 2*r ) , g2( 5001 + 2*r );
	    series_t s1 , s2; iaaft_trace_t tr;
	    const double t0 = now();
	    make_surrogate( o , s1 , NULL_IAAFT , g1 , v.ip , &tr );
	    const double t1 = now();
	    make_surrogate( o , s2 , NULL_IAAFT , g2 , v.ip );
	    imet_t m = compare_sur( o , O , Do , s1 , s2 , pairs , lpairs );
	    m.secs = t1 - t0;
	    double it=0, df=0; int nb=0;
	    for (auto & d : tr.disc) if ( ! d.empty() ) { it += d.size(); df += d.back(); ++nb; }
	    if ( nb ) { m.iters = it/nb; m.dfin = df/nb; }
	    acc.add( m );
	    asv.push_back( m.aspec ); xsv.push_back( m.xspec );
	    std::vector<double> a , x , p;
	    band_errors( o , O , s1 , pairs , a , x , p );
	    for (int j=0; j<NFB; j++) { ab[j] += a[j] / R; xb[j] += x[j] / R; pb[j] += p[j] / R; }
	  }
	auto sd = []( const std::vector<double> & z ) { double m=0; for (double q : z) m+=q; m/=z.size(); double s=0; for (double q : z) s+=(q-m)*(q-m); return z.size()>1 ? std::sqrt(s/(z.size()-1)) : 0.0; };
	const double k = 1.0 / acc.n;
	char a1[32] , x1[32];
	snprintf( a1 , 32 , "%.4f [%.4f]" , acc.aspec*k , sd( asv ) );
	snprintf( x1 , 32 , "%.4f [%.4f]" , acc.xspec*k , sd( xsv ) );
	printf( "%-9s %7.1f %8.3f %6.3f %15s %15s %6.3f %6.4f %6.3f %8.4f\n" , v.name.c_str() , acc.iters*k , acc.secs*k , acc.marg*k ,
		a1 , x1 , acc.xphase*k , acc.r0*k , acc.xclag*k , acc.dfin*k );
	A.push_back( ab ); X.push_back( xb ); P.push_back( pb ); names.push_back( v.name );
      }
    const char * hd[3] = { "relative amplitude-spectrum error" , "relative cross-spectrum error" , "amplitude-weighted relative-phase error (rad)" };
    std::vector<std::vector<double> > * tb[3] = { &A , &X , &P };
    for (int t=0; t<3; t++)
      {
	printf( "   by frequency (Hz): %s\n   %-9s" , hd[t] , "" );
	for (int j=0; j<NFB; j++) printf( "  %5.3f-%-5.3f" , FB[j] , std::min( 0.5 , FB[j+1] ) );
	printf( "\n" );
	for (size_t v=0; v<names.size(); v++)
	  {
	    printf( "   %-9s" , names[v].c_str() );
	    for (int j=0; j<NFB; j++) printf( "  %11.4f" , (*tb[t])[v][j] );
	    printf( "\n" );
	  }
      }
  }

  void exp_iaaft_conv( const std::vector<std::string> & mats , int nann , const std::string & logspec )
  {
    printf( "\n=== E10: IAAFT accuracy vs iterations / tolerance, by frequency (LS rotation, common-phase start) ===\n"
	    "iterN: N Fourier steps; tolX: stop when relative decrease <= X (cap 1000); fixedpt: tol 1e-7 (cap 3000);\n"
	    "spec-out: 19 steps, Fourier stage returned (exact spectra; marginals approximate). Columns as E7.\n" );
    for (int M : { 8 , 32 })
      {
	series_t s = corr_envelopes( M , 3600 , 300 , 0.95 , true , 77 + M );
	norm_t nm = fit_norm( s , NORM_ROBUST , std::vector<bool>( M , true ) );
	apply_norm( s , nm );
	char lab[128]; snprintf( lab , 128 , "synthetic log-envelopes M=%d rho=0.95, block=300" , M );
	conv_report( s , 4 , lab );
      }
    for (const std::string & fn : mats)
      {
	series_t s;
	if ( ! load_matrix( fn , nann , logspec , 300 , s ) ) continue;
	conv_report( s , 3 , fn.c_str() );
      }
  }

  // E11: does IAAFT convergence change enrichment, relative to null-seed
  // variability?  A fixed candidate set (sampled once) is evaluated over
  // the discovery prevalence grid under each IAAFT setting and several
  // null seeds (seed changes only the surrogate realizations).  For each
  // candidate: (a) log2 fold at a fixed grid radius (the reference run's
  // selected radius); (b) the best selection score (soft) and the top-K
  // candidate set.  Setting effects are compared with seed-to-seed
  // differences within a setting.
  void exp_iaaft_enrich( const std::string & fn , int nann , const std::string & logspec )
  {
    series_t s;
    if ( ! load_matrix( fn , nann , logspec , 300 , s ) ) return;
    const std::vector<int> ms = { 15 , 60 };
    const int NC = 150 , K = 10 , NREP = 10;
    const std::vector<uint64_t> seeds = { 101 , 102 , 103 };
    long nv = 0; for (auto & b : s.blocks) nv += b.len;
    printf( "\n=== E11: enrichment vs IAAFT convergence: %s (%d features, %ld samples, %d blocks); %d candidates x dur 15/60, nreps %d, null seeds 101-103 ===\n" ,
	    fn.c_str() , s.nf() , nv , (int)s.blocks.size() , NC , NREP );

    // fixed candidates
    std::vector<eval_item_t> items;
    std::vector<int> item_m;
    for (int m : ms)
      {
	windows_t W = make_windows( s , m , 1 );
	std::mt19937_64 r0( 4242 + m );
	for (int c=0; c<NC && W.size(); c++)
	  {
	    eval_item_t it;
	    it.seed_win = rand_index( r0 , W.size() );
	    it.q = extract_template( s , W.start[ it.seed_win ] , m );
	    items.push_back( it ); item_m.push_back( m );
	  }
      }
    std::vector<cvar_t> vars;
    for (auto & v : conv_variants()) if ( v.name != "fixedpt" && v.name != "spec-out" ) vars.push_back( v );

    // res[v][seed][item] -> (best soft score, log2 fold at reference radius index)
    const int NV = vars.size() , NS = seeds.size() , NI = items.size();
    std::vector<std::vector<std::vector<grid_t> > > G( NV , std::vector<std::vector<grid_t> >( NS ) );
    std::vector<double> tsur( NV , 0 );
    for (int v=0; v<NV; v++)
      for (int k=0; k<NS; k++)
	{
	  options_t o; o.nreps = NREP; o.seed = seeds[k]; o.iaaft = vars[v].ip; o.min_occ = 20;
	  timing_t tm;
	  G[v][k] = evaluate( s , items , o , NULL_IAAFT , &tm );
	  tsur[v] += tm.surrogate / NS;
	}
    auto best = [&]( const grid_t & g , int * gi ) {
      double b = 0; *gi = -1;
      for (int q=0; q<g.size(); q++)
	{
	  stats_t st = g.stats( q , 1.0 );
	  if ( st.ev_obs < 20 || ! ( st.p_obs > st.p_null ) ) continue;
	  if ( *gi == -1 || st.soft > b ) { b = st.soft; *gi = q; }
	}
      return *gi == -1 ? 0.0 : b; };
    // reference radius per item: iter20, seed 101
    std::vector<int> gref( NI , -1 );
    for (int i=0; i<NI; i++) best( G[0][0][i] , &gref[i] );
    auto lfold = [&]( int v , int k , int i ) { return gref[i] < 0 ? NAN : G[v][k][i].stats( gref[i] , 1.0 ).logfold; };
    auto topk = [&]( int v , int k , int m ) {
      std::vector<std::pair<double,int> > sc;
      for (int i=0; i<NI; i++) if ( item_m[i] == m ) { int gi; double b = best( G[v][k][i] , &gi ); if ( gi >= 0 ) sc.push_back( std::make_pair( -b , i ) ); }
      std::sort( sc.begin() , sc.end() );
      std::set<int> t; for (int j=0; j<K && j<(int)sc.size(); j++) t.insert( sc[j].second );
      return t; };
    auto jac = []( const std::set<int> & a , const std::set<int> & b ) {
      int in = 0; for (int x : a) in += b.count( x ); const int un = a.size() + b.size() - in; return un ? (double)in / un : 1.0; };

    // seed-to-seed: mean |difference| in log2 fold between seeds, within setting
    printf( "%-9s %8s | %12s %12s %12s | %10s %10s | %s\n" , "variant" , "T_SURR" , "mean dLF" , "mean|dLF|" , "seed |dLF|" ,
	    "mean soft" , "seed SD" , "top-10 Jaccard: vs iter20 same seed / within-setting across seeds (dur 15, 60)" );
    for (int v=0; v<NV; v++)
      {
	double dsum = 0 , dabs = 0 , sabs = 0 , msoft = 0 , ssd = 0; int nd = 0 , ns = 0 , nm = 0;
	for (int i=0; i<NI; i++)
	  {
	    if ( gref[i] < 0 ) continue;
	    for (int k=0; k<NS; k++)
	      {
		const double d = lfold( v , k , i ) - lfold( 0 , k , i );
		if ( std::isfinite( d ) ) { dsum += d; dabs += std::fabs( d ); ++nd; }
		for (int k2=k+1; k2<NS; k2++)
		  {
		    const double e = lfold( v , k , i ) - lfold( v , k2 , i );
		    if ( std::isfinite( e ) ) { sabs += std::fabs( e ); ++ns; }
		  }
	      }
	    double sm = 0 , sq = 0;
	    for (int k=0; k<NS; k++) { int gi; const double b = best( G[v][k][i] , &gi ); sm += b; sq += b*b; }
	    msoft += sm / NS; ssd += std::sqrt( std::max( 0.0 , ( sq - sm*sm/NS ) / ( NS - 1 ) ) ); ++nm;
	  }
	printf( "%-9s %8.1f | %+12.4f %12.4f %12.4f | %10.4f %10.4f |" , vars[v].name.c_str() , tsur[v] ,
		nd ? dsum/nd : 0 , nd ? dabs/nd : 0 , ns ? sabs/ns : 0 , nm ? msoft/nm : 0 , nm ? ssd/nm : 0 );
	for (int m : ms)
	  {
	    double jv = 0 , js = 0; int njs = 0;
	    for (int k=0; k<NS; k++) jv += jac( topk( v , k , m ) , topk( 0 , k , m ) ) / NS;
	    for (int k=0; k<NS; k++) for (int k2=k+1; k2<NS; k2++) { js += jac( topk( v , k , m ) , topk( v , k2 , m ) ); ++njs; }
	    printf( "  %.2f / %.2f" , jv , njs ? js/njs : 0 );
	  }
	// top candidates (reference ranking: iter20, seed 101, both durations)
	double tsum = 0 , tsabs = 0; int nt = 0 , nts = 0;
	for (int m : ms)
	  for (int i : topk( 0 , 0 , m ))
	    for (int k=0; k<NS; k++)
	      {
		const double d = lfold( v , k , i ) - lfold( 0 , k , i );
		if ( std::isfinite( d ) ) { tsum += d; ++nt; }
		for (int k2=k+1; k2<NS; k2++) { const double e = lfold( v , k , i ) - lfold( v , k2 , i ); if ( std::isfinite( e ) ) { tsabs += std::fabs( e ); ++nts; } }
	      }
	printf( " | top-10: dLF %+.3f seed|dLF| %.3f\n" , nt ? tsum/nt : 0 , nts ? tsabs/nts : 0 );
      }
    printf( "dLF: log2 fold (at the reference radius) minus iter20's with the same null seed; seed |dLF|: mean |difference|\n"
	    "between null seeds within a setting; soft: best selection score per candidate (mean over candidates; seed SD = SD across seeds)\n" );
  }


  // E12: recurrence (select=recur, null-free) vs enrichment (select=enrich)
  //  (a) planted events (E1 generator) at amplitude 4 and 8
  //  (b) periodic breathing: 4 features (AIRF envelope, SpO2, HR, EEG-like
  //      arousal envelope) with ~60 s cycles (jittered 50-70 s) in the
  //      2nd and 4th hours, independent AR noise elsewhere
  // For each mode: per motif N, REL_DIST, fold vs IAAFT (always evaluated),
  // and precision = fraction of occurrences inside planted structure.
  sim_t periodic_breathing( uint64_t seed )
  {
    std::mt19937_64 r( seed );
    const int n = 14400;
    sim_t s;
    std::vector<double> A = ar1( n , 0.8 , r ) , O = ar1( n , 0.95 , r ) , H = ar1( n , 0.8 , r ) , E = ar1( n , 0.7 , r );
    std::vector<char> pb( n , 0 );
    for (int seg : { 3600 , 10800 })
      {
	int t = seg;
	while ( t < seg + 3600 - 75 )
	  {
	    const int L = 50 + (int)rand_index( r , 21 );
	    for (int i=0; i<L; i++)
	      {
		const double ph = (double)i / L;
		// hyperpnoea in the last 40% of the cycle, apnoea before
		const double air = ph < 0.6 ? -1.5 : 2.5 * std::sin( M_PI * ( ph - 0.6 ) / 0.4 );
		A[t+i] += air;
		// SpO2 nadir lagging the apnoea by ~25 s
		O[ std::min( n - 1 , t + i + 25 ) ] += -2.0 * std::sin( M_PI * std::min( 1.0 , ph / 0.6 ) );
		// HR and arousal at resumption of breathing
		H[t+i] += ph > 0.55 && ph < 0.85 ? 2.0 * std::sin( M_PI * ( ph - 0.55 ) / 0.3 ) : 0;
		E[t+i] += ph > 0.58 && ph < 0.75 ? 2.0 * std::sin( M_PI * ( ph - 0.58 ) / 0.17 ) : 0;
		pb[t+i] = 1;
	      }
	    event_t2 e; e.start = t; e.len = L; s.ev.push_back( e );
	    t += L;
	  }
      }
    s.X = { A , O , H , E };
    return s;
  }

  void exp_recur()
  {
    printf( "\n=== E12: recurrence (select=recur) vs enrichment (select=enrich, soft); IAAFT fold always reported ===\n" );
    struct scen_t { std::string name; sim_t sim; std::vector<int> ms; };
    std::vector<scen_t> sc;
    for (double amp : { 4.0 , 8.0 })
      {
	spec_t sp; sp.nev = 60; sp.amp = amp;
	scen_t x; x.name = amp == 4 ? "planted events amp=4 (E1)" : "planted events amp=8"; x.sim = simulate( sp , 31 ); x.ms = { 20 };
	sc.push_back( x );
      }
    { scen_t x; x.name = "periodic breathing, 2 of 4 h (cycles 50-70 s)"; x.sim = periodic_breathing( 5 ); x.ms = { 60 , 120 }; sc.push_back( x ); }

    for (auto & S : sc)
      {
	series_t s = to_series( S.sim );
	normalize( s );
	split_blocks( s , 300 );
	printf( "\n-- %s\n" , S.name.c_str() );
	printf( "   %-14s %5s %4s %6s %8s %7s %6s %6s %6s\n" , "mode" , "dur" , "id" , "N" , "REL_DIST" , "FOLD" , "SOFT" , "prec" , "recall" );
	struct mode_t { std::string lab; select_t sel; double rr; };
	std::vector<mode_t> modes = { { "recur auto" , SELECT_RECUR , 0 } , { "recur r=0.10" , SELECT_RECUR , 0.10 } , { "recur r=0.25" , SELECT_RECUR , 0.25 } ,
				      { "recur r=0.50" , SELECT_RECUR , 0.50 } , { "enrich soft" , SELECT_ENRICH , 0.25 } };
	for (auto & md : modes)
	  {
	    options_t o; o.ncand = 300; o.nreps = 8; o.min_occ = 15; o.top = 3; o.seed = 1;
	    o.select = md.sel; o.rec_r = md.rr; o.score = SCORE_SOFT;
	    const double t0 = now();
	    auto res = discover( s , o , S.ms );
	    const double t1 = now();
	    int id = 0;
	    for (auto & r : res)
	      {
		perf_t pf = perf( r , s , S.sim.ev );
		printf( "   %-14s %5d %4d %6d %8.3f %7.2f %6.2f %6.2f %6.2f\n" , md.lab.c_str() , r.def.q.m , ++id , (int)r.occ.size() ,
			r.grid.dref > 0 ? r.mean_dist / r.grid.dref : 0 , r.st.fold , r.st.soft , pf.prec , pf.rec );
	      }
	    if ( res.empty() ) printf( "   %-14s   (no motif passes)\n" , md.lab.c_str() );
	    printf( "   %-14s %.1f s\n" , "" , t1 - t0 );
	  }
      }
  }

}

int main( int argc , char ** argv )
{
  std::set<std::string> ex;
  for (int i=1; i<argc; i++)
    {
      std::string a = argv[i];
      if ( a.compare( 0 , 6 , "score=" ) == 0 ) { if ( ! parse_score( a.substr( 6 ) , &g_score ) ) return 1; }
      else ex.insert( a );
    }
  bool any = false;
  for (const std::string & a : ex) if ( a.compare( 0 , 6 , "calib=" ) != 0 && a.compare( 0 , 5 , "iaaft" ) != 0 && a.compare( 0 , 5 , "recur" ) != 0 ) any = true;
  auto run = [&]( const char * k ) { return ( ! any && ex.empty() ) || ex.count( k ); };
  if ( run( "nulls" ) ) exp_nulls();
  if ( run( "seeds" ) ) exp_seeds();
  if ( run( "sens" ) ) exp_sens();
  if ( run( "block" ) ) exp_block();
  if ( run( "transfer" ) ) exp_transfer();
  if ( ex.count( "iaaft-hos" ) ) exp_iaaft_hos();
  if ( ex.count( "recur" ) ) exp_recur();
  // iaaft-conv[=<matrix>,...,<n-annot-cols>;<log features>] : E10
  // iaaft-enrich=<matrix>,<n-annot-cols>[,<log features>...] : E11
  for (const std::string & a : ex)
    if ( a == "iaaft-conv" || a.compare( 0 , 11 , "iaaft-conv=" ) == 0 || a.compare( 0 , 13 , "iaaft-enrich=" ) == 0 )
      {
	const bool enr = a.compare( 0 , 13 , "iaaft-enrich=" ) == 0;
	std::vector<std::string> mats; std::string lg = ","; int nann = 0;
	const size_t eq = a.find( '=' );
	if ( eq != std::string::npos )
	  {
	    std::string spec = a.substr( eq + 1 ) , files = spec , logs;
	    size_t sc = spec.find( ';' );
	    if ( sc != std::string::npos ) { files = spec.substr( 0 , sc ); logs = spec.substr( sc + 1 ); }
	    std::vector<std::string> t; std::string tok;
	    for (char c : files) { if ( c == ',' ) { t.push_back( tok ); tok.clear(); } else tok += c; }
	    t.push_back( tok );
	    for (size_t k=0; k<t.size(); k++)
	      {
		bool num = ! t[k].empty() && t[k].find_first_not_of( "0123456789" ) == std::string::npos;
		if ( num ) nann = atoi( t[k].c_str() ); else mats.push_back( t[k] );
	      }
	    lg += logs + ",";
	  }
	if ( enr ) { for (auto & m : mats) exp_iaaft_enrich( m , nann , lg ); }
	else exp_iaaft_conv( mats , nann , lg );
      }
  // iaaft-disc=<matrix>,<n-annot-cols>[,<log features>...] : E9
  for (const std::string & a : ex)
    if ( a.compare( 0 , 11 , "iaaft-disc=" ) == 0 )
      {
	std::vector<std::string> t; std::string tok;
	for (char c : a.substr( 11 )) { if ( c == ',' ) { t.push_back( tok ); tok.clear(); } else tok += c; }
	t.push_back( tok );
	std::string lg = ","; for (size_t k=2; k<t.size(); k++) lg += t[k] + ",";
	exp_iaaft_disc( t[0] , atoi( t[1].c_str() ) , lg );
      }
  // iaaft[=<matrix>,<n-annot-cols>,<matrix2>...;<log features>] : E7
  for (const std::string & a : ex)
    if ( a == "iaaft" || a.compare( 0 , 6 , "iaaft=" ) == 0 )
      {
	std::vector<std::string> mats; std::string lg = ","; int nann = 0;
	if ( a.size() > 6 )
	  {
	    std::string spec = a.substr( 6 ) , files = spec , logs;
	    size_t sc = spec.find( ';' );
	    if ( sc != std::string::npos ) { files = spec.substr( 0 , sc ); logs = spec.substr( sc + 1 ); }
	    std::vector<std::string> t; std::string tok;
	    for (char c : files) { if ( c == ',' ) { t.push_back( tok ); tok.clear(); } else tok += c; }
	    t.push_back( tok );
	    for (size_t k=0; k<t.size(); k++)
	      {
		bool num = ! t[k].empty() && t[k].find_first_not_of( "0123456789" ) == std::string::npos;
		if ( num ) nann = atoi( t[k].c_str() ); else mats.push_back( t[k] );
	      }
	    lg += logs + ",";
	  }
	exp_iaaft( mats , nann , lg );
      }
  // calib=<matrix>,<n-annot-cols>,<K>,<block>,<min-blocks>[,<log features...>]
  for (const std::string & a : ex)
    if ( a.compare( 0 , 6 , "calib=" ) == 0 )
      {
	std::vector<std::string> t; std::string tok;
	for (char c : a.substr( 6 )) { if ( c == ',' ) { t.push_back( tok ); tok.clear(); } else tok += c; }
	t.push_back( tok );
	std::string lg = ",";
	for (size_t k=5; k<t.size(); k++) lg += t[k] + ",";
	exp_calib( t[0] , atoi( t[1].c_str() ) , lg , atoi( t[2].c_str() ) , atoi( t[3].c_str() ) , atoi( t[4].c_str() ) );
      }
  return 0;
}
