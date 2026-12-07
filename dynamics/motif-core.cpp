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

#include "dynamics/motif-core.h"

#include "fftw3.h"

#include <cmath>
#include <algorithm>
#include <map>
#include <set>
#include <fstream>
#include <sstream>
#include <limits>
#include <stdexcept>
#include <chrono>

namespace motif {

  // ------------------------------------------------------------------
  //
  // RNG helpers (portable)
  //
  // ------------------------------------------------------------------

  double runif( std::mt19937_64 & rng )
  {
    return (double)( rng() >> 11 ) * ( 1.0 / 9007199254740992.0 );
  }

  uint64_t rand_index( std::mt19937_64 & rng , uint64_t n )
  {
    if ( n <= 1 ) return 0;
    // rejection sampling: unbiased and portable
    const uint64_t lim = std::numeric_limits<uint64_t>::max() - ( std::numeric_limits<uint64_t>::max() % n );
    uint64_t r;
    do { r = rng(); } while ( r >= lim );
    return r % n;
  }


  // ------------------------------------------------------------------
  //
  // Normalization
  //
  // ------------------------------------------------------------------

  std::string norm_label( norm_method_t m )
  {
    if ( m == NORM_Z ) return "z";
    if ( m == NORM_ROBUST ) return "robust";
    return "none";
  }

  bool parse_norm( const std::string & s , norm_method_t * m )
  {
    if ( s == "none" || s == "F" || s == "0" ) { *m = NORM_NONE; return true; }
    if ( s == "z" || s == "Z" ) { *m = NORM_Z; return true; }
    if ( s == "robust" ) { *m = NORM_ROBUST; return true; }
    return false;
  }

  static double median_inplace( std::vector<double> & x )
  {
    const size_t n = x.size();
    if ( n == 0 ) return 0;
    std::nth_element( x.begin() , x.begin() + n/2 , x.end() );
    double hi = x[n/2];
    if ( n % 2 ) return hi;
    double lo = *std::max_element( x.begin() , x.begin() + n/2 );
    return 0.5 * ( lo + hi );
  }

  norm_t fit_norm( const series_t & s , norm_method_t method , const std::vector<bool> & logx )
  {
    const int nf = s.nf();
    norm_t nm;
    nm.method = method;
    nm.logx = logx;
    nm.logx.resize( nf , false );
    nm.center.assign( nf , 0.0 );
    nm.scale.assign( nf , 1.0 );
    nm.constant.assign( nf , false );

    for (int f=0; f<nf; f++)
      {
	std::vector<double> x = s.X[f];
	const size_t n = x.size();
	if ( nm.logx[f] )
	  for (size_t i=0; i<n; i++) x[i] = x[i] > 0 ? std::log( x[i] ) : std::numeric_limits<double>::quiet_NaN();

	long double sm = 0 , ss = 0;
	for (size_t i=0; i<n; i++) sm += x[i];
	const double mean = n ? (double)( sm / n ) : 0;
	for (size_t i=0; i<n; i++) ss += ( x[i] - mean ) * ( x[i] - mean );
	const double sd = n > 1 ? std::sqrt( (double)( ss / ( n - 1 ) ) ) : 0;

	const double tol = 1e-10 * std::max( 1.0 , std::fabs( mean ) );
	if ( ! ( sd > tol ) ) nm.constant[f] = true;

	if ( method == NORM_Z )
	  {
	    nm.center[f] = mean;
	    nm.scale[f] = nm.constant[f] ? 1.0 : sd;
	  }
	else if ( method == NORM_ROBUST )
	  {
	    const double med = median_inplace( x );
	    for (size_t i=0; i<n; i++) x[i] = std::fabs( x[i] - med );
	    const double mad = 1.4826 * median_inplace( x );
	    nm.center[f] = med;
	    // a zero MAD (e.g. a mostly-constant feature with excursions)
	    // falls back to the SD
	    if ( mad > tol ) nm.scale[f] = mad;
	    else nm.scale[f] = nm.constant[f] ? 1.0 : sd;
	  }
	else
	  {
	    nm.center[f] = 0;
	    nm.scale[f] = 1;
	  }

	// a constant feature is centred (if scaling) and so contributes
	// a constant zero in every window: it carries no information
      }

    return nm;
  }

  bool apply_norm( series_t & s , const norm_t & nm )
  {
    bool okay = true;
    for (int f=0; f<s.nf(); f++)
      {
	std::vector<double> & x = s.X[f];
	const bool lg = f < (int)nm.logx.size() && nm.logx[f];
	const double c = nm.center[f] , sc = nm.scale[f];
	for (size_t i=0; i<x.size(); i++)
	  {
	    double v = x[i];
	    if ( lg )
	      {
		if ( ! ( v > 0 ) ) { okay = false; v = 0; }
		else v = std::log( v );
	      }
	    x[i] = ( v - c ) / sc;
	  }
      }
    return okay;
  }

  double unscale( const norm_t & nm , int f , double z )
  {
    return z * nm.scale[f] + nm.center[f];
  }


  // ------------------------------------------------------------------
  //
  // Windows and templates
  //
  // ------------------------------------------------------------------

  windows_t make_windows( const series_t & s , int m , int stride )
  {
    windows_t w;
    w.m = m;
    w.stride = stride < 1 ? 1 : stride;
    for (int b=0; b<(int)s.blocks.size(); b++)
      {
	const block_t & blk = s.blocks[b];
	for (int o=0; o + m <= blk.len; o += w.stride)
	  {
	    w.start.push_back( blk.start + o );
	    w.block.push_back( b );
	  }
      }
    return w;
  }

  template_t extract_template( const series_t & s , size_t start , int m )
  {
    template_t t;
    t.m = m;
    t.q.resize( s.nf() );
    for (int f=0; f<s.nf(); f++)
      t.q[f].assign( s.X[f].begin() + start , s.X[f].begin() + start + m );
    return t;
  }


  // ------------------------------------------------------------------
  //
  // Distance engine
  //
  // ------------------------------------------------------------------

  struct fft_state_t {
    int L;
    double * in;
    fftw_complex * out;
    fftw_plan r2c;
    fftw_plan c2r;
    fft_state_t( int L_ ) : L(L_)
    {
      in  = (double*)fftw_malloc( sizeof(double) * L );
      out = (fftw_complex*)fftw_malloc( sizeof(fftw_complex) * ( L/2 + 1 ) );
      r2c = fftw_plan_dft_r2c_1d( L , in , out , FFTW_ESTIMATE );
      c2r = fftw_plan_dft_c2r_1d( L , out , in , FFTW_ESTIMATE );
    }
    ~fft_state_t()
    {
      fftw_destroy_plan( r2c );
      fftw_destroy_plan( c2r );
      fftw_free( in );
      fftw_free( out );
    }
  };

  static int next_pow2( int n )
  {
    int p = 1;
    while ( p < n ) p <<= 1;
    return p;
  }

  distance_engine_t::distance_engine_t( const series_t * s_ ,
					const windows_t * w_ ,
					const std::vector<double> & weights ,
					dist_method_t method )
    : s(s_), w(w_), wsum(0), use_fft(false), L(0), step(0), fft_state(NULL)
  {
    const int nf = s->nf();
    wt = weights;
    if ( wt.empty() ) wt.assign( nf , 1.0 );
    if ( (int)wt.size() != nf ) throw std::runtime_error( "motif: weights/features mismatch" );
    for (int f=0; f<nf; f++)
      {
	if ( wt[f] < 0 ) throw std::runtime_error( "motif: negative feature weight" );
	wsum += wt[f];
      }
    if ( ! ( wsum > 0 ) ) throw std::runtime_error( "motif: feature weights sum to zero" );

    const int m = w->m;

    // FFT length: overlap-save efficiency (L-m+1)/L >= 3/4, but no
    // longer than the longest block needs
    int maxlen = 0;
    for (size_t b=0; b<s->blocks.size(); b++) maxlen = std::max( maxlen , s->blocks[b].len );
    L = std::max( 64 , next_pow2( 4 * m ) );
    const int Lb = next_pow2( std::max( maxlen , 1 ) );
    if ( Lb >= m && Lb < L ) L = Lb;
    step = L - m + 1;

    if ( method == DIST_DIRECT ) use_fft = false;
    else if ( method == DIST_FFT ) use_fft = true;
    else
      {
	// rough per-window operation counts; the crossover is only a
	// heuristic -- see the benchmark in tests (motif/bench)
	const double c_direct = 3.0 * m * nf;
	const double c_fft = ( 8.0 * nf * ( L/2 + 1 ) + 2.5 * L * std::log2( (double)L ) ) / step;
	use_fft = c_fft < c_direct;
      }

    if ( use_fft )
      {
	fft_state = new fft_state_t( L );
	build_chunks();
      }
  }

  distance_engine_t::~distance_engine_t()
  {
    if ( fft_state ) delete (fft_state_t*)fft_state;
  }

  void distance_engine_t::build_chunks()
  {
    const int m = w->m;
    chunks.clear();
    win_chunk.assign( w->size() , -1 );
    win_off.assign( w->size() , 0 );

    std::vector<int> first_chunk( s->blocks.size() , -1 );
    for (int b=0; b<(int)s->blocks.size(); b++)
      {
	const block_t & blk = s->blocks[b];
	if ( blk.len < m ) continue;
	first_chunk[b] = chunks.size();
	for (int o=0; o <= blk.len - m; o += step)
	  {
	    chunk_t c;
	    c.block = b;
	    c.start = blk.start + o;
	    c.nvalid = std::min( step , blk.len - m - o + 1 );
	    chunks.push_back( c );
	  }
      }

    for (size_t i=0; i<w->size(); i++)
      {
	const int b = w->block[i];
	const int o = (int)( w->start[i] - s->blocks[b].start );
	win_chunk[i] = first_chunk[b] + o / step;
	win_off[i] = o % step;
      }
  }

  void distance_engine_t::prepare()
  {
    const int nf = s->nf();
    const int m = w->m;
    const size_t n = s->n();

    // weighted window energies via prefix sums (windows never cross
    // blocks, so prefix sums over the concatenated storage are valid)
    energy.assign( w->size() , 0.0 );
    std::vector<long double> P( n + 1 );
    for (int f=0; f<nf; f++)
      {
	if ( wt[f] == 0 ) continue;
	const std::vector<double> & x = s->X[f];
	P[0] = 0;
	for (size_t i=0; i<n; i++) P[i+1] = P[i] + (long double)x[i] * x[i];
	for (size_t i=0; i<w->size(); i++)
	  energy[i] += wt[f] * (double)( P[ w->start[i] + m ] - P[ w->start[i] ] );
      }

    if ( ! use_fft ) return;

    fft_state_t * fs = (fft_state_t*)fft_state;
    const int nb = L/2 + 1;
    spec.resize( nf );
    for (int f=0; f<nf; f++)
      {
	spec[f].resize( chunks.size() );
	if ( wt[f] == 0 ) continue;
	const std::vector<double> & x = s->X[f];
	for (size_t c=0; c<chunks.size(); c++)
	  {
	    const chunk_t & ch = chunks[c];
	    const block_t & blk = s->blocks[ ch.block ];
	    const size_t bend = blk.start + blk.len;
	    for (int i=0; i<L; i++)
	      {
		const size_t p = ch.start + i;
		fs->in[i] = p < bend ? x[p] : 0.0;
	      }
	    fftw_execute_dft_r2c( fs->r2c , fs->in , fs->out );
	    std::vector<double> & sp = spec[f][c];
	    sp.resize( 2 * nb );
	    for (int k=0; k<nb; k++) { sp[2*k] = fs->out[k][0]; sp[2*k+1] = fs->out[k][1]; }
	  }
      }
  }

  void distance_engine_t::profile_direct( const template_t & q , std::vector<double> & d ) const
  {
    const int nf = s->nf();
    const int m = w->m;
    if ( q.m != m ) throw std::runtime_error( "motif: template/window length mismatch" );
    d.assign( w->size() , 0.0 );
    const double denom = m * wsum;
    for (size_t i=0; i<w->size(); i++)
      {
	const size_t t = w->start[i];
	double acc = 0;
	for (int f=0; f<nf; f++)
	  {
	    if ( wt[f] == 0 ) continue;
	    const double * x = &s->X[f][t];
	    const double * qq = &q.q[f][0];
	    double a = 0;
	    for (int j=0; j<m; j++) { const double e = qq[j] - x[j]; a += e * e; }
	    acc += wt[f] * a;
	  }
	d[i] = acc / denom;
      }
  }

  void distance_engine_t::profile( const template_t & q , std::vector<double> & d )
  {
    if ( ! use_fft ) { profile_direct( q , d ); return; }

    const int nf = s->nf();
    const int m = w->m;
    if ( q.m != m ) throw std::runtime_error( "motif: template/window length mismatch" );

    fft_state_t * fs = (fft_state_t*)fft_state;
    const int nb = L/2 + 1;

    // template spectra and energy
    double qe = 0;
    std::vector<std::vector<double> > qs( nf );
    for (int f=0; f<nf; f++)
      {
	if ( wt[f] == 0 ) continue;
	double e = 0;
	for (int i=0; i<L; i++) fs->in[i] = i < m ? q.q[f][i] : 0.0;
	for (int i=0; i<m; i++) e += q.q[f][i] * q.q[f][i];
	qe += wt[f] * e;
	fftw_execute_dft_r2c( fs->r2c , fs->in , fs->out );
	qs[f].resize( 2 * nb );
	for (int k=0; k<nb; k++) { qs[f][2*k] = fs->out[k][0]; qs[f][2*k+1] = fs->out[k][1]; }
      }

    // cross-correlation for every chunk: sum over features in the
    // frequency domain, then a single inverse transform
    std::vector<double> dot( w->size() , 0.0 );
    std::vector<double> acc( 2 * nb );
    const double invL = 1.0 / L;

    // windows are ordered by block/start, hence by chunk
    size_t wi = 0;
    for (size_t c=0; c<chunks.size() && wi < w->size(); c++)
      {
	if ( win_chunk[wi] != (int)c ) continue;
	std::fill( acc.begin() , acc.end() , 0.0 );
	for (int f=0; f<nf; f++)
	  {
	    if ( wt[f] == 0 ) continue;
	    const std::vector<double> & xs = spec[f][c];
	    const std::vector<double> & qf = qs[f];
	    const double wf = wt[f];
	    for (int k=0; k<nb; k++)
	      {
		// X * conj(Q)
		const double xr = xs[2*k] , xi = xs[2*k+1];
		const double qr = qf[2*k] , qi = qf[2*k+1];
		acc[2*k]   += wf * ( xr * qr + xi * qi );
		acc[2*k+1] += wf * ( xi * qr - xr * qi );
	      }
	  }
	for (int k=0; k<nb; k++) { fs->out[k][0] = acc[2*k]; fs->out[k][1] = acc[2*k+1]; }
	fftw_execute_dft_c2r( fs->c2r , fs->out , fs->in );
	while ( wi < w->size() && win_chunk[wi] == (int)c )
	  {
	    dot[wi] = fs->in[ win_off[wi] ] * invL;
	    ++wi;
	  }
      }

    d.resize( w->size() );
    const double denom = m * wsum;
    for (size_t i=0; i<w->size(); i++)
      {
	const double v = ( qe + energy[i] - 2.0 * dot[i] ) / denom;
	d[i] = v > 0 ? v : 0.0;
      }
  }


  // ------------------------------------------------------------------
  //
  // Surrogates
  //
  // ------------------------------------------------------------------

  std::string null_label( null_method_t m )
  {
    if ( m == NULL_PHASE ) return "phase";
    if ( m == NULL_SHIFT ) return "shift";
    if ( m == NULL_IAAFT ) return "iaaft";
    return "mphase";
  }

  bool parse_null( const std::string & s , null_method_t * m )
  {
    if ( s == "phase" ) { *m = NULL_PHASE; return true; }
    if ( s == "mphase" || s == "multivariate-phase" ) { *m = NULL_MPHASE; return true; }
    if ( s == "shift" ) { *m = NULL_SHIFT; return true; }
    if ( s == "iaaft" ) { *m = NULL_IAAFT; return true; }
    return false;
  }

  namespace {

    struct block_fft_t {
      int n;
      double * x;
      fftw_complex * X;
      fftw_plan fwd, inv;
      block_fft_t( int n_ ) : n(n_)
      {
	x = (double*)fftw_malloc( sizeof(double) * n );
	X = (fftw_complex*)fftw_malloc( sizeof(fftw_complex) * ( n/2 + 1 ) );
	fwd = fftw_plan_dft_r2c_1d( n , x , X , FFTW_ESTIMATE );
	inv = fftw_plan_dft_c2r_1d( n , X , x , FFTW_ESTIMATE );
      }
      ~block_fft_t()
      {
	fftw_destroy_plan( fwd ); fftw_destroy_plan( inv );
	fftw_free( x ); fftw_free( X );
      }
    };

  }

  void make_surrogate( const series_t & obs , series_t & out ,
		       null_method_t method , std::mt19937_64 & rng )
  {
    make_surrogate( obs , out , method , rng , iaaft_param_t() , NULL );
  }

  void make_surrogate( const series_t & obs , series_t & out ,
		       null_method_t method , std::mt19937_64 & rng ,
		       const iaaft_param_t & ip , iaaft_trace_t * trace )
  {
    const int nf = obs.nf();
    out.names = obs.names;
    out.blocks = obs.blocks;
    out.X.resize( nf );
    for (int f=0; f<nf; f++) out.X[f].resize( obs.X[f].size() );
    if ( trace ) trace->disc.assign( obs.blocks.size() , std::vector<double>() );

    std::map<int,block_fft_t*> plans;

    for (size_t b=0; b<obs.blocks.size(); b++)
      {
	const block_t & blk = obs.blocks[b];
	const int n = blk.len;

	if ( method == NULL_SHIFT || n < 3 )
	  {
	    // independent circular shift of each feature within the block
	    for (int f=0; f<nf; f++)
	      {
		const int off = n < 3 ? 0 : (int)rand_index( rng , n );
		const double * x = &obs.X[f][blk.start];
		double * y = &out.X[f][blk.start];
		for (int i=0; i<n; i++) y[i] = x[ ( i + off ) % n ];
	      }
	    continue;
	  }

	block_fft_t * bf;
	std::map<int,block_fft_t*>::iterator pi = plans.find( n );
	if ( pi == plans.end() ) { bf = new block_fft_t( n ); plans[n] = bf; }
	else bf = pi->second;

	// bins 1 .. (n-1)/2 are randomized; DC (0) and, for even n,
	// Nyquist (n/2) are real-valued and left untouched; c2r imposes
	// conjugate symmetry for the remaining bins
	const int kmax = ( n - 1 ) / 2;

	const bool iaaft = method == NULL_IAAFT;
	const bool shuffle_init = iaaft && ip.shuffle_init;
	const bool common = method == NULL_MPHASE || ( iaaft && ! shuffle_init );

	// IAAFT: original spectra and sorted values, per feature
	std::vector<std::vector<double> > ospec( iaaft ? nf : 0 );
	std::vector<std::vector<double> > osort( iaaft ? nf : 0 );
	std::vector<double> fsd( iaaft ? nf : 0 , 1.0 );

	std::vector<double> phi;
	if ( common )
	  {
	    phi.resize( kmax + 1 );
	    for (int k=1; k<=kmax; k++) phi[k] = 2.0 * M_PI * runif( rng );
	  }

	for (int f=0; f<nf; f++)
	  {
	    const double * x = &obs.X[f][blk.start];
	    for (int i=0; i<n; i++) bf->x[i] = x[i];
	    fftw_execute( bf->fwd );
	    if ( iaaft )
	      {
		ospec[f].resize( 2 * ( n/2 + 1 ) );
		for (int k=0; k<=n/2; k++) { ospec[f][2*k] = bf->X[k][0]; ospec[f][2*k+1] = bf->X[k][1]; }
		osort[f].assign( x , x + n );
		std::sort( osort[f].begin() , osort[f].end() );
		double m = 0 , v = 0;
		for (int i=0; i<n; i++) m += x[i];
		m /= n;
		for (int i=0; i<n; i++) v += ( x[i] - m ) * ( x[i] - m );
		fsd[f] = v > 0 ? std::sqrt( v / n ) : 1.0;
	      }
	    double * y = &out.X[f][blk.start];
	    if ( shuffle_init )
	      {
		// independent random permutation of this channel (Fisher-Yates)
		for (int i=0; i<n; i++) y[i] = x[i];
		for (int i=n-1; i>0; i--) std::swap( y[i] , y[ rand_index( rng , i + 1 ) ] );
		continue;
	      }
	    for (int k=1; k<=kmax; k++)
	      {
		const double a = common ? phi[k] : 2.0 * M_PI * runif( rng );
		const double c = std::cos( a ) , s = std::sin( a );
		const double re = bf->X[k][0] , im = bf->X[k][1];
		bf->X[k][0] = re * c - im * s;
		bf->X[k][1] = re * s + im * c;
	      }
	    fftw_execute( bf->inv );
	    const double inv = 1.0 / n;
	    for (int i=0; i<n; i++) y[i] = bf->x[i] * inv;
	  }

	if ( ! iaaft ) continue;

	//
	// Multivariate IAAFT (Schreiber & Schmitz 2000, "Iterative multivariate surrogates").  State after
	// initialization is a rank-remap stage x (exact marginals).  Each
	// iteration: (b) Fourier step y = F^-1[ A_m e^{i(rho_m + alpha_k)} ]
	// with original amplitudes A_m, original phases rho_m and one common
	// rotation alpha_k per frequency chosen to minimise the change from
	// x; then (a) rank remap x = remap(y).  Inter-channel phase
	// differences of y equal the data's exactly.  The returned stage is x
	// (default) or y (exact_spectrum).
	//

	std::vector<std::pair<double,int> > ord( n );
	std::vector<std::vector<double> > cur( nf , std::vector<double>( 2 * ( n/2 + 1 ) ) );
	std::vector<std::vector<double> > ystage( ip.exact_spectrum ? nf : 0 , std::vector<double>( n ) );

	// (a) rank remap of out -> exact marginals
	auto remap = [&]( void ) {
	  for (int f=0; f<nf; f++)
	    {
	      double * y = &out.X[f][blk.start];
	      for (int i=0; i<n; i++) ord[i] = std::make_pair( y[i] , i );
	      std::sort( ord.begin() , ord.end() );
	      for (int i=0; i<n; i++) y[ ord[i].second ] = osort[f][i];
	    }
	};

	if ( ! shuffle_init ) remap();   // common-phase surrogate -> first rank-remap stage

	// discrepancy: raw L2 distance between Fourier stage and preceding
	// remap stage, scaled by the pooled feature variance (a constant), so
	// it is the norm in which the weighted Fourier step and the remap are
	// exact projections (hence non-increasing for weighted=true)
	double vsum = 0;
	for (int f=0; f<nf; f++) vsum += fsd[f] * fsd[f];
	if ( ! ( vsum > 0 ) ) vsum = 1;

	double dprev = std::numeric_limits<double>::max();
	bool have_y = false;

	for (int it=0; it<ip.max_iter; it++)
	  {
	    // (b) Fourier step from the current rank-remap stage
	    for (int f=0; f<nf; f++)
	      {
		const double * y = &out.X[f][blk.start];
		for (int i=0; i<n; i++) bf->x[i] = y[i];
		fftw_execute( bf->fwd );
		for (int k=0; k<=n/2; k++) { cur[f][2*k] = bf->X[k][0]; cur[f][2*k+1] = bf->X[k][1]; }
	      }

	    std::vector<double> rot_c( n/2 + 1 , 1.0 ) , rot_s( n/2 + 1 , 0.0 );
	    for (int k=1; k<=kmax; k++)
	      {
		// weighted:   z = sum_m S_m conj(O_m)             (min sum_m |S_m - O_m e^{i a}|^2)
		// unweighted: z = sum_m e^{i(psi_m - rho_m)}      (eq. 20: min sum_m |e^{i psi} - e^{i(rho + a)}|^2)
		double zr = 0 , zi = 0;
		for (int f=0; f<nf; f++)
		  {
		    const double sr = cur[f][2*k] , si = cur[f][2*k+1];
		    const double or_ = ospec[f][2*k] , oi = ospec[f][2*k+1];
		    double pr = sr * or_ + si * oi , pim = si * or_ - sr * oi;
		    if ( ! ip.weighted )
		      {
			const double w = std::sqrt( ( sr * sr + si * si ) * ( or_ * or_ + oi * oi ) );
			if ( w <= 0 ) continue;
			pr /= w; pim /= w;
		      }
		    zr += pr; zi += pim;
		  }
		const double mod = std::sqrt( zr * zr + zi * zi );
		if ( mod > 0 ) { rot_c[k] = zr / mod; rot_s[k] = zi / mod; }
	      }

	    double d = 0;
	    for (int f=0; f<nf; f++)
	      {
		for (int k=0; k<=n/2; k++)
		  {
		    const double or_ = ospec[f][2*k] , oi = ospec[f][2*k+1];
		    if ( k >= 1 && k <= kmax )
		      {
			bf->X[k][0] = or_ * rot_c[k] - oi * rot_s[k];
			bf->X[k][1] = or_ * rot_s[k] + oi * rot_c[k];
		      }
		    else { bf->X[k][0] = or_; bf->X[k][1] = oi; }
		  }
		fftw_execute( bf->inv );
		double * y = &out.X[f][blk.start];
		const double inv = 1.0 / n;
		double df = 0;
		for (int i=0; i<n; i++)
		  {
		    const double v = bf->x[i] * inv;
		    df += ( v - y[i] ) * ( v - y[i] );
		    y[i] = v;
		  }
		d += df;
		if ( ip.exact_spectrum ) for (int i=0; i<n; i++) ystage[f][i] = y[i];
	      }
	    d = std::sqrt( d / ( (double)n * vsum ) );
	    if ( trace ) trace->disc[b].push_back( d );
	    have_y = true;

	    // (a) rank remap
	    remap();

	    if ( ip.converge && ! ( d < dprev ) ) break;
	    if ( ip.tol > 0 && dprev < std::numeric_limits<double>::max() && dprev - d <= ip.tol * dprev ) break;
	    dprev = d;
	  }

	if ( ip.exact_spectrum && have_y )
	  for (int f=0; f<nf; f++)
	    for (int i=0; i<n; i++) out.X[f][blk.start+i] = ystage[f][i];
      }

    for (std::map<int,block_fft_t*>::iterator pi = plans.begin(); pi != plans.end(); ++pi)
      delete pi->second;
  }


  // ------------------------------------------------------------------
  //
  // Scores
  //
  // ------------------------------------------------------------------

  double score_kl( double po , double pn )
  {
    if ( ! ( po > pn ) ) return 0;
    if ( pn <= 0 || pn >= 1 ) return std::numeric_limits<double>::infinity();
    double s = 0;
    if ( po > 0 ) s += po * std::log( po / pn );
    if ( po < 1 ) s += ( 1 - po ) * std::log( ( 1 - po ) / ( 1 - pn ) );
    return s;
  }

  double score_cdf( double po , double pn )
  {
    return po > pn ? po - pn : 0;
  }


  // ------------------------------------------------------------------
  //
  // Distinct occurrences
  //
  // ------------------------------------------------------------------

  void greedy_events( const std::vector<double> & d ,
		      const windows_t & w ,
		      int zone ,
		      double rmax ,
		      const std::vector<char> * skip ,
		      std::vector<event_t> & ev )
  {
    ev.clear();
    const size_t nw = w.size();
    std::vector<std::pair<double,size_t> > idx;
    for (size_t i=0; i<nw; i++)
      {
	if ( skip && (*skip)[i] ) continue;
	if ( d[i] <= rmax ) idx.push_back( std::make_pair( d[i] , i ) );
      }
    // ties broken by window index: deterministic
    std::sort( idx.begin() , idx.end() );

    std::vector<char> blocked( nw , 0 );
    for (size_t k=0; k<idx.size(); k++)
      {
	const size_t i = idx[k].second;
	if ( blocked[i] ) continue;
	event_t e; e.d = idx[k].first; e.win = i;
	ev.push_back( e );
	const int b = w.block[i];
	const size_t t = w.start[i];
	blocked[i] = 1;
	for (size_t j=i; j-- > 0; )
	  {
	    if ( w.block[j] != b || t - w.start[j] >= (size_t)zone ) break;
	    blocked[j] = 1;
	  }
	for (size_t j=i+1; j<nw; j++)
	  {
	    if ( w.block[j] != b || w.start[j] - t >= (size_t)zone ) break;
	    blocked[j] = 1;
	  }
      }
  }


  // ------------------------------------------------------------------
  //
  // Ranking statistics
  //
  // ------------------------------------------------------------------

  std::string select_label( select_t s )
  {
    return s == SELECT_RECUR ? "recur" : "enrich";
  }

  bool parse_select( const std::string & s , select_t * x )
  {
    if ( s == "recur" ) { *x = SELECT_RECUR; return true; }
    if ( s == "enrich" ) { *x = SELECT_ENRICH; return true; }
    return false;
  }

  std::string score_label( score_t s )
  {
    switch ( s ) {
    case SCORE_CDF : return "cdf";
    case SCORE_EXCESS : return "excess";
    case SCORE_LOGFOLD : return "logfold";
    case SCORE_SOFT : return "soft";
    default : return "kl";
    }
  }

  bool parse_score( const std::string & s , score_t * x )
  {
    if ( s == "kl" || s == "KL" ) { *x = SCORE_KL; return true; }
    if ( s == "cdf" || s == "CDF" ) { *x = SCORE_CDF; return true; }
    if ( s == "excess" ) { *x = SCORE_EXCESS; return true; }
    if ( s == "logfold" ) { *x = SCORE_LOGFOLD; return true; }
    if ( s == "soft" ) { *x = SCORE_SOFT; return true; }
    return false;
  }

  stats_t grid_t::stats( int g , double pc ) const
  {
    stats_t st;
    if ( g < 0 || g >= (int)thr.size() ) return st;
    const double R = nreps > 0 ? nreps : 1;
    st.radius = thr[g];
    st.n_obs = n_obs;
    st.c_obs = obs_win[g];
    st.ev_obs = obs_ev[g];
    st.blk_obs = obs_blk[g];
    st.n_null = n_null;
    st.c_null = null_win[g];
    st.ev_null_mean = null_ev_s[g] / R;
    const double var = nreps > 1 ? ( null_ev_ss[g] - null_ev_s[g] * null_ev_s[g] / R ) / ( R - 1 ) : 0;
    st.ev_null_sd = var > 0 ? std::sqrt( var ) : 0;
    st.p_obs = n_obs > 0 ? st.c_obs / n_obs : 0;
    st.p_null = ( st.c_null + pc ) / ( n_null + 2.0 * pc );
    st.fold = st.p_null > 0 ? st.p_obs / st.p_null : 0;
    st.logfold = std::log2( ( ( st.c_obs + pc ) / ( n_obs + 2.0 * pc ) ) / st.p_null );
    st.kl = score_kl( st.p_obs , st.p_null );
    st.cdf = score_cdf( st.p_obs , st.p_null );
    st.excess = st.ev_obs - st.ev_null_mean;
    st.event_fold = st.ev_obs / ( ( null_ev_s[g] + pc ) / R );
    // triangular kernel: sum_{d<=r} (1 - d/r) = count - dsum / r
    double ko , kn;
    if ( thr[g] > 0 )
      {
	ko = obs_win[g] - obs_dsum[g] / thr[g];
	kn = null_win[g] - null_dsum[g] / thr[g];
      }
    else { ko = obs_win[g]; kn = null_win[g]; }
    st.soft_obs = n_obs > 0 ? ko / n_obs : 0;
    st.soft_null = ( kn + pc ) / ( n_null + 2.0 * pc );
    st.soft = std::log2( ( ( ko + pc ) / ( n_obs + 2.0 * pc ) ) / st.soft_null );
    return st;
  }

  double score_value( const stats_t & st , score_t s )
  {
    switch ( s ) {
    case SCORE_CDF : return st.cdf;
    case SCORE_EXCESS : return st.excess;
    case SCORE_LOGFOLD : return st.logfold;
    case SCORE_SOFT : return st.soft;
    default : return st.kl;
    }
  }


  // ------------------------------------------------------------------
  //
  // Evaluation driver (discovery / evaluation / application)
  //
  // ------------------------------------------------------------------

  namespace {

    typedef std::chrono::steady_clock clk_t;

    inline double since( clk_t::time_point t0 )
    {
      return std::chrono::duration<double>( clk_t::now() - t0 ).count();
    }

    struct cand_t {
      template_t Q;
      long seed;                    // seed window, -1 if none
      grid_t G;
      std::vector<event_t> obs_events;
      int    best;
      double best_score;
      cand_t() : seed(-1), best(-1), best_score(0) { }
    };

    // one template length: its windows, distance engine and candidates;
    // the engine reads the shared 'work' series
    struct dctx_t {
      int m;
      double rec_r;                 // select=recur: radius relative to D_ref
      windows_t W;
      distance_engine_t * eng;
      std::vector<cand_t> C;
      std::vector<int> item;        // evaluate(): original item index of each candidate
      dctx_t() : m(0), rec_r(0), eng(NULL) { }
      ~dctx_t() { if ( eng ) delete eng; }
    };

    inline int grid_bin( const std::vector<double> & thr , double d )
    {
      return (int)( std::lower_bound( thr.begin() , thr.end() , d ) - thr.begin() );
    }

    void cumulate( std::vector<double> & v , int G , int S )
    {
      for (int g=1; g<G; g++) for (int s=0; s<S; s++) v[g*S+s] += v[(g-1)*S+s];
    }

    void seed_zone( const windows_t & W , long seed , std::vector<char> & self )
    {
      self.assign( W.size() , 0 );
      if ( seed < 0 ) return;
      const int b = W.block[seed];
      const size_t t0 = W.start[seed];
      // windows are ordered by block/start: scan outwards
      for (long i=seed; i>=0 && W.block[i]==b && t0 - W.start[i] < (size_t)W.m; i--) self[i] = 1;
      for (size_t i=seed; i<W.size() && W.block[i]==b && W.start[i] - t0 < (size_t)W.m; i++) self[i] = 1;
    }

    void observed_pass( cand_t & c , distance_engine_t & eng , const series_t & s ,
			const windows_t & W , const options_t & opt , timing_t * tm )
    {
      const int S = opt.nstrata;
      std::vector<double> d;
      clk_t::time_point t0 = clk_t::now();
      eng.profile( c.Q , d );
      if ( tm ) { tm->profile += since( t0 ); tm->n_profiles++; tm->n_dist += W.size(); }
      t0 = clk_t::now();

      std::vector<char> self;
      seed_zone( W , c.seed , self );

      grid_t & G = c.G;

      // template-specific background scale: median distance to all
      // (non-seed-zone) observed windows
      std::vector<double> ds;
      ds.reserve( W.size() );
      for (size_t i=0; i<W.size(); i++) if ( ! self[i] ) ds.push_back( d[i] );
      G.dref = 0;
      if ( ! ds.empty() )
	{
	  std::nth_element( ds.begin() , ds.begin() + ds.size() / 2 , ds.end() );
	  G.dref = ds[ ds.size() / 2 ];
	}

      if ( G.thr.empty() && opt.select == SELECT_RECUR )
	{
	  // provisional single radius at the template's median distance: the
	  // distinct occurrences up to D_ref (in ascending distance) give the
	  // relative k-NN distances used to set the recurrence radius
	  if ( G.dref > 0 ) G.thr.push_back( G.dref );
	}
      else if ( G.thr.empty() )
	{
	  std::sort( ds.begin() , ds.end() );
	  const int NG = std::max( 1 , opt.ngrid );
	  for (int g=0; g<NG && ! ds.empty(); g++)
	    {
	      const double p = NG == 1 ? opt.pmax : opt.pmin * std::pow( opt.pmax / opt.pmin , (double)g / ( NG - 1 ) );
	      long k = (long)std::ceil( p * ds.size() );
	      if ( k < 1 ) k = 1;
	      if ( k > (long)ds.size() ) k = ds.size();
	      const double t = ds[k-1];
	      if ( G.thr.empty() || t > G.thr.back() ) G.thr.push_back( t );
	    }
	}

      const int NG = G.thr.size();
      G.S = S;
      G.obs_win.assign( NG , 0 ); G.obs_dsum.assign( NG , 0 );
      G.obs_ev.assign( NG , 0 ); G.obs_blk.assign( NG , 0 );
      G.null_win.assign( NG , 0 ); G.null_dsum.assign( NG , 0 );
      G.null_ev_s.assign( NG , 0 ); G.null_ev_ss.assign( NG , 0 );
      G.s_n.assign( S , 0 ); G.s_n_null.assign( S , 0 );
      G.s_obs_win.assign( NG * S , 0 ); G.s_obs_ev.assign( NG * S , 0 );
      G.s_null_win.assign( NG * S , 0 ); G.s_null_ev.assign( NG * S , 0 );
      G.n_obs = 0; G.n_null = 0; G.nreps = 0;

      if ( NG > 0 )
	{
	  for (size_t i=0; i<W.size(); i++)
	    {
	      if ( self[i] ) continue;
	      const int st = s.blocks[ W.block[i] ].stratum;
	      G.n_obs++;
	      G.s_n[st]++;
	      const int g = grid_bin( G.thr , d[i] );
	      if ( g < NG ) { G.obs_win[g]++; G.obs_dsum[g] += d[i]; G.s_obs_win[g*S+st]++; }
	    }
	  cumulate( G.obs_win , NG , 1 );
	  cumulate( G.obs_dsum , NG , 1 );
	  cumulate( G.s_obs_win , NG , S );

	  greedy_events( d , W , W.m , G.thr.back() , c.seed >= 0 ? &self : NULL , c.obs_events );
	  std::set<int> blks;
	  size_t k = 0;
	  for (int g=0; g<NG; g++)
	    {
	      while ( k < c.obs_events.size() && c.obs_events[k].d <= G.thr[g] )
		{
		  blks.insert( W.block[ c.obs_events[k].win ] );
		  const int st = s.blocks[ W.block[ c.obs_events[k].win ] ].stratum;
		  G.s_obs_ev[g*S+st]++;
		  ++k;
		}
	      G.obs_ev[g] = k;
	      G.obs_blk[g] = blks.size();
	    }
	  cumulate( G.s_obs_ev , NG , S );
	}
      if ( tm ) tm->counting += since( t0 );
    }

    void null_pass( cand_t & c , distance_engine_t & eng , const series_t & s ,
		    const windows_t & W , const options_t & opt , timing_t * tm )
    {
      grid_t & G = c.G;
      const int NG = G.thr.size();
      const int S = opt.nstrata;
      G.nreps++;
      G.n_null += W.size();
      if ( NG == 0 ) return;
      std::vector<double> d;
      clk_t::time_point t0 = clk_t::now();
      eng.profile( c.Q , d );
      if ( tm ) { tm->profile += since( t0 ); tm->n_profiles++; tm->n_dist += W.size(); }
      t0 = clk_t::now();

      std::vector<double> hw( NG , 0 ) , hd( NG , 0 ) , hsw( NG * S , 0 );
      for (size_t i=0; i<W.size(); i++)
	{
	  const int st = s.blocks[ W.block[i] ].stratum;
	  G.s_n_null[st]++;
	  const int g = grid_bin( G.thr , d[i] );
	  if ( g < NG ) { hw[g]++; hd[g] += d[i]; hsw[g*S+st]++; }
	}
      cumulate( hw , NG , 1 ); cumulate( hd , NG , 1 ); cumulate( hsw , NG , S );
      for (int g=0; g<NG; g++) { G.null_win[g] += hw[g]; G.null_dsum[g] += hd[g]; }
      for (int i=0; i<NG*S; i++) G.s_null_win[i] += hsw[i];

      std::vector<event_t> ev;
      greedy_events( d , W , W.m , G.thr.back() , NULL , ev );
      std::vector<double> he( NG , 0 ) , hse( NG * S , 0 );
      for (size_t e=0; e<ev.size(); e++)
	{
	  const int g = grid_bin( G.thr , ev[e].d );
	  if ( g < NG ) { he[g]++; hse[ g*S + s.blocks[ W.block[ ev[e].win ] ].stratum ]++; }
	}
      cumulate( he , NG , 1 ); cumulate( hse , NG , S );
      for (int g=0; g<NG; g++) { G.null_ev_s[g] += he[g]; G.null_ev_ss[g] += he[g] * he[g]; }
      for (int i=0; i<NG*S; i++) G.s_null_ev[i] += hse[i];
      if ( tm ) tm->counting += since( t0 );
    }

    std::mt19937_64 realization_rng( uint64_t seed , int r )
    {
      std::seed_seq sq{ (uint32_t)( seed & 0xffffffffu ) , (uint32_t)( seed >> 32 ) , (uint32_t)r , 0x6d6f7469u };
      return std::mt19937_64( sq );
    }

    // observed pass, then nreps null realizations; each realization is
    // generated once and shared by every context (duration) and candidate
    void run_passes( const series_t & obs , series_t & work ,
		     std::vector<dctx_t*> & ctx , const options_t & opt ,
		     null_method_t null , timing_t * tm )
    {
      clk_t::time_point t0 = clk_t::now();
      work = obs;
      for (size_t k=0; k<ctx.size(); k++)
	{
	  clk_t::time_point t1 = clk_t::now();
	  ctx[k]->eng->prepare();
	  if ( tm ) tm->prepare += since( t1 );
	  for (size_t i=0; i<ctx[k]->C.size(); i++)
	    observed_pass( ctx[k]->C[i] , *ctx[k]->eng , obs , ctx[k]->W , opt , tm );
	}

      for (int r=1; r<=opt.nreps; r++)
	{
	  std::mt19937_64 rng = realization_rng( opt.seed , r );
	  clk_t::time_point t1 = clk_t::now();
	  make_surrogate( obs , work , null , rng , opt.iaaft );
	  if ( tm ) tm->surrogate += since( t1 );
	  for (size_t k=0; k<ctx.size(); k++)
	    {
	      t1 = clk_t::now();
	      ctx[k]->eng->prepare();
	      if ( tm ) tm->prepare += since( t1 );
	      for (size_t i=0; i<ctx[k]->C.size(); i++)
		null_pass( ctx[k]->C[i] , *ctx[k]->eng , work , ctx[k]->W , opt , tm );
	    }
	}

      // leave the engines prepared on the observed data
      t0 = clk_t::now();
      work = obs;
      for (size_t k=0; k<ctx.size(); k++) ctx[k]->eng->prepare();
      if ( tm ) tm->prepare += since( t0 );
    }

    // fraction of the smaller occurrence set matched (interval overlap
    // of at least half the shorter window) in the other set
    double occurrence_overlap( const std::vector<std::pair<size_t,int> > & a ,
			       const std::vector<std::pair<size_t,int> > & b )
    {
      if ( a.empty() || b.empty() ) return 0;
      const std::vector<std::pair<size_t,int> > & x = a.size() <= b.size() ? a : b;
      const std::vector<std::pair<size_t,int> > & y = a.size() <= b.size() ? b : a;
      long hit = 0;
      size_t j0 = 0;
      for (size_t i=0; i<x.size(); i++)
	{
	  const size_t xs = x[i].first , xe = xs + x[i].second;
	  while ( j0 < y.size() && y[j0].first + y[j0].second <= xs ) ++j0;
	  for (size_t j=j0; j<y.size() && y[j].first < xe; j++)
	    {
	      const size_t ys = y[j].first , ye = ys + y[j].second;
	      const size_t ov = std::min( xe , ye ) - std::max( xs , ys );
	      if ( 2 * ov >= (size_t)std::min( x[i].second , y[j].second ) ) { ++hit; break; }
	    }
	}
      return (double)hit / x.size();
    }

    void final_occurrences( motif_result_t & r , distance_engine_t & eng ,
			    const series_t & s , const windows_t & W , timing_t * tm )
    {
      clk_t::time_point t0 = clk_t::now();
      std::vector<double> d;
      eng.profile( r.def.q , d );
      greedy_events( d , W , W.m , r.def.radius , NULL , r.occ );
      std::set<int> blks;
      std::vector<char> cov( s.n() , 0 );
      double sd = 0;
      for (size_t e=0; e<r.occ.size(); e++)
	{
	  blks.insert( W.block[ r.occ[e].win ] );
	  sd += r.occ[e].d;
	  const size_t t = W.start[ r.occ[e].win ];
	  for (int i=0; i<W.m; i++) cov[t+i] = 1;
	}
      long nc = 0;
      for (size_t i=0; i<cov.size(); i++) nc += cov[i];
      r.nblocks = blks.size();
      r.coverage = s.n() ? (double)nc / s.n() : 0;
      r.mean_dist = r.occ.empty() ? 0 : sd / r.occ.size();
      if ( tm ) tm->final_ += since( t0 );
    }

  }


  std::vector<motif_result_t> discover( const series_t & obs ,
					const options_t & opt ,
					const std::vector<int> & ms ,
					std::vector<run_stats_t> * stats ,
					timing_t * tm )
  {
    clk_t::time_point tall = clk_t::now();
    std::vector<motif_result_t> res;
    if ( opt.nstrata < 1 ) throw std::runtime_error( "motif: nstrata < 1" );
    if ( stats ) stats->assign( ms.size() , run_stats_t() );

    series_t work = obs;
    std::vector<dctx_t*> ctx;

    for (size_t di=0; di<ms.size(); di++)
      {
	const int m = ms[di];
	if ( m < 2 ) throw std::runtime_error( "motif: window must span at least 2 samples" );
	dctx_t * c = new dctx_t;
	ctx.push_back( c );
	c->m = m;
	c->W = make_windows( obs , m , opt.stride );
	if ( stats ) { (*stats)[di].m = m; (*stats)[di].nwin = c->W.size(); }
	if ( c->W.size() == 0 ) continue;
	c->eng = new distance_engine_t( &work , &c->W , opt.weights , opt.dist );
	if ( stats ) { (*stats)[di].dist_fft = c->eng->method() == DIST_FFT; (*stats)[di].fft_len = c->eng->fft_size(); }

	// candidate sampling: uniform over eligible windows, without replacement
	std::mt19937_64 rng0 = realization_rng( opt.seed , -1 - (int)di );
	std::vector<size_t> pool( c->W.size() );
	for (size_t i=0; i<pool.size(); i++) pool[i] = i;
	const size_t nc = std::min( (size_t)std::max( opt.ncand , 0 ) , pool.size() );
	for (size_t i=0; i<nc; i++)
	  std::swap( pool[i] , pool[ i + rand_index( rng0 , pool.size() - i ) ] );
	c->C.resize( nc );
	for (size_t i=0; i<nc; i++)
	  {
	    c->C[i].seed = pool[i];
	    c->C[i].Q = extract_template( obs , c->W.start[ pool[i] ] , m );
	  }
	if ( stats ) (*stats)[di].ncand = nc;
      }

    // drop contexts without windows
    std::vector<dctx_t*> act;
    for (size_t k=0; k<ctx.size(); k++) if ( ctx[k]->eng ) act.push_back( ctx[k] );

    const bool recur = opt.select == SELECT_RECUR;

    // recurrence selection uses the observed data only: surrogates are
    // generated afterwards, for the selected motifs alone
    if ( recur )
      {
	options_t o0 = opt;
	o0.nreps = 0;
	run_passes( obs , work , act , o0 , opt.null , tm );

	// recurrence radius, per duration, relative to each template's D_ref:
	// fixed (rec_r > 0) or automatic (rec_r <= 0): the median, over the
	// sampled candidates, of rho_k = d_k / D_ref, the relative distance of
	// a candidate's k-th distinct occurrence (k = min_occ); i.e. the
	// radius at which a typical candidate in this recording recurs k times
	const int kk = std::max( 1 , opt.min_occ );
	for (size_t di=0; di<ctx.size(); di++)
	  {
	    dctx_t & c = *ctx[di];
	    if ( ! c.eng ) continue;
	    double rr = opt.rec_r;
	    if ( ! ( rr > 0 ) )
	      {
		std::vector<double> rho;
		for (size_t i=0; i<c.C.size(); i++)
		  {
		    const cand_t & k = c.C[i];
		    if ( ! ( k.G.dref > 0 ) ) continue;
		    rho.push_back( (int)k.obs_events.size() >= kk ? k.obs_events[kk-1].d / k.G.dref : 1.0 );
		  }
		if ( rho.empty() ) rr = 0.25;
		else
		  {
		    std::nth_element( rho.begin() , rho.begin() + rho.size() / 2 , rho.end() );
		    rr = rho[ rho.size() / 2 ];
		  }
	      }
	    c.rec_r = rr;
	    if ( stats ) (*stats)[di].rec_r = rr;
	    for (size_t i=0; i<c.C.size(); i++)
	      {
		cand_t & k = c.C[i];
		k.G.thr.clear();
		if ( k.G.dref > 0 ) k.G.thr.push_back( rr * k.G.dref );
	      }
	  }
	// observed counts at the recurrence radius
	run_passes( obs , work , act , o0 , opt.null , tm );
      }
    else
      run_passes( obs , work , act , opt , opt.null , tm );

    clk_t::time_point t0 = clk_t::now();
    for (size_t di=0; di<ctx.size(); di++)
      {
	dctx_t & c = *ctx[di];
	if ( ! c.eng ) continue;
	const int m = c.m;

	// radius selection, subject to support constraints
	std::vector<std::pair<double,size_t> > ranked;
	for (size_t i=0; i<c.C.size() && recur; i++)
	  {
	    // recurrence: distinct occurrences within the relative radius;
	    // ties broken by mean (window) distance relative to the radius
	    cand_t & k = c.C[i];
	    if ( k.G.size() != 1 ) continue;
	    const stats_t st = k.G.stats( 0 , opt.pc );
	    if ( st.ev_obs < opt.min_occ ) continue;
	    if ( st.blk_obs < opt.min_blocks ) continue;
	    const double rel = k.G.obs_win[0] > 0 && k.G.thr[0] > 0 ? k.G.obs_dsum[0] / k.G.obs_win[0] / k.G.thr[0] : 1;
	    k.best = 0;
	    k.best_score = st.ev_obs;
	    ranked.push_back( std::make_pair( - ( st.ev_obs + 0.5 * ( 1 - rel ) ) , i ) );
	  }
	for (size_t i=0; i<c.C.size() && ! recur; i++)
	  {
	    cand_t & k = c.C[i];
	    for (int g=0; g<k.G.size(); g++)
	      {
		const stats_t st = k.G.stats( g , opt.pc );
		if ( st.ev_obs < opt.min_occ ) continue;
		if ( st.blk_obs < opt.min_blocks ) continue;
		if ( ! ( st.p_obs > st.p_null ) || st.fold < opt.min_fold ) continue;
		const double sc = score_value( st , opt.score );
		if ( k.best == -1 || sc > k.best_score ) { k.best = g; k.best_score = sc; }
	      }
	    if ( k.best != -1 && k.best_score > 0 )
	      ranked.push_back( std::make_pair( -k.best_score , i ) );
	  }
	std::sort( ranked.begin() , ranked.end() );
	if ( stats ) (*stats)[di].npass = ranked.size();

	// greedy consolidation on occurrence-set overlap
	std::vector<size_t> reps;
	std::vector<int> nred;
	std::vector<std::vector<std::pair<size_t,int> > > rep_occ;
	for (size_t k=0; k<ranked.size(); k++)
	  {
	    const cand_t & cd = c.C[ ranked[k].second ];
	    std::vector<std::pair<size_t,int> > occ;
	    for (size_t e=0; e<cd.obs_events.size() && cd.obs_events[e].d <= cd.G.thr[cd.best]; e++)
	      occ.push_back( std::make_pair( c.W.start[ cd.obs_events[e].win ] , m ) );
	    occ.push_back( std::make_pair( c.W.start[ cd.seed ] , m ) );
	    std::sort( occ.begin() , occ.end() );
	    int found = -1;
	    for (size_t j=0; j<reps.size(); j++)
	      if ( occurrence_overlap( occ , rep_occ[j] ) >= opt.redund ) { found = j; break; }
	    if ( found != -1 ) { nred[found]++; continue; }
	    if ( (int)reps.size() >= opt.top ) continue;
	    reps.push_back( ranked[k].second );
	    nred.push_back( 0 );
	    rep_occ.push_back( occ );
	  }
	if ( tm ) tm->select += since( t0 );

	for (size_t j=0; j<reps.size(); j++)
	  {
	    const cand_t & cd = c.C[ reps[j] ];
	    motif_result_t r;
	    r.discovered = true;
	    r.nred = nred[j];
	    r.seed_win = cd.seed;
	    r.def.q = cd.Q;
	    r.grid = cd.G;
	    r.g = cd.best;
	    r.st = cd.G.stats( cd.best , opt.pc );
	    r.score = cd.best_score;
	    r.def.radius = cd.G.thr[ cd.best ];
	    r.has_null = ! recur;
	    final_occurrences( r , *c.eng , obs , c.W , tm );
	    res.push_back( r );
	  }
	t0 = clk_t::now();
      }

    for (size_t k=0; k<ctx.size(); k++) delete ctx[k];

    // recurrence: enrichment of the selected motifs at their radius
    // (reported, not used for selection)
    if ( recur && opt.nreps > 0 && ! res.empty() )
      {
	std::vector<eval_item_t> items( res.size() );
	for (size_t k=0; k<res.size(); k++)
	  {
	    items[k].q = res[k].def.q;
	    items[k].thr.assign( 1 , res[k].def.radius );
	    items[k].seed_win = res[k].seed_win;
	  }
	timing_t t2;
	std::vector<grid_t> G = evaluate( obs , items , opt , opt.null , tm ? &t2 : NULL );
	if ( tm )
	  {
	    tm->surrogate += t2.surrogate; tm->prepare += t2.prepare; tm->profile += t2.profile;
	    tm->counting += t2.counting; tm->n_profiles += t2.n_profiles; tm->n_dist += t2.n_dist;
	  }
	for (size_t k=0; k<res.size(); k++)
	  {
	    res[k].grid = G[k];
	    res[k].g = 0;
	    res[k].st = G[k].stats( 0 , opt.pc );
	    res[k].has_null = true;
	  }
      }

    if ( tm ) tm->total += since( tall );
    return res;
  }

  std::vector<motif_result_t> discover( const series_t & obs ,
					const options_t & opt ,
					run_stats_t * stats )
  {
    std::vector<run_stats_t> rs;
    std::vector<motif_result_t> r = discover( obs , opt , std::vector<int>( 1 , opt.m ) , &rs , NULL );
    if ( stats && ! rs.empty() ) *stats = rs[0];
    return r;
  }

  namespace {

    // build contexts for fixed items, run, and (optionally) extract
    // final occurrences at thr[0]
    std::vector<grid_t> evaluate_items( const series_t & obs ,
					const std::vector<eval_item_t> & items ,
					const options_t & opt_ ,
					null_method_t null ,
					timing_t * tm ,
					std::vector<motif_result_t> * finals )
    {
      // fixed templates: an empty item grid is always the prevalence grid
      options_t opt = opt_;
      opt.select = SELECT_ENRICH;
      clk_t::time_point tall = clk_t::now();
      if ( opt.nstrata < 1 ) throw std::runtime_error( "motif: nstrata < 1" );
      std::vector<grid_t> out( items.size() );
      if ( finals ) finals->assign( items.size() , motif_result_t() );

      std::map<int,std::vector<int> > bym;
      for (size_t i=0; i<items.size(); i++)
	{
	  if ( items[i].q.m < 2 || (int)items[i].q.q.size() != obs.nf() )
	    throw std::runtime_error( "motif: template does not match the feature set" );
	  bym[ items[i].q.m ].push_back( i );
	}

      series_t work = obs;
      std::vector<dctx_t*> ctx;
      for (std::map<int,std::vector<int> >::const_iterator mi = bym.begin(); mi != bym.end(); ++mi)
	{
	  dctx_t * c = new dctx_t;
	  c->m = mi->first;
	  c->W = make_windows( obs , c->m , opt.stride );
	  if ( c->W.size() == 0 ) { delete c; continue; }
	  c->eng = new distance_engine_t( &work , &c->W , opt.weights , opt.dist );
	  for (size_t k=0; k<mi->second.size(); k++)
	    {
	      const eval_item_t & it = items[ mi->second[k] ];
	      cand_t cd;
	      cd.Q = it.q;
	      cd.G.thr = it.thr;
	      cd.seed = it.seed_win < (long)c->W.size() ? it.seed_win : -1;
	      c->C.push_back( cd );
	      c->item.push_back( mi->second[k] );
	    }
	  ctx.push_back( c );
	}

      run_passes( obs , work , ctx , opt , null , tm );

      for (size_t k=0; k<ctx.size(); k++)
	for (size_t i=0; i<ctx[k]->C.size(); i++)
	  {
	    const int idx = ctx[k]->item[i];
	    out[idx] = ctx[k]->C[i].G;
	    if ( finals && out[idx].size() > 0 )
	      {
		motif_result_t & r = (*finals)[idx];
		r.def.q = ctx[k]->C[i].Q;
		r.def.radius = out[idx].thr[0];
		r.grid = out[idx];
		r.g = 0;
		r.st = out[idx].stats( 0 , opt.pc );
		r.score = score_value( r.st , opt.score );
		r.has_null = opt.nreps > 0;
		final_occurrences( r , *ctx[k]->eng , obs , ctx[k]->W , tm );
	      }
	  }

      for (size_t k=0; k<ctx.size(); k++) delete ctx[k];
      if ( tm ) tm->total += since( tall );
      return out;
    }

  }

  std::vector<grid_t> evaluate( const series_t & obs ,
				const std::vector<eval_item_t> & items ,
				const options_t & opt ,
				null_method_t null ,
				timing_t * tm )
  {
    return evaluate_items( obs , items , opt , null , tm , NULL );
  }

  std::vector<motif_result_t> apply( const series_t & obs ,
				     const std::vector<motif_def_t> & defs ,
				     const options_t & opt ,
				     timing_t * tm )
  {
    std::vector<eval_item_t> items( defs.size() );
    for (size_t i=0; i<defs.size(); i++)
      {
	items[i].q = defs[i].q;
	items[i].thr.assign( 1 , defs[i].radius );
      }
    std::vector<motif_result_t> res;
    evaluate_items( obs , items , opt , opt.null , tm , &res );
    for (size_t i=0; i<defs.size(); i++) res[i].def.id = defs[i].id;
    return res;
  }


  // ------------------------------------------------------------------
  //
  // Surrogate diagnostics
  //
  // ------------------------------------------------------------------

  diag_t describe( const series_t & s , int maxlag , int seglen , int envw )
  {
    diag_t D;
    const int nf = s.nf();
    const size_t n = s.n();

    int cand_lags[] = { 1 , 2 , 5 , 10 , 20 , 50 , 100 , 200 };
    for (int l : cand_lags) if ( l < seglen ) D.lags.push_back( l );

    // octave bands (cycles/sample) from Nyquist down to ~2 bins
    for (double hi = 0.5; hi > 2.0 / seglen; hi /= 2)
      { D.band_hi.push_back( hi ); D.band_lo.push_back( hi / 2 ); }
    std::reverse( D.band_lo.begin() , D.band_lo.end() );
    std::reverse( D.band_hi.begin() , D.band_hi.end() );
    const int NB = D.band_lo.size();

    D.f.resize( nf );
    D.p.assign( nf , std::vector<diag_pair_t>( nf ) );

    std::vector<double> mu( nf ) , sd( nf );

    // marginals
    for (int f=0; f<nf; f++)
      {
	const std::vector<double> & x = s.X[f];
	long double m1 = 0;
	for (size_t i=0; i<n; i++) m1 += x[i];
	const double m = n ? (double)( m1 / n ) : 0;
	long double m2 = 0 , m3 = 0 , m4 = 0;
	for (size_t i=0; i<n; i++) { const double e = x[i] - m; m2 += e*e; m3 += e*e*e; m4 += e*e*e*e; }
	const double v = n ? (double)( m2 / n ) : 0;
	diag_feature_t & F = D.f[f];
	F.mean = m;
	F.sd = std::sqrt( v );
	F.skew = v > 0 ? (double)( m3 / n ) / std::pow( v , 1.5 ) : 0;
	F.kurt = v > 0 ? (double)( m4 / n ) / ( v * v ) - 3.0 : 0;
	std::vector<double> y = x;
	std::sort( y.begin() , y.end() );
	F.q05 = n ? y[ (size_t)( 0.05 * ( n - 1 ) ) ] : 0;
	F.q50 = n ? y[ (size_t)( 0.50 * ( n - 1 ) ) ] : 0;
	F.q95 = n ? y[ (size_t)( 0.95 * ( n - 1 ) ) ] : 0;
	mu[f] = m; sd[f] = F.sd;

	// ACF, pooled within blocks
	F.acf.assign( D.lags.size() , 0 );
	for (size_t li=0; li<D.lags.size(); li++)
	  {
	    const int l = D.lags[li];
	    long double num = 0; long cnt = 0;
	    for (size_t b=0; b<s.blocks.size(); b++)
	      {
		const block_t & B = s.blocks[b];
		for (int i=0; i+l<B.len; i++) { num += ( x[B.start+i] - m ) * ( x[B.start+i+l] - m ); ++cnt; }
	      }
	    F.acf[li] = cnt && v > 0 ? (double)( num / cnt ) / v : 0;
	  }
      }

    // local SD (envelope) and squared deviations, within blocks
    std::vector<std::vector<double> > env( nf , std::vector<double>( n , 0 ) ) , sq( nf , std::vector<double>( n , 0 ) );
    for (int f=0; f<nf; f++)
      for (size_t b=0; b<s.blocks.size(); b++)
	{
	  const block_t & B = s.blocks[b];
	  const double * x = &s.X[f][B.start];
	  std::vector<long double> P( B.len + 1 , 0 ) , Q( B.len + 1 , 0 );
	  for (int i=0; i<B.len; i++) { P[i+1] = P[i] + x[i]; Q[i+1] = Q[i] + (long double)x[i] * x[i]; }
	  for (int i=0; i<B.len; i++)
	    {
	      const int a = std::max( 0 , i - envw / 2 ) , z = std::min( B.len , i + envw / 2 + 1 );
	      const double k = z - a;
	      const double mm = (double)( ( P[z] - P[a] ) / k );
	      const double vv = (double)( ( Q[z] - Q[a] ) / k ) - mm * mm;
	      env[f][B.start+i] = vv > 0 ? std::sqrt( vv ) : 0;
	      sq[f][B.start+i] = ( x[i] - mu[f] ) * ( x[i] - mu[f] );
	    }
	}

    auto pearson = []( const std::vector<double> & a , const std::vector<double> & b ) {
      const size_t n = a.size();
      long double sa = 0 , sb = 0 , saa = 0 , sbb = 0 , sab = 0;
      for (size_t i=0; i<n; i++) { sa += a[i]; sb += b[i]; saa += a[i]*a[i]; sbb += b[i]*b[i]; sab += a[i]*b[i]; }
      const long double ca = saa - sa*sa/n , cb = sbb - sb*sb/n , cab = sab - sa*sb/n;
      return ca > 0 && cb > 0 ? (double)( cab / std::sqrt( ca * cb ) ) : 0.0;
    };

    // Welch auto/cross spectra (Hann, 50% overlap) within blocks
    const int nbin = seglen / 2 + 1;
    std::vector<std::vector<double> > Pxx( nf , std::vector<double>( nbin , 0 ) );
    std::vector<std::vector<std::vector<double> > > Pxy_re( nf ) , Pxy_im( nf );
    for (int i=0; i<nf; i++) { Pxy_re[i].assign( nf , std::vector<double>( nbin , 0 ) ); Pxy_im[i] = Pxy_re[i]; }
    {
      double * in = (double*)fftw_malloc( sizeof(double) * seglen );
      fftw_complex * out = (fftw_complex*)fftw_malloc( sizeof(fftw_complex) * nbin );
      fftw_plan pl = fftw_plan_dft_r2c_1d( seglen , in , out , FFTW_ESTIMATE );
      std::vector<double> w( seglen );
      for (int i=0; i<seglen; i++) w[i] = 0.5 - 0.5 * std::cos( 2 * M_PI * i / ( seglen - 1 ) );
      std::vector<std::vector<double> > Xr( nf , std::vector<double>( nbin ) ) , Xi = Xr;
      for (size_t b=0; b<s.blocks.size(); b++)
	{
	  const block_t & B = s.blocks[b];
	  for (int o=0; o + seglen <= B.len; o += seglen / 2)
	    {
	      for (int f=0; f<nf; f++)
		{
		  for (int i=0; i<seglen; i++) in[i] = ( s.X[f][B.start+o+i] - mu[f] ) * w[i];
		  fftw_execute( pl );
		  for (int k=0; k<nbin; k++) { Xr[f][k] = out[k][0]; Xi[f][k] = out[k][1]; Pxx[f][k] += out[k][0]*out[k][0] + out[k][1]*out[k][1]; }
		}
	      for (int a=0; a<nf; a++)
		for (int c=a+1; c<nf; c++)
		  for (int k=0; k<nbin; k++)
		    {
		      Pxy_re[a][c][k] += Xr[a][k]*Xr[c][k] + Xi[a][k]*Xi[c][k];
		      Pxy_im[a][c][k] += Xi[a][k]*Xr[c][k] - Xr[a][k]*Xi[c][k];
		    }
	    }
	}
      fftw_destroy_plan( pl ); fftw_free( in ); fftw_free( out );
    }

    auto in_band = [&]( int k , int bi ) {
      const double fq = (double)k / seglen;
      return fq > D.band_lo[bi] && fq <= D.band_hi[bi];
    };

    for (int f=0; f<nf; f++)
      {
	D.f[f].logpow.assign( NB , 0 );
	for (int bi=0; bi<NB; bi++)
	  {
	    double p = 0;
	    for (int k=1; k<nbin; k++) if ( in_band( k , bi ) ) p += Pxx[f][k];
	    D.f[f].logpow[bi] = p > 0 ? std::log10( p ) : -99;
	  }
      }

    for (int a=0; a<nf; a++)
      for (int c=a+1; c<nf; c++)
	{
	  diag_pair_t & P = D.p[a][c];
	  P.r0 = pearson( s.X[a] , s.X[c] );
	  P.env_r = pearson( env[a] , env[c] );
	  P.sq_r = pearson( sq[a] , sq[c] );

	  // cross-correlation over +/- maxlag, pooled within blocks
	  P.xc = 0; P.xlag = 0;
	  for (int l=-maxlag; l<=maxlag; l++)
	    {
	      long double num = 0; long cnt = 0;
	      for (size_t b=0; b<s.blocks.size(); b++)
		{
		  const block_t & B = s.blocks[b];
		  const int i0 = std::max( 0 , -l ) , i1 = std::min( B.len , B.len - l );
		  for (int i=i0; i<i1; i++)
		    { num += ( s.X[a][B.start+i] - mu[a] ) * ( s.X[c][B.start+i+l] - mu[c] ); ++cnt; }
		}
	      const double r = cnt && sd[a] > 0 && sd[c] > 0 ? (double)( num / cnt ) / ( sd[a] * sd[c] ) : 0;
	      if ( std::fabs( r ) > std::fabs( P.xc ) ) { P.xc = r; P.xlag = l; }
	    }

	  P.coh.assign( NB , 0 );
	  for (int bi=0; bi<NB; bi++)
	    {
	      double re = 0 , im = 0 , pa = 0 , pc = 0;
	      for (int k=1; k<nbin; k++)
		if ( in_band( k , bi ) )
		  { re += Pxy_re[a][c][k]; im += Pxy_im[a][c][k]; pa += Pxx[a][k]; pc += Pxx[c][k]; }
	      P.coh[bi] = pa > 0 && pc > 0 ? ( re*re + im*im ) / ( pa * pc ) : 0;
	    }
	}

    return D;
  }

  diag_t average( const std::vector<diag_t> & d )
  {
    if ( d.empty() ) return diag_t();
    diag_t A = d[0];
    const double k = d.size();
    const int nf = A.f.size();
    for (size_t r=1; r<d.size(); r++)
      for (int f=0; f<nf; f++)
	{
	  diag_feature_t & a = A.f[f]; const diag_feature_t & b = d[r].f[f];
	  a.mean += b.mean; a.sd += b.sd; a.skew += b.skew; a.kurt += b.kurt;
	  a.q05 += b.q05; a.q50 += b.q50; a.q95 += b.q95;
	  for (size_t i=0; i<a.acf.size(); i++) a.acf[i] += b.acf[i];
	  for (size_t i=0; i<a.logpow.size(); i++) a.logpow[i] += b.logpow[i];
	  for (int c=f+1; c<nf; c++)
	    {
	      diag_pair_t & p = A.p[f][c]; const diag_pair_t & q = d[r].p[f][c];
	      p.r0 += q.r0; p.xc += q.xc; p.xlag += q.xlag; p.env_r += q.env_r; p.sq_r += q.sq_r;
	      for (size_t i=0; i<p.coh.size(); i++) p.coh[i] += q.coh[i];
	    }
	}
    for (int f=0; f<nf; f++)
      {
	diag_feature_t & a = A.f[f];
	a.mean /= k; a.sd /= k; a.skew /= k; a.kurt /= k; a.q05 /= k; a.q50 /= k; a.q95 /= k;
	for (auto & v : a.acf) v /= k;
	for (auto & v : a.logpow) v /= k;
	for (int c=f+1; c<nf; c++)
	  {
	    diag_pair_t & p = A.p[f][c];
	    p.r0 /= k; p.xc /= k; p.xlag = (int)std::lround( p.xlag / k ); p.env_r /= k; p.sq_r /= k;
	    for (auto & v : p.coh) v /= k;
	  }
      }
    return A;
  }


  // ------------------------------------------------------------------
  //
  // Serialization
  //
  // ------------------------------------------------------------------

  void save_motifs( const std::string & filename , const motif_file_t & mf )
  {
    std::ofstream O( filename.c_str() );
    if ( ! O.good() ) throw std::runtime_error( "motif: could not write " + filename );
    O.precision( 17 );
    const int nf = mf.features.size();
    O << "#LUNA-MOTIF\t1\n";
    O << "SR\t" << mf.sr << "\n";
    O << "NULL\t" << null_label( mf.null ) << "\n";
    O << "NORM\t" << norm_label( mf.norm.method ) << "\n";
    O << "NFEAT\t" << nf << "\n";
    for (int f=0; f<nf; f++)
      O << "FEAT\t" << mf.features[f]
	<< "\t" << ( f < (int)mf.weights.size() ? mf.weights[f] : 1.0 )
	<< "\t" << ( f < (int)mf.norm.logx.size() && mf.norm.logx[f] ? 1 : 0 )
	<< "\t" << mf.norm.center[f]
	<< "\t" << mf.norm.scale[f] << "\n";
    for (size_t k=0; k<mf.motifs.size(); k++)
      {
	const motif_def_t & d = mf.motifs[k];
	O << "MOTIF\t" << d.id << "\t" << d.q.m << "\t" << d.radius << "\n";
	for (int f=0; f<nf; f++)
	  {
	    O << "T\t" << f;
	    for (int i=0; i<d.q.m; i++) O << "\t" << d.q.q[f][i];
	    O << "\n";
	  }
      }
    O << "END\n";
  }

  bool load_motifs( const std::string & filename , motif_file_t * mf , std::string * err )
  {
    std::ifstream I( filename.c_str() );
    if ( ! I.good() ) { *err = "could not open " + filename; return false; }
    *mf = motif_file_t();
    mf->sr = 0;
    mf->null = NULL_MPHASE;
    std::string line;
    int nf = -1;
    bool header = false , end = false;
    while ( std::getline( I , line ) )
      {
	if ( ! line.empty() && line[ line.size()-1 ] == '\r' ) line.erase( line.size()-1 );
	if ( line.empty() ) continue;
	std::istringstream ss( line );
	std::string key;
	ss >> key;
	if ( key == "#LUNA-MOTIF" ) { header = true; continue; }
	if ( ! header ) { *err = "missing #LUNA-MOTIF header"; return false; }
	if ( key == "SR" ) ss >> mf->sr;
	else if ( key == "NULL" ) { std::string v; ss >> v; if ( ! parse_null( v , &mf->null ) ) { *err = "bad NULL"; return false; } }
	else if ( key == "NORM" ) { std::string v; ss >> v; if ( ! parse_norm( v , &mf->norm.method ) ) { *err = "bad NORM"; return false; } }
	else if ( key == "NFEAT" ) ss >> nf;
	else if ( key == "FEAT" )
	  {
	    std::string name; double w, c, s; int lg;
	    if ( ! ( ss >> name >> w >> lg >> c >> s ) ) { *err = "bad FEAT line"; return false; }
	    mf->features.push_back( name );
	    mf->weights.push_back( w );
	    mf->norm.logx.push_back( lg != 0 );
	    mf->norm.center.push_back( c );
	    mf->norm.scale.push_back( s );
	    mf->norm.constant.push_back( false );
	  }
	else if ( key == "MOTIF" )
	  {
	    motif_def_t d;
	    if ( ! ( ss >> d.id >> d.q.m >> d.radius ) || d.q.m < 2 ) { *err = "bad MOTIF line"; return false; }
	    d.q.q.assign( nf < 0 ? 0 : nf , std::vector<double>() );
	    mf->motifs.push_back( d );
	  }
	else if ( key == "T" )
	  {
	    if ( mf->motifs.empty() ) { *err = "T before MOTIF"; return false; }
	    motif_def_t & d = mf->motifs.back();
	    int f;
	    if ( ! ( ss >> f ) || f < 0 || f >= (int)d.q.q.size() ) { *err = "bad T line"; return false; }
	    std::vector<double> & v = d.q.q[f];
	    v.clear();
	    double x;
	    while ( ss >> x ) v.push_back( x );
	    if ( (int)v.size() != d.q.m ) { *err = "template length mismatch in T line"; return false; }
	  }
	else if ( key == "END" ) { end = true; break; }
	else { *err = "unrecognized line: " + key; return false; }
      }
    if ( ! end ) { *err = "truncated file (no END)"; return false; }
    if ( nf < 1 || (int)mf->features.size() != nf ) { *err = "NFEAT/FEAT mismatch"; return false; }
    for (size_t k=0; k<mf->motifs.size(); k++)
      for (int f=0; f<nf; f++)
	if ( (int)mf->motifs[k].q.q[f].size() != mf->motifs[k].q.m ) { *err = "incomplete template for " + mf->motifs[k].id; return false; }
    return true;
  }

}
