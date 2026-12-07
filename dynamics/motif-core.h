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

#ifndef __LUNA_MOTIF_CORE_H__
#define __LUNA_MOTIF_CORE_H__

//
// Statistically enriched motif discovery: computational core.
//
// Nothing in this file knows about EDFs, annotations, param_t or the
// writer.  The input is a set of already-derived, synchronized feature
// series at one common sampling rate, stored as a collection of
// contiguous valid blocks (see series_t).  The Luna command layer
// (dynamics/motif.cpp) builds series_t from an EDF and handles output.
//
// Modules (each independently testable):
//   series_t / norm_t        synchronized block-structured input + scaling
//   windows_t                eligible window index (never spans a block)
//   distance_engine_t        template -> distance profile (direct / FFT)
//   make_surrogate()         null realizations, generated within blocks
//   score_kl() / score_cdf() enrichment statistics
//   greedy_events()          distinct-occurrence extraction (NMS)
//   discover()               candidate sampling / null comparison / radius
//                            optimization / consolidation
//   save_motifs()/load_motifs()  fixed motif definitions for re-application
//

#include <vector>
#include <string>
#include <cstdint>
#include <random>
#include <utility>

namespace motif {

  //
  // Input representation
  //

  // A contiguous run of valid samples (all features valid), within which
  // windows may be placed and surrogates generated.  Blocks are never
  // adjacent in time as far as the engine is concerned: no window spans a
  // block boundary and every surrogate is generated within a single block.
  struct block_t {
    size_t start;   // offset into series_t::X[f]
    int    len;     // number of samples
    int    stratum; // context stratum index (0 if unstratified)
  };

  struct series_t {
    std::vector<std::string> names;          // feature names
    std::vector<std::vector<double> > X;     // [feature][sample], blocks concatenated
    std::vector<block_t> blocks;
    int nf() const { return (int)X.size(); }
    size_t n() const { return X.empty() ? 0 : X[0].size(); }
  };

  //
  // Normalization (fit on observed data; applied identically to
  // surrogate / validation data)
  //

  enum norm_method_t { NORM_NONE , NORM_Z , NORM_ROBUST };

  struct norm_t {
    norm_method_t method;
    std::vector<bool>   logx;     // log-transform before scaling
    std::vector<double> center;
    std::vector<double> scale;
    std::vector<bool>   constant; // flagged as (near-)constant at fit time
    norm_t() : method( NORM_NONE ) { }
  };

  std::string norm_label( norm_method_t );
  bool parse_norm( const std::string & , norm_method_t * );

  // fit on (already log-transformed if logx) data; returns params
  norm_t fit_norm( const series_t & s , norm_method_t method , const std::vector<bool> & logx );

  // log (where requested) then (x-center)/scale, in place; returns
  // false if a log-transform hits a non-positive value
  bool apply_norm( series_t & s , const norm_t & nm );

  // inverse scaling (not the log)
  double unscale( const norm_t & nm , int f , double z );

  //
  // Window index
  //

  struct windows_t {
    int m;                         // window length (samples)
    int stride;
    std::vector<size_t> start;     // sample offset (into X) of each window
    std::vector<int>    block;     // block index of each window
    size_t size() const { return start.size(); }
  };

  windows_t make_windows( const series_t & s , int m , int stride );

  //
  // Template
  //

  struct template_t {
    int m;
    std::vector<std::vector<double> > q;  // [feature][i]
  };

  template_t extract_template( const series_t & s , size_t start , int m );

  //
  // Distance engine
  //
  // Weighted squared Euclidean distance, averaged over time and
  // normalized by total feature weight:
  //
  //   d(Q,X_t) = sum_j w_j sum_i ( Q_ij - X_(t+i),j )^2 / ( m * sum_j w_j )
  //

  enum dist_method_t { DIST_AUTO , DIST_DIRECT , DIST_FFT };

  class distance_engine_t {

  public:

    distance_engine_t( const series_t * s ,
		       const windows_t * w ,
		       const std::vector<double> & weights ,
		       dist_method_t method = DIST_AUTO );

    ~distance_engine_t();

    // must be (re)called whenever the content of *s changes
    // (e.g. a new surrogate realization)
    void prepare();

    // distance profile over all windows: d.size() == w->size()
    void profile( const template_t & q , std::vector<double> & d );

    // the reference implementation, always direct
    void profile_direct( const template_t & q , std::vector<double> & d ) const;

    dist_method_t method() const { return use_fft ? DIST_FFT : DIST_DIRECT; }

    int fft_size() const { return L; }

  private:

    const series_t * s;
    const windows_t * w;
    std::vector<double> wt;
    double wsum;
    bool use_fft;

    // rolling (weighted) window energy, per window
    std::vector<double> energy;

    // FFT path: overlap-save chunks
    int L;     // FFT length
    int step;  // L - m + 1
    struct chunk_t { int block; size_t start; int nvalid; };  // nvalid = number of window starts covered
    std::vector<chunk_t> chunks;
    // spectra: [feature][chunk][bin] as interleaved re/im
    std::vector<std::vector<std::vector<double> > > spec;
    // map window index -> (chunk, offset); windows are ordered by block/start
    std::vector<int> win_chunk;
    std::vector<int> win_off;

    // FFTW plans/buffers (opaque)
    void * fft_state;

    void build_chunks();
  };

  //
  // Surrogates (generated independently within each block)
  //

  // NULL_PHASE  : independent Fourier phase randomization per feature
  //               (power spectra preserved; cross-feature structure destroyed)
  // NULL_MPHASE : common-phase multivariate Fourier randomization (auto-
  //               and cross-spectra preserved exactly; marginals become
  //               ~Gaussian)
  // NULL_IAAFT  : multivariate iterative amplitude-adjusted Fourier
  //               (Schreiber & Schmitz 2000, "Iterative multivariate surrogates"): marginals exact;
  //               auto-spectra, cross-spectra and relative phases exact
  //               only at the Fourier stage, approximate in the returned
  //               rank-remap stage (see iaaft_param_t and
  //               docs/motif-design.md for the algorithm and measured errors)
  // NULL_SHIFT  : independent circular shift of each feature (internal
  //               temporal structure preserved; cross-feature alignment
  //               destroyed); creates one wrap-around point per block
  enum null_method_t { NULL_PHASE , NULL_MPHASE , NULL_SHIFT , NULL_IAAFT };

  std::string null_label( null_method_t );
  bool parse_null( const std::string & , null_method_t * );

  // Multivariate IAAFT settings (Schreiber & Schmitz 2000, "Iterative multivariate
  // surrogates"; TISEAN
  // `surrogates`).  Each iteration = one Fourier step (original amplitudes,
  // original inter-channel phase differences, common rotation alpha_k per
  // frequency) followed by one per-channel rank remap.  Defaults reproduce
  // the original MOTIF behaviour; tisean() gives the reference algorithm.
  struct iaaft_param_t {
    int  max_iter;        // cap on Fourier steps (default 19, i.e. 20 rank remaps incl. initial)
    double tol;           // relative tolerance: stop once ( d_prev - d ) <= tol * d_prev (0 = off)
    bool converge;        // also stop once the discrepancy no longer decreases (TISEAN rule)
    bool weighted;        // alpha_k = arg sum_m S_m conj(O_m) = arg sum_m |S_m||O_m| e^{i(psi_m-rho_m)}:
                          // phase differences weighted by the product of current-surrogate and
                          // original Fourier amplitudes (least-squares, L2-minimal change);
                          // false: alpha_k = atan2( sum sin(psi-rho) , sum cos(psi-rho) ) (eq. 20, TISEAN)
    bool shuffle_init;    // start from independent per-channel random permutations (TISEAN);
                          // false: from the common-phase Fourier surrogate
    bool exact_spectrum;  // return the last Fourier stage (exact amplitudes and relative phases,
                          // approximate marginals; TISEAN -S) instead of the last rank remap
    iaaft_param_t() : max_iter(19), tol(0), converge(false), weighted(true),
		      shuffle_init(false), exact_spectrum(false) { }
    static iaaft_param_t tisean( int cap = 1000 )
    {
      iaaft_param_t p; p.max_iter = cap; p.converge = true; p.weighted = false; p.shuffle_init = true;
      return p;
    }
  };

  // per-block convergence trace: discrepancy after each Fourier step,
  // || Fourier stage - preceding rank-remap stage ||_2 / sqrt( n * sum_m var_m )
  // (raw L2, one pooled scale; TISEAN's rms up to a constant).  With
  // weighted=true both steps are exact L2 projections, so it never increases.
  struct iaaft_trace_t {
    std::vector<std::vector<double> > disc;   // [block][iteration]
  };

  // out must have the same layout as obs (it is overwritten)
  void make_surrogate( const series_t & obs , series_t & out ,
		       null_method_t method , std::mt19937_64 & rng );

  void make_surrogate( const series_t & obs , series_t & out ,
		       null_method_t method , std::mt19937_64 & rng ,
		       const iaaft_param_t & ip , iaaft_trace_t * trace = NULL );

  // platform-independent uniform draws (std::*_distribution is not
  // reproducible across standard libraries)
  double runif( std::mt19937_64 & rng );           // [0,1)
  uint64_t rand_index( std::mt19937_64 & rng , uint64_t n ); // [0,n)

  //
  // Enrichment statistics
  //

  // one-sided Bernoulli KL divergence; 0 if po <= pn
  double score_kl( double po , double pn );

  // one-sided CDF difference; 0 if po <= pn
  double score_cdf( double po , double pn );

  //
  // Distinct occurrences: greedy non-maximum suppression in ascending
  // distance order, restricted to d <= rmax.  Because selection of a
  // window depends only on windows of smaller distance, the prefix of the
  // returned list with d <= r is exactly the greedy event set at radius r,
  // for every r <= rmax.  Two events in the same block are kept only if
  // their starts differ by >= zone samples.  Windows flagged in 'skip'
  // (if non-null) are never selected.
  //

  struct event_t { double d; size_t win; };

  void greedy_events( const std::vector<double> & d ,
		      const windows_t & w ,
		      int zone ,
		      double rmax ,
		      const std::vector<char> * skip ,
		      std::vector<event_t> & ev );

  //
  // Ranking statistics
  //
  //  kl      : one-sided Bernoulli KL of window prevalences (spec default)
  //  cdf     : p_obs - p_null (excess window prevalence)
  //  excess  : distinct observed occurrences - mean distinct null occurrences
  //  logfold : log2 window-prevalence fold (pseudocount-regularized)
  //  soft    : log2 fold of triangular-kernel similarity-weighted prevalence,
  //            K_r(d) = max(0, 1 - d/r): windows near the template count
  //            more than windows near the radius
  //

  enum score_t { SCORE_KL , SCORE_CDF , SCORE_EXCESS , SCORE_LOGFOLD , SCORE_SOFT };

  std::string score_label( score_t );
  bool parse_score( const std::string & , score_t * );

  // all statistics at one radius
  struct stats_t {
    double radius;
    double n_obs , c_obs , ev_obs , blk_obs;      // observed (seed zone excluded)
    double n_null , c_null;                       // null windows / matches, summed over realizations
    double ev_null_mean , ev_null_sd;             // distinct null occurrences per realization
    double p_obs , p_null , fold , logfold , kl , cdf , excess , event_fold ;
    double soft_obs , soft_null , soft;
    stats_t() : radius(0), n_obs(0), c_obs(0), ev_obs(0), blk_obs(0), n_null(0), c_null(0),
		ev_null_mean(0), ev_null_sd(0), p_obs(0), p_null(0), fold(0), logfold(0),
		kl(0), cdf(0), excess(0), event_fold(0), soft_obs(0), soft_null(0), soft(0) { }
  };

  double score_value( const stats_t & , score_t );

  // observed and null counts for one template over a radius grid; all
  // vectors are cumulative over thr (i.e. counts of d <= thr[g])
  struct grid_t {
    std::vector<double> thr;
    double n_obs;                     // eligible observed windows
    double n_null;                    // null windows, summed over realizations
    int    nreps;
    std::vector<double> obs_win , obs_dsum , obs_ev , obs_blk;
    std::vector<double> null_win , null_dsum , null_ev_s , null_ev_ss;
    double dref;                      // median template-to-window distance (observed, seed zone excluded)
    int    S;                         // strata; [g*S+s]
    std::vector<double> s_n , s_n_null;
    std::vector<double> s_obs_win , s_obs_ev , s_null_win , s_null_ev;
    grid_t() : n_obs(0), n_null(0), nreps(0), dref(0), S(1) { }
    int size() const { return thr.size(); }
    stats_t stats( int g , double pc ) const;
  };

  //
  // Selection criterion
  //
  //  recur  : recurrence (null-free).  The matching radius is relative to
  //           each template's own background, r = rec_r * D_ref, where
  //           D_ref is the median distance from the template to all
  //           observed windows; candidates are ranked by the number of
  //           distinct observed occurrences within r (ties: smaller mean
  //           occurrence distance).  rec_r <= 0 (default) sets it per
  //           duration from the data: the median over sampled candidates of
  //           d_k / D_ref, the relative distance of the k-th (k = min_occ)
  //           distinct occurrence -- the radius at which a typical
  //           candidate recurs min_occ times.  No surrogates are needed for selection;
  //           if a null is given, enrichment is evaluated afterwards at the
  //           selected radius and reported alongside, never used to select.
  //  enrich : null-adjusted enrichment.  The radius is optimized over a
  //           prevalence grid to maximize the score= statistic against the
  //           null; candidates must be enriched (p_obs > p_null, min_fold).
  //

  enum select_t { SELECT_RECUR , SELECT_ENRICH };

  std::string select_label( select_t );
  bool parse_select( const std::string & , select_t * );

  //
  // Options
  //

  struct options_t {
    int    m;              // window length (samples) for single-duration calls
    int    stride;         // target stride
    int    ncand;          // number of candidate templates (per duration)
    int    nreps;          // number of null realizations
    null_method_t null;
    score_t score;
    int    min_occ;        // min distinct observed occurrences (excluding seed)
    int    min_blocks;     // min distinct blocks containing occurrences
    double min_fold;       // min window-prevalence fold enrichment
    int    ngrid;          // number of candidate radii
    double pmin, pmax;     // observed-prevalence range spanned by the radius grid
    double pc;             // pseudocount applied to null counts
    int    top;            // max number of motif families to return (per duration)
    double redund;         // occurrence-overlap fraction marking redundancy
    uint64_t seed;
    dist_method_t dist;
    std::vector<double> weights;
    int    nstrata;
    bool   verbose;
    iaaft_param_t iaaft;   // IAAFT settings used for null realizations
    select_t select;       // selection criterion (recurrence or enrichment)
    double rec_r;          // select=recur: radius relative to the template's median distance (<= 0: automatic)
    options_t() : m(0), stride(1), ncand(500), nreps(20), null(NULL_IAAFT),
		  score(SCORE_KL), min_occ(20), min_blocks(1), min_fold(1.0),
		  ngrid(40), pmin(0.0005), pmax(0.1), pc(1.0), top(20),
		  redund(0.5), seed(12345), dist(DIST_AUTO), nstrata(1),
		  verbose(false), select(SELECT_ENRICH), rec_r(0) { }
  };

  // a fixed motif definition (from discovery or loaded from file)
  struct motif_def_t {
    std::string id;
    template_t q;
    double radius;
  };

  struct motif_result_t {

    motif_def_t def;

    // discovery bookkeeping
    long   seed_win;       // seed window index (in the window list for def.q.m), -1 if none
    bool   discovered;
    int    nred;           // number of redundant candidates merged into this family
    bool   has_null;       // st holds null (enrichment) statistics (false: observed only)

    // counts over the candidate's radius grid, and the selected index
    grid_t grid;
    int    g;
    stats_t st;            // == grid.stats( g , pc )
    double score;

    // final occurrence set (observed, all windows, incl. seed)
    std::vector<event_t> occ;
    int    nblocks;
    double coverage;       // fraction of valid samples covered by occurrences
    double mean_dist;

    motif_result_t() : seed_win(-1), discovered(false), nred(0), has_null(false), g(0), score(0),
		       nblocks(0), coverage(0), mean_dist(0) { }
  };

  // wall-clock breakdown (seconds) and work counters
  struct timing_t {
    double surrogate , prepare , profile , counting , select , final_ , total;
    double n_profiles;     // template-vs-all-windows distance profiles computed
    double n_dist;         // template-window distances computed (= sum of profile lengths)
    timing_t() : surrogate(0), prepare(0), profile(0), counting(0), select(0), final_(0), total(0),
		 n_profiles(0), n_dist(0) { }
  };

  struct run_stats_t {
    int  m;
    long nwin;         // eligible target windows: every one is evaluated (no sampling)
    int  ncand;
    int  npass;        // candidates satisfying all constraints
    int  dist_fft;     // 1 if FFT distance path used
    int  fft_len;
    double rec_r;      // select=recur: radius relative to D_ref used (fixed or automatic)
    run_stats_t() : m(0), nwin(0), ncand(0), npass(0), dist_fft(0), fft_len(0), rec_r(0) { }
  };

  //
  // Discovery (obs must already be normalized).  Several durations are
  // handled in one pass: each null realization is generated once and
  // shared by every duration and every candidate.
  //

  std::vector<motif_result_t> discover( const series_t & obs ,
					const options_t & opt ,
					const std::vector<int> & ms ,
					std::vector<run_stats_t> * stats = NULL ,
					timing_t * tm = NULL );

  // single duration (opt.m)
  std::vector<motif_result_t> discover( const series_t & obs ,
					const options_t & opt ,
					run_stats_t * stats = NULL );

  //
  // Evaluation of fixed templates against observed data and a null
  // (any null method; opt.null is ignored).  If item.thr is empty a grid
  // is built from the observed distance quantiles (opt.pmin..opt.pmax,
  // opt.ngrid points).  If item.seed_win >= 0 the seed exclusion zone is
  // removed from observed estimates (as in discovery).  Realization r uses
  // the same random stream as in discover(), so the primary-null results
  // are reproduced exactly.
  //

  struct eval_item_t {
    template_t q;
    std::vector<double> thr;
    long seed_win;
    eval_item_t() : seed_win(-1) { }
  };

  std::vector<grid_t> evaluate( const series_t & obs ,
				const std::vector<eval_item_t> & items ,
				const options_t & opt ,
				null_method_t null ,
				timing_t * tm = NULL );

  // application of fixed motifs (no optimization, fixed radius, no seed
  // exclusion); obs normalized as the caller sees fit; each motif carries
  // its own template length
  std::vector<motif_result_t> apply( const series_t & obs ,
				     const std::vector<motif_def_t> & defs ,
				     const options_t & opt ,
				     timing_t * tm = NULL );

  //
  // Surrogate diagnostics: descriptive summaries of a feature matrix,
  // computed within blocks (nothing spans a block boundary), to compare
  // observed data with surrogates.  Frequencies are in cycles/sample.
  //

  struct diag_feature_t {
    double mean , sd , skew , kurt , q05 , q50 , q95;
    std::vector<double> acf;      // at diag_t::lags
    std::vector<double> logpow;   // log10 band power, at diag_t bands
  };

  struct diag_pair_t {
    double r0;                    // Pearson correlation at lag 0
    double xc;                    // max |cross-correlation| over +/- maxlag (signed value)
    int    xlag;                  // its lag (samples; feature j lagged relative to i)
    double env_r;                 // correlation of local SDs (amplitude co-modulation)
    double sq_r;                  // correlation of squared deviations
    std::vector<double> coh;      // band-averaged magnitude-squared coherence
  };

  struct diag_t {
    std::vector<int> lags;
    std::vector<double> band_lo , band_hi;
    std::vector<diag_feature_t> f;
    std::vector<std::vector<diag_pair_t> > p;   // [i][j], j > i
  };

  diag_t describe( const series_t & s , int maxlag , int seglen , int envw );

  // average of several diag_t (same layout)
  diag_t average( const std::vector<diag_t> & d );

  //
  // Serialization of fixed motif definitions
  //

  struct motif_file_t {
    double sr;
    std::vector<std::string> features;
    std::vector<double> weights;
    norm_t norm;
    null_method_t null;
    std::vector<motif_def_t> motifs;
  };

  void save_motifs( const std::string & filename , const motif_file_t & mf );
  bool load_motifs( const std::string & filename , motif_file_t * mf , std::string * err );

}

#endif
