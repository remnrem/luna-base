# MOTIF: recurrent multivariate motif discovery (recurrence and enrichment) — design & status

Phase 0 design note, Phase 1 implementation status, and the evaluation round
(null-model diagnostics, ranking statistics, simulations, real PSG) that preceded any
Phase 3 work.

## Scope (per addendum)

Input is a set of **already-derived channels** (HILBERT/PSD envelopes, POPS/CODA
hypnodensities, HRV, HDSTATS, SpO2, ...) at **one common sampling rate**
(checked; mixed rates halt with a pointer to RESAMPLE). Typically ~1 Hz. No
EEG/ECG/respiratory logic, filtering or feature generation lives in MOTIF.

## Files

| File | Role |
|---|---|
| `dynamics/motif-core.{h,cpp}` | EDF-free engine: `series_t` (block-structured input), normalization, window index, distance engine (direct + FFT), surrogates, scores, greedy occurrence extraction, `discover()`, `apply()`, motif-file I/O |
| `dynamics/motif.{h,cpp}` | Luna command: segment/mask/annotation handling, options, writer output, annotations, save/apply |
| `eval.{h,cpp}`, `cmddefs.cpp` | `MOTIF` dispatch and documentation |
| `tests/tests.cpp` | `luna __LUNA_TESTS__ motif` (23 tests) |
| `tests/motif_sim.cc` | Standalone evaluation harness (not part of the test suite): simulations E1–E5, real-data calibration E6, IAAFT evaluation E7–E11, recurrence vs enrichment E12; build line in its header |
| `tests/motif/` | `run_eval.sh` (builds the harness, runs the experiments), PSG feature scripts (`psg/feat.txt`, `psg/eeg32.txt`), occurrence/event assessment (`psg/assess.py`, `psg/transfer.py`); see its README |

No build changes (the `dynamics/` wildcard picks the files up). The WASM build
compiles only git-tracked sources, so the new files must be `git add`-ed before
they appear there.

## Reuse

- `timeline_t::segments()` + `slice_t`: per-segment extraction, so nothing is
  concatenated across EDF+D gaps. Original time points are kept per sample.
- Epoch mask (`masked_epoch()`), annotations (`annot_t::interval_events`) for `excl=`, `incl=`, `strata=`.
- FFTW (already a dependency; direct use has precedent in `dsp/fir.cpp`).
- writer/logger/param/cmddefs conventions; `globals::sec_strat` for template time.
- RNG: `std::mt19937_64` with portable uniform/integer draws, because `std::*_distribution`
  isn't reproducible across standard libraries. The global `CRandom` was avoided so
  results stay seed-deterministic and independent of other commands.

## Data model

`series_t` = features × concatenated samples + a list of **blocks** (contiguous
valid runs). A sample is valid if every feature is finite, it's not in a masked
epoch, `excl=` or (with `log`) non-positive, it's inside `incl=` (if given), and inside a
`strata=` annotation (if given). Blocks are cut at gaps, invalid samples, stratum
changes, irregular sample spacing, and optionally every `block-sec`.
**Windows never span blocks and surrogates are generated within blocks**, so
observed and null data share identical eligible support. Window starts map back
to original time points for output and annotations.

## Algorithm (Phase 1)

1. Robust/z/none global scaling fitted on observed valid data (optional log),
   stored and reused for surrogates and re-application. Constant features
   are flagged and given zero weight.
2. Sample `cands` seed windows uniformly (seeded).
3. Observed pass: distance profile per seed. The seed's overlap zone is excluded
   from estimation. A radius grid comes from the observed distance quantiles
   (prevalence `pmin`..`pmax`, `ngrid` points). Window counts, greedy distinct
   occurrences, blocks and per-stratum counts are cumulated over the grid. One
   greedy pass gives event counts at every radius: the greedy set at radius r is
   exactly the prefix with d ≤ r.
4. `nreps` null realizations (realization-outer loop): each surrogate is built
   **once and shared by every candidate and every duration** in `dur=`, so
   durations are evaluated against the same null data. Same counts as in step 3.
5. For each candidate, choose the radius maximizing the `score=` statistic, subject to
   `min-occ` (distinct occurrences, seed excluded), `min-blocks` and `min-fold`. P_NULL is
   pseudocount-regularized.
6. Greedy consolidation by occurrence overlap (`redund`), within duration only, so
   nested motifs aren't collapsed across durations.
7. Final occurrence extraction on observed data for retained families.

**Target windows are evaluated exhaustively** (every window at `stride=1` in
observed and every surrogate). Only templates (`cands=`) are sampled.

Ranking statistics (`score=`), all computed at each grid radius from the same counts:

| score | definition | behaviour |
|---|---|---|
| `kl` | one-sided Bernoulli KL(p_obs ‖ p_null) | grows with prevalence; favours broad, weakly enriched templates |
| `cdf` | one-sided CDF difference | similar to kl |
| `excess` | N_obs − mean N_null (distinct occurrences) | favours high-support templates |
| `logfold` | log2((c_obs+pc)/(c_null+pc)·n_null/n_obs) | favours specificity; selection pushed to small support |
| `soft` | log2 fold of kernel-weighted prevalence, K = (1 − d/r)+ | like logfold but uses graded similarity; less sensitive to the exact radius |

`soft` is exact: Σ_{d≤r}(1 − d/r) = count − dsum/r, using cumulative distance sums already on the grid.

Distance = weighted mean squared difference / Σw. FFT path: overlap-save
cross-correlation with per-realization chunk spectra cached. Features are
**summed in the frequency domain**, so there is one inverse FFT per chunk
regardless of feature count. Window energies come from prefix sums. Agrees with
the direct reference to <1e-12 relative error.

## Recurrence vs. enrichment (`select=`)

MOTIF reports two different quantities, which answer different questions:

- **Recurrence** (null-free): does this pattern recur closely, and how often, in the
  observed data? A perfectly periodic respiratory signal is a very strong
  recurring motif.
- **Enrichment** (null-adjusted): does it recur more often than in surrogates that
  preserve the marginals and (approximately) the linear auto/cross-correlation? The
  same periodic signal has fold ≈ 1 against IAAFT, because the null reproduces
  its spectrum.

Statistical surprise against the null is **not a prerequisite for discovery**. The
default `select=recur` selects motifs by recurrence and reports enrichment
alongside; `select=enrich` gives the earlier behaviour (radius optimized against the
null, `p_obs > p_null` and `min-fold` required).

**Recurrence definition.** For a template Q, D_ref is the median distance from Q to
all observed windows (seed zone excluded). This is the template's own
background scale. The matching radius is r = `rec-r` × D_ref, and the recurrence
count is the number of distinct (greedy, non-overlapping) observed occurrences
within r, seed zone excluded (`N_EST`). Candidates satisfying `min-occ`/`min-blocks`
are ranked by that count; ties go to the smaller mean occurrence distance.
Consolidation, `top=` and the output are as before.

`rec-r=auto` (default) sets the radius per duration from the recording itself: the
median, over the sampled candidates, of d_k / D_ref, where d_k is the distance of a
candidate's k-th distinct occurrence (k = `min-occ`). In words: the radius at which a
typical candidate in this recording recurs `min-occ` times. Logged and written
as `REC_R` (MOTIF×MDUR). A fixed `rec-r=<fraction>` is also accepted.

**Why the radius is calibrated from the data.** In E12, a fixed relative radius
behaved very differently across scenarios:

| scenario (E12) | rec-r=0.25 | rec-r=0.50 | auto |
|---|---|---|---|
| planted events, amp 4 (weak, warped) | nothing passes min-occ | top 3 = noise templates, N≈140 | top 3 = noise templates, N≈50 |
| planted events, amp 8 | events: precision 1, recall 0.57–0.67 | top 3 = noise templates | events: precision 1, recall 0.90–0.93 (#1, #2) |
| periodic breathing, 2 of 4 h | nothing passes | #1 periodic breathing (precision 1), #3 noise | #1, #3 periodic breathing (precision 1, 0.91), #2 noise |

The reason: chance resemblance between windows of smooth noise sits at a
characteristic relative distance, set by the window's effective degrees of
freedom. Here that was ~0.41 × D_ref for 20 s windows of AR(0.7–0.9) noise in four
features. A fixed fraction either excludes real recurrences at the noise
floor or admits chance ones. The automatic radius adapts to the recording and
duration, but it does not remove the problem: **at low signal-to-noise, chance
recurrences of smooth templates compete with real ones, and only the null separates
them.** That is a property of null-free recurrence, not a defect to tune away.
`REL_DIST` (mean occurrence distance / D_ref) and the always-reported fold help to
tell them apart.

When nearly every window is part of a recurring pattern (e.g. a periodic signal
through the whole record), the automatic radius tightens, because the typical
candidate recurs too. The periodic motif is still ranked first, with REL_DIST ≈
0.02, but N counts only the tightest recurrences (104 of ~300 cycles in the unit
test; 263 with `rec-r=0.25`).

**Enrichment is evaluated for the selected motifs only.** With `select=recur`,
surrogates are generated after selection, for the final motifs at their recurrence
radius (and for every further `null=`). Discovery itself needs no surrogates.
For a full PSG run (11 features, 4 durations, 300 candidates, nreps 10), `select=recur`
took 3.8–4.2 s against 8.7 s for `select=enrich`. Surrogate generation takes the same time
in both (2.2 s); the saving is in distance profiles and counting, which are
done only for the final motifs. `null=none` skips surrogates altogether: the
enrichment columns are then not written. `min-fold` and `score=` apply only to
`select=enrich`.

**On real PSG** (2 SHHS subjects, `select=recur`, defaults otherwise), the top
recurrent motifs were mostly sleep-state patterns with fold ≈ 1.0 against IAAFT:
- N3 (DELTA+; 62–79% of occurrences in N3, against a base rate of 18–23%);
- REM (low ALPHA/ABDO; 65–99% in REM against 20%);
- runs of respiratory events (RESP overlap 0.72–0.93 against 0.34–0.49).

These are exactly the "recurrent but not surprising" patterns that `select=enrich`
would never report. Use `strata=` to factor out stage-level recurrence.

New outputs (MOTIF×MOTIF): `D_REF`, `REL_RADIUS` (= RADIUS / D_REF), `REL_DIST`.
`SCORE` is `N_EST` under `select=recur`.

## Empirical findings that changed defaults

1. **Fourier (mphase) nulls produce spurious "background" motifs** whenever
   the data contain transient structure. Phase randomization spreads transient
   energy uniformly, so null data are everywhere slightly noisier than the
   observed baseline, and quiet, ordinary templates look enriched (fold ~1.5–2,
   very high prevalence). With 60 planted events these outranked the true
   motif under both KL and CDF.
2. **Multivariate IAAFT** (Schreiber & Schmitz; marginals exact,
   auto/cross-spectra approximate — tested) largely removes this, and the planted
   motif ranks first. **Default null is therefore `iaaft`**, not `mphase`. The
   `shift` null also recovers cross-feature-coordinated motifs well.
3. Per-window KL favours high-prevalence radii, so the default `pmax` is 0.1 (not 0.25).
4. On pure Gaussian AR noise, where the null is exactly correct, the best of
   500×40 selections still reaches fold ~1.5–2. **Scores are uncalibrated
   ranking statistics**; no p-values are reported.

## What the null models preserve

`diag=T` writes the same descriptive statistics for the observed matrix (`SRC=OBS`)
and for each `null=` model (averaged over `diag-nreps` realizations): marginals
(SKEW, KURT, quantiles), ACF, octave-band log power, lag-0 and peak
cross-correlation, Welch coherence per band, and two higher-order couplings
(correlation of local-SD envelopes, ENV_R; correlation of squared deviations, SQ_R).

| null | marginals | auto-spectra | cross-spectra / coherence | higher-order (ENV_R, SQ_R, transients) |
|---|---|---|---|---|
| `phase` | no (Gaussianized) | exact | **destroyed** | destroyed |
| `mphase` | no (Gaussianized) | exact | exact | destroyed |
| `iaaft` | **exact** (rank remap) | approximate | approximate (see below) | destroyed |
| `shift` | exact | exact | **destroyed** (beyond chance alignment) | within-feature kept, cross-feature destroyed |

Multivariate IAAFT approximation error grows with marginal skew
(simulation: two coupled AR(1) series, one exponentiated):

| skew | lag-0 r, obs → iaaft | low-band coherence, obs → iaaft |
|---|---|---|
| 0 | 0.891 → 0.891 | — |
| 0.9 | 0.874 → 0.861 | — |
| 2.4 | 0.823 → 0.788 | 0.70 → 0.64 |
| 14 | 0.583 → 0.452 | 0.29 → 0.14 |

**Use `log=` for power-like features.** On the real PSG features below (log on
envelopes), IAAFT reproduced mean |r0| 0.173→0.172, peak cross-correlation
0.203→0.200 and band coherence to the third decimal; it kept SpO2 (skew −5.8) and
SIGMA (kurtosis 56) marginals exactly, where mphase did not (SIGMA kurtosis 56→6).
The structure every Fourier null removes is the higher-order coupling: mean
|ENV_R| 0.230 → 0.216 (iaaft), 0.220 (mphase), 0.105 (shift). By construction,
that is what MOTIF can detect. Note that strong periodicity, e.g. repetitive
apnea cycling, lives in the spectrum and is therefore **reproduced by the
null and not reported as enriched**.

## Multivariate IAAFT: algorithm, reference comparison and accuracy

### References

- T. Schreiber, A. Schmitz (1996). Improved surrogate data for nonlinearity tests. *Phys. Rev. Lett.* 77, 635.
- T. Schreiber, A. Schmitz (2000). Surrogate time series. *Physica D* 142, 346–382, sec. 4.3 (iteratively refined
  surrogates) and the "Iterative multivariate surrogates" section.
  Online version: <https://www.mpipks-dresden.mpg.de/tisean/TISEAN_2.1/docs/surropaper/node15.html>
- TISEAN 2.1 `surrogates` (Fortran, T. Schreiber 1999). The source read was
  `source_f/surrogates.f` from the TISEAN 2.1 distribution on mpipks-dresden.mpg.de.
  TISEAN 3.0.1 source was not available to check.

### The published algorithm

For channels m = 1..M, the data have Fourier amplitudes A_{k,m} and phases ρ_{k,m}.
The algorithm alternates two steps:

1. **Rank remap (per channel).** Replace each channel's values by the sorted data values in
   the rank order of the current series (eq. 13). Marginals become exact.
2. **Fourier step (joint).** Keep the amplitudes A_{k,m}. Choose new phases φ_{k,m} that minimise
   the change from the current phases ψ_{k,m}, subject to keeping the data's
   relative phases, φ_{k,m2} − φ_{k,m1} = ρ_{k,m2} − ρ_{k,m1} (eq. 19).
   - The solution is φ_{k,m} = ρ_{k,m} + α_k: one common rotation per frequency.
   - Minimising h_k = Σ_m |e^{iφ_{k,m}} − e^{iψ_{k,m}}|² (eq. 18) gives
     tan α_k = Σ_m sin(ψ_{k,m} − ρ_{k,m}) / Σ_m cos(ψ_{k,m} − ρ_{k,m}) (eq. 20).
   - α_k is taken in the correct quadrant.

TISEAN `surrogates.f` (routines `toxspec`, `alp`, `todist`) implements this as follows:
- **Rotation:** `alp` computes α_k = atan2(Σ sin, Σ cos) over the channels' phase deviations,
  with no amplitude weights. DC and Nyquist amplitudes are set to the data's.
- **Start:** an independent random permutation of each channel.
- **Stopping:** continue while the rms discrepancy between the Fourier stage and the
  preceding remap stage strictly decreases (`if(dspec.lt.ds0) goto 1`). With the default
  `-i` there is no iteration cap.
- **Output:** the remap stage by default (exact marginals). `-S` returns the Fourier stage
  instead (exact amplitudes and relative phases).
- **Length:** the series is truncated to a 2·3·5-factorisable length. There is no zero-padding,
  and the docs recommend choosing end-matched segments (`endtoend`).

### The MOTIF implementation (`make_surrogate`, `iaaft_param_t`)

The core is native C++ and FFTW only (FFTW was already a dependency). Each block is handled
separately, at its own length. The answers to your specific questions:

| Question | Answer |
|---|---|
| Are inter-channel phase differences preserved jointly, or is IAAFT effectively per channel? | **Jointly.** Every Fourier step sets φ_{k,m} = ρ_{k,m} + α_k with one α_k shared by all channels. Relative phases (hence cross-spectra) are exactly the data's at that stage. The rank remap is the only per-channel operation. Measured: Fourier-stage cross-spectrum error = 0 (`tisean-S` rows below). |
| How is α_k estimated? | **Default (MOTIF): least squares**, α_k = arg Σ_m S_{k,m} conj(O_{k,m}) = arg Σ_m \|S_{k,m}\|\|O_{k,m}\| e^{i(ψ_{k,m} − ρ_{k,m})}, where S is the DFT of the current (remap-stage) surrogate and O the data DFT. The weights are therefore the **product of the current-surrogate and original Fourier amplitudes**. It minimises Σ_m \|S_{k,m} − O_{k,m}e^{iα}\|², which by Parseval is the exact L2 projection of the current series onto the constraint set. Verified against a brute-force minimisation in `motif/iaaft-ls-weights-and-tol` (agreement within the 3·10⁻⁴ rad grid step; eq. 20 differs by up to 1.8 rad in low-amplitude bins). `iaaft-rot=eq20` gives the published eq. 20 / TISEAN (unit phasors, unweighted). |
| Convergence criterion | **Default: none.** A fixed 19 Fourier steps (20 rank remaps, counting the initial one). `iaaft-tol=X` stops at the first step whose relative decrease (d_prev − d)/d_prev ≤ X, capped at `iaaft-iter`. `iaaft-tisean=T` uses the TISEAN rule (stop when the discrepancy no longer decreases). `iaaft_trace_t` records the discrepancy per step. |
| Exact vs approximate in the output | **Default output is the remap stage.** Marginals are exact. Auto-spectra, cross-spectra, relative phases, zero-lag and lagged correlations are approximate. `exact_spectrum=true` returns the Fourier stage: amplitudes, relative phases and periodic cross-correlations exact, marginals approximate. DC and Nyquist bins are copied exactly. |
| Initial condition | **Default: common-phase Fourier (mphase) surrogate, then remap.** `shuffle_init=true` gives TISEAN's independent per-channel permutations. |

`iaaft_param_t::tisean()` gives the reference configuration: unweighted α, shuffle start,
convergence rule, cap 1000. The default reproduces earlier MOTIF output bit-for-bit
(all earlier test values unchanged).

Command options (the preset is applied first; individual options override it):

| option | values | default |
|---|---|---|
| `iaaft-out` | `marg`: return the rank-remap stage (exact marginals, approximate spectra); `spec`: return the Fourier stage (exact amplitudes, cross-spectra and relative phases; approximate marginals) | `marg` |
| `iaaft-iter` | cap on Fourier steps | 19 |
| `iaaft-tol` | relative-decrease stopping rule (0 = off) | 0 |
| `iaaft-rot` | `ls` (amplitude-weighted least squares) or `eq20` (unweighted) | `ls` |
| `iaaft-init` | `phase` (common-phase Fourier surrogate) or `shuffle` (independent permutations) | `phase` |
| `iaaft-tisean` | `T`: eq20 + shuffle + no-decrease rule + cap 1000 (reference) | — |

The settings are logged and apply to discovery, to `null=` evaluation and to `diag=`.
They are not stored in saved motif files: re-application uses the options given at
apply time.

**Why the TISEAN stopping rule does not fit the weighted variant.** With the weighted α,
both steps are exact L2 projections:
- the Fourier step onto {y : Y_{k,m} = O_{k,m}e^{iα_k}};
- the rank remap onto the permutations of the data values (rearrangement inequality).

For alternating projections, ‖y_{i+1} − x_i‖ ≤ ‖y_i − x_i‖ ≤ ‖y_i − x_{i−1}‖, so the
discrepancy never increases. The "stop when it no longer decreases" rule then only fires at
an exact fixed point, so runs reach the cap or run for hundreds of steps (260–1000 below). This is verified in the
`motif/iaaft-variants` unit test. Eq. 20 is not the
L2 projection: its discrepancy can rise, and TISEAN stops after tens of iterations.
The weighted variant therefore uses a relative-tolerance rule (`iaaft-tol`), evaluated below (E10, E11).

### Measured accuracy (`motif_sim iaaft`, `iaaft-hos`, `iaaft-disc=`)

Metrics compare each surrogate with the observed series, within blocks:
- **aspec:** relative rms error of the Fourier amplitudes.
- **xspec:** relative rms error of the complex cross-spectrum, over all pairs.
- **xphase:** amplitude-weighted mean |relative-phase error| (radians).
- **r0:** mean |Δ zero-lag correlation| over pairs, with the maximum in brackets.
- **xclag:** per pair, the maximum |Δ correlation| over lags 1–60 s; averaged over pairs.
- **iters:** Fourier steps per block.
- **d_final:** final discrepancy, ‖Fourier stage − remap stage‖₂ / √(n Σ var).

Synthetic data: log-normal "spectral envelopes" built from two latent processes, with a
common share of ρ = 0.95; mean |r0| between features 0.46 (M=2), 0.74 (M=8), 0.80 (M=32).
Blocks are 300 s unless stated otherwise.

| data | variant | aspec | xspec | xphase | r0 (max) | xclag | iters | d_final | s/surrogate |
|---|---|---|---|---|---|---|---|---|---|
| M=2 | MOTIF default | 0.024 | 0.016 | 0.022 | 0.002 (0.003) | 0.062 | 19 | 0.028 | 0.01 |
| M=2 | TISEAN | 0.027 | 0.016 | 0.021 | 0.001 (0.002) | 0.071 | 19 | 0.038 | 0.00 |
| M=8 | MOTIF default | 0.048 | 0.035 | 0.045 | 0.004 (0.009) | 0.045 | 19 | 0.066 | 0.02 |
| M=8 | weighted, converged | 0.032 | 0.024 | 0.030 | 0.003 (0.006) | 0.045 | 261 | 0.044 | 0.21 |
| M=8 | TISEAN | 0.047 | 0.035 | 0.043 | 0.004 (0.007) | 0.052 | 33 | 0.066 | 0.03 |
| M=32 | MOTIF default | 0.063 | 0.046 | 0.058 | 0.004 (0.011) | 0.057 | 19 | 0.090 | 0.07 |
| M=32 | weighted, converged | 0.046 | 0.031 | 0.041 | 0.003 (0.008) | 0.055 | 702 | 0.065 | 2.4 |
| M=32 | eq. 20, converged | 0.058 | 0.040 | 0.052 | 0.003 (0.009) | 0.057 | 55 | 0.083 | 0.20 |
| M=32 | TISEAN | 0.056 | 0.036 | 0.050 | 0.003 (0.008) | 0.053 | 60 | 0.081 | 0.22 |
| M=32 | TISEAN -S | 0 | 0 | 0 | 0 (0) | 0.052 | 60 | — | 0.22 |
| M=32, one 3600 s block | MOTIF default | 0.021 | 0.017 | 0.019 | 0.001 (0.004) | 0.008 | 19 | 0.030 | 0.11 |
| M=32, one 3600 s block | TISEAN | 0.013 | 0.010 | 0.012 | 0.001 (0.004) | 0.008 | 206 | 0.019 | 1.1 |
| M=32, raw skewed (no log) | MOTIF default | 0.100 | 0.070 | 0.083 | 0.005 (0.025) | 0.024 | 19 | 0.141 | 0.08 |
| real EEG, 32 envelopes, shhs1-200001 | MOTIF default | 0.116 | 0.201 | 0.151 | 0.004 (0.018) | 0.021 | 19 | 0.170 | 0.13 |
| real EEG, 32 envelopes, shhs1-200001 | weighted, converged | 0.087 | 0.147 | 0.112 | 0.003 (0.010) | 0.021 | 522 | 0.126 | 3.5 |
| real EEG, 32 envelopes, shhs1-200001 | TISEAN | 0.112 | 0.192 | 0.141 | 0.003 (0.021) | 0.023 | 45 | 0.167 | 0.32 |

Real EEG: 16 bands from 0.5 to 30 Hz × 2 channels (EEG, EEG_sec), built with
`HILBERT ... tw=0.4`, then `RESAMPLE sr=1` and `log=`. Neighbouring-band r = 0.32–0.65 and
cross-channel r = 0.47–0.65. shhs1-201924 gave the same picture
(aspec 0.111, xspec 0.191, r0 0.003).

Findings:

1. **Where the errors are.** Fourier-stage outputs (`-S`, mphase) have exact spectra and
   cross-spectra. The returned remap stage misses them by 2–12% in amplitude and 2–20% in
   cross-spectrum. Errors grow with the number of features (M), with shorter blocks, with
   marginal skewness and on real envelopes.
2. **Zero-lag correlations are robust.** The mean error is ≤ 0.005 and the maximum ≤ 0.025 in
   every case, because the error is spread thinly across frequencies.
3. **Lagged correlations (xclag ≈ 0.05 at 300 s blocks)** are dominated by the periodic-vs-linear
   correlation mismatch, not by IAAFT. Exact-spectrum mphase has the same error. Every
   Fourier surrogate of a short block reproduces the *circular* cross-covariance, so at a
   60 s lag in a 300 s block about 20% of products wrap around. One 3600 s block reduces this
   to 0.008.
4. **Weighted vs eq. 20.** For the same number of iterations the weighted rotation is at
   least as accurate. Run to convergence it is the most accurate variant (25–30% lower
   error), but at 10–35× the cost. The 19-step default is nearly as accurate as
   TISEAN-to-convergence (60 steps at M=32), at about a third of the cost.
5. **Convergence vs M.** Under the TISEAN rule, iterations rise from ~19 (M=2) to ~60 (M=32) at
   300 s, and to ~206 for a single 3600 s block. The final discrepancy roughly triples from
   M=2 to M=32: there is one free rotation per frequency but M per-channel remaps pulling
   against it.
6. **Diversity.** The |correlation| between a surrogate and the data was comparable to that
   between two surrogates (0.03–0.25 depending on block length and data). So surrogates are
   no closer to the original realization than to each other, at every M, for every variant.
   The non-zero level comes from per-block means being preserved (DC is fixed). With 300 s
   blocks this gives 0.15–0.25 and is intended (it conditions on slow nonstationarity).
   The randomisation itself has one random phase per frequency regardless of M, so it does
   not shrink as features are added.
7. **Higher-order dependencies (`iaaft-hos`, data for which the null is exactly true).**
   - **Raw skewed marginals:** every IAAFT variant gives a significant positive bias in
     cross-bicorrelation E[z_a² z_b(t+τ)], +0.04 to +0.13 on observed values of 0.7–1.4 (t = 1.5–8.1).
     That is, the surrogates carry slightly *more* cross-feature nonlinear dependence than the
     data: an artificial dependency.
   - **After log normalization:** the bias is not significant (|t| ≤ 1.8).
   - **mphase on raw data:** under-reproduces it massively (−0.38 to −0.80), as expected from
     Gaussianised marginals.
   - **Time asymmetry:** no bias in any variant.
   - **Envelope couplings (ENV_R, SQ_R):** within ±0.03 of observed for log data. On raw
     skewed data SQ_R is +0.08 to +0.10 too high.
8. **Effect on discovery (E9, two real recordings).** The IAAFT variant moves top folds by 10–25%:
   - The more accurate null (weighted, converged) gives the *lowest* folds, e.g. 15 s top fold 3.30 → 2.39 in shhs1-201924.
   - eq. 20 / TISEAN give higher folds (4.0).
   - 10–14 of 20 reported motifs keep the same seed.
   - Converged surrogates cost about 14× more surrogate time (30 s vs 2.2 s per run).

   Part of the reported enrichment is therefore null inaccuracy. The size of this effect
   is comparable to the seed-to-seed variability seen earlier, so it is not established as larger.

### Convergence, frequency-resolved error and effect on enrichment (E10, E11)

All variants use the default LS rotation and common-phase start and return the remap stage,
unless noted. `iterN` = N Fourier steps; `tolX` = `iaaft-tol=X` (cap 1000);
`fixedpt` = tol 10⁻⁷ (cap 3000); `spec-out` = 19 steps with `iaaft-out=spec`. Blocks are
300 s. Errors are relative rms errors of Fourier amplitudes (aspec) and complex
cross-spectra (xspec), pooled over blocks. sec/sur is the time per surrogate, single-threaded.

**Overall error vs iterations**

| data | variant | iters | sec/sur | aspec | xspec | xphase (rad) |
|---|---|---|---|---|---|---|
| synthetic M=32 | iter20 | 19 | 0.07 | 0.063 | 0.046 | 0.058 |
| | iter50 / 100 / 200 | — | 0.18 / 0.35 / 0.69 | 0.055 / 0.051 / 0.048 | 0.039 / 0.036 / 0.033 | 0.050 / 0.046 / 0.044 |
| | tol 10⁻³ | 87 | 0.31 | 0.051 | 0.036 | 0.047 |
| | fixedpt | 726 | 2.5 | 0.046 | 0.031 | 0.041 |
| SHHS 11 features (shhs1-201924) | iter20 | 19 | 0.20 | 0.116 | 0.142 | 0.144 |
| | iter50 / 100 / 200 | — | 0.51 / 1.0 / 1.9 | 0.098 / 0.090 / 0.086 | 0.116 / 0.106 / 0.100 | 0.121 / 0.112 / 0.107 |
| | tol 10⁻³ | 68 | 0.71 | 0.093 | 0.109 | 0.115 |
| | fixedpt | 282 | 2.7 | 0.084 | 0.094 | 0.104 |
| SHHS 11 features (shhs1-200001) | iter20 → iter200 → fixedpt | 19 → 200 → 275 | 0.21 → 1.9 → 2.7 | 0.106 → 0.085 → 0.084 | 0.146 → 0.105 → 0.102 | 0.139 → 0.106 → 0.104 |
| SHHS 32 EEG bands (shhs1-201924) | iter20 | 19 | 0.62 | 0.082 | 0.131 | 0.101 |
| | iter50 / 100 / 200 | — | 1.5 / 3.0 / 5.9 | 0.069 / 0.062 / 0.058 | 0.108 / 0.098 / 0.091 | 0.085 / 0.077 / 0.072 |
| | tol 10⁻³ | 99 | 3.0 | 0.062 | 0.098 | 0.077 |
| | fixedpt | 732 | 21 | 0.054 | 0.084 | 0.067 |
| SHHS 32 EEG bands (shhs1-200001) | iter20 → iter200 → fixedpt | 19 → 200 → 687 | 0.63 → 6.0 → 21 | 0.078 → 0.054 → 0.050 | 0.104 → 0.065 → 0.061 | 0.092 → 0.064 → 0.060 |

The 32-band errors are lower than the 0.116 / 0.201 reported for this set in the previous
round. That set kept only 3,776 artifact-fragmented samples (sinc-resampling negatives; see
"data hygiene" below), whereas these runs use 21,075–21,211 samples from the smoothed pipeline.

- Most of the gain comes in the first 50–100 steps. Going from 20 steps to the fixed point
  removes only 25–30% of the error at 10–30× the cost: the remainder is the irreducible
  marginal/spectrum incompatibility.
- `tol=10⁻³` stops at 60–100 steps and gets ~70% of the iter20 → fixedpt improvement at about 3.5×
  the cost.
- Zero-lag correlations are accurate throughout (mean error 0.001–0.004). Lagged
  correlation error (xclag) does not change with iterations: it is the circular-block
  artefact.
- `spec-out` gives exact spectra but distorts the marginals of spiky features
  (max sorted difference 1.7–1.9 SD on real data, against 0 for the remap stage).
- The spread across surrogates (SD in [] in the E10 output) is about 10× smaller than the
  between-setting differences, so these error rankings are stable.

**By frequency** (SHHS 11 features, shhs1-201924; relative error, iter20 → iter200 → fixedpt)

| Hz | 0–0.01 | 0.01–0.02 | 0.02–0.05 | 0.05–0.1 | 0.1–0.2 | 0.2–0.5 |
|---|---|---|---|---|---|---|
| amplitude | 0.077 → 0.054 → 0.051 | 0.080 → 0.054 → 0.053 | 0.097 → 0.068 → 0.066 | 0.125 → 0.091 → 0.088 | 0.132 → 0.097 → 0.096 | 0.146 → 0.114 → 0.112 |
| cross-spectrum | 0.132 → 0.095 → 0.084 | 0.136 → 0.094 → 0.091 | 0.127 → 0.085 → 0.082 | 0.237 → 0.175 → 0.166 | 0.255 → 0.189 → 0.183 | 0.250 → 0.191 → 0.187 |
| rel. phase (rad) | 0.089 → 0.061 → 0.059 | 0.086 → 0.062 → 0.060 | 0.106 → 0.075 → 0.073 | 0.154 → 0.114 → 0.110 | 0.182 → 0.138 → 0.135 | 0.208 → 0.162 → 0.159 |

SHHS 32 EEG bands (shhs1-201924), iter20 → fixedpt: amplitude 0.052 → 0.032 (below 0.01 Hz) up to
0.107 → 0.073 (0.2–0.5 Hz); cross-spectrum 0.082 → 0.050 up to 0.201 → 0.134.

**Infraslow frequencies are the best preserved**, not the worst: in every data set the
relative error rises monotonically with frequency (synthetic M=32: amplitude 0.022 below
0.01 Hz against 0.158 at 0.2–0.5 Hz). Low-frequency bins carry most of the power, and
the rank remap mostly perturbs fine structure. Two caveats:
- With 300 s blocks the lowest represented frequency is 1/300 Hz. Slower variation exists
  only as differences between block means, which each surrogate keeps exactly (DC copied).
  Infraslow dynamics below ~0.003 Hz are therefore fixed by `block-sec`, not randomized.
- On real data the cross-spectral error roughly doubles above 0.05 Hz (0.13 → 0.24 at iter20).
  That is where respiratory-cycle and arousal-scale (10–20 s) coupling sits.

**Effect on enrichment, relative to null-seed variability (E11).** 150 fixed candidates
per duration (15 s, 60 s) were evaluated over the discovery prevalence grid under each
setting with three null seeds (`nreps=10`; the seed changes only the surrogates). dLF =
log2 fold at a fixed radius minus iter20's, with the same seed. Seed |dLF| = mean
absolute difference between null seeds within a setting.

| data | variant | T_SURR (s) | dLF all | dLF top-10 | seed \|dLF\| all / top-10 | top-10 Jaccard vs iter20 (15 s, 60 s) | across seeds, same setting |
|---|---|---|---|---|---|---|---|
| shhs1-201924 | iter50 | 5.2 | −0.039 | −0.085 | 0.068 / 0.112 | 0.82, 0.88 | 0.62, 0.77 |
| | iter100 | 10.0 | −0.054 | −0.111 | 0.066 / 0.104 | 0.82, 0.94 | 0.67, 1.00 |
| | iter200 | 19.3 | −0.063 | −0.124 | 0.064 / 0.088 | 0.77, 0.94 | 0.72, 1.00 |
| | tol 10⁻³ | 7.1 | −0.051 | −0.112 | 0.067 / 0.106 | 0.82, 0.94 | 0.62, 0.88 |
| shhs1-200001 | iter50 | 5.1 | −0.023 | −0.045 | 0.046 / 0.085 | 0.77, 0.88 | 0.54, 0.62 |
| | iter200 | 19.3 | −0.037 | −0.072 | 0.046 / 0.090 | 0.74, 0.82 | 0.58, 0.67 |
| | tol 10⁻³ | 6.4 | −0.028 | −0.055 | 0.047 / 0.087 | 0.77, 0.88 | 0.58, 0.67 |
| shhs1-201924, 32 EEG bands | iter50 | 15.0 | −0.036 | −0.092 | 0.081 / 0.128 | 0.77, 0.72 | 0.54, 0.54 |
| | iter100 | 29.4 | −0.060 | −0.147 | 0.081 / 0.113 | 0.82, 0.67 | 0.59, 0.54 |
| | iter200 | 58.4 | −0.074 | −0.178 | 0.083 / 0.114 | 0.72, 0.51 | 0.47, 0.50 |
| | tol 10⁻³ | 29.6 | −0.061 | −0.145 | 0.083 / 0.118 | 0.82, 0.59 | 0.59, 0.58 |

(iter20: T_SURR 2.0–2.1 s for 11 features, 6.0 s for 32; across-seed Jaccard 0.62/0.88, 0.54/0.72 and 0.56/0.51; top-10 seed |dLF| 0.109, 0.095 and 0.152.)

- **Convergence lowers enrichment systematically.** For the top candidates, log2 fold
  falls by 0.07–0.12 with 11 features and 0.15–0.18 with 32 EEG bands (fold −5% to −12%).
  The sign is the same for every setting and recording. A less accurate null
  over-states enrichment, as found in E9, and more so with more features.
- **The size grows with feature count, relative to Monte Carlo noise.** The seed-to-seed
  difference at `nreps=10` is 0.09–0.11 (11 features) and 0.11–0.15 (32 bands). With 11
  features the convergence shift is comparable to seed noise; with 32 bands it exceeds
  it. Unlike seed noise, it is a bias: more realizations do not remove it.
- **Rankings change about as much from convergence as from the null seed.** Top-10
  overlap with iter20 is 0.51–0.94, against 0.47–1.00 between seeds of the same setting.
- **`tol=10⁻³` captures 75–90% of the shift** at 3–5× the surrogate time. Surrogates are
  25% of total discovery time at iter20 (11 features), so total time rises roughly 1.6–2×.
- Under `select=recur`, IAAFT settings change only the reported fold, not which motifs
  are found.

### Limitations

- In the returned surrogates, spectra and cross-spectra are approximate. The errors are
  largest with many features, short blocks or skewed data, and reached 20% in cross-spectrum
  on real 32-band EEG envelopes.
- The default still runs a fixed 19 steps without checking convergence. `iaaft-tol`
  provides a relative-tolerance rule; the default has not been changed (see E10/E11).
- Even at a fixed point, the remap stage does not reproduce the spectra exactly. Exact
  marginals and exact spectra are generally incompatible, so a residual error of the
  order of the converged values below always remains with `iaaft-out=marg`.
- Short blocks are treated as periodic. End-point mismatch and circular lagged correlations
  are not corrected; TISEAN recommends end-matched segments.
- Residual artificial higher-order dependence appears with skewed marginals. Use `log=` for
  power-like features.
- **Data hygiene (resolved by the feature pipeline):** sinc-resampled envelopes produce
  scattered values ≤ 0 next to large transients (542 of 22,519 valid rows across 32 bands
  in one recording; 315 of 21,375 in another, with the local maximum within ±10 s at a
  median 4.5× the channel median). With `log=`, each such sample breaks the run of
  valid data (329 runs, median 39 s). The harness additionally kept only runs ≥ 150 s,
  so only 3,776 samples survived and the earlier 32-band evaluation was biased toward
  long artifact-free stretches. Smoothing with a non-negative 2 s triangular kernel
  and resampling linearly (`MOVING-AVERAGE sig=* hw=1 tri` then `RESAMPLE sig=* sr=1 method=linear`)
  gives no non-positive values. The log-envelopes agree with the sinc version at
  r = 0.95–0.96, and 21,075 of 21,375 samples are now retained. All 32-band results in this note use the
  smoothed pipeline. The 11-feature sets had ≤ 25 such samples per recording.

## Performance

Single-threaded, Apple silicon. 8 h at 1 Hz, 20 features, 500 cands × 20 reps, durations 10/30/120 s:

| | iaaft, 3 separate runs | iaaft, shared (`dur=10,30,120`) | mphase, shared |
|---|---|---|---|
| total | 73.9 s | **45.5 s** | 29.8 s |
| surrogates | 45.0 | 15.2 | 0.2 |
| distance profiles (FFT) | 13.7 | 14.5 | 13.7 |
| grid counting + greedy events | 13.9 | 14.6 | 14.3 |
| select / final | <0.05 | <0.05 | <0.05 |

That is 31,500 profiles and 9.1e8 window distances. One FFT profile takes about 0.4 ms
regardless of m; one IAAFT surrogate takes 0.74 s (20 iterations). Real PSG (11 features,
~6 h valid, `dur=15,30,60,120 cands=300 nreps=10`) takes **~9 s per subject**.
`timing=T` writes this breakdown (T_SURR, T_PROF, T_COUNT, ...).

## Simulations (`tests/motif_sim.cc`)

Background: 4 features at 1 Hz, 4 h. Feature A has a narrowband AR(2) component
(30 s period) plus AR(1). Feature B carries a 5 s lagged copy of that narrowband
process (continuous cross-feature coupling). C and D are AR(1). Events (60) have
variable duration (14–28 s) and amplitude (0.6–1.4 × 4 SD). Each event is a
chirped burst in A (0.05→0.15 cycles/s), a bump in B at a duration-scaled lag
(±2 s jitter), and a dip in C. Defaults: m=20, cands=200, nreps=8, min-occ=15.

**E1, null × score.** Top-1 precision is the fraction of occurrences overlapping
a planted event. With events present:

| | kl | cdf | excess | logfold | soft |
|---|---|---|---|---|---|
| iaaft | 0.01 | 0.01 | 0.00 | **1.00** | **1.00** |
| mphase | 0.00 | 0.00 | 0.00 | 0.95 | 1.00 |
| shift | 0.00 | 0.00 | 0.00 | 1.00 | 1.00 |

Without events (background only), maximum top-1 fold was 2.0–2.2 under iaaft/mphase and 3.4–4.7 under phase/shift.
Phase and shift destroy the real cross-feature coupling, so ordinary background looks enriched.

- **KL/CDF/EXCESS fail in this harder scenario.** They pick high-support
  background templates (N≈100–200, fold ≈1.3) over the event motif (N≈18,
  fold ≈4). The Phase 1 single-bump simulation had hidden this.
- **logfold and soft recover the events** under every null. Recall per motif is about 0.3: variable
  events fragment across several families, and phase/shift/mphase return 2–3
  event families in their top 5.

**E2, seeds (6 seeds).**
- soft: top-1 is an event motif for 5 of 6 seeds (precision 1.00). Occurrence-set
  agreement between seeds is low (0.23), because different seeds find different
  sub-variants of the warped events.
- kl: top-1 is an event motif for 1 of 6 seeds.

**E3, sensitivity (soft).**
- Results are stable for cands 50–500, nreps 2–20 and pmax 0.02–0.25.
- min-occ matters:
  - min-occ=5 finds tight clusters (fold 20, recall 0.10);
  - min-occ=40 exceeds the number of well-matching events, and the event motif is lost.
- min-fold=2 removed every motif from the background-only data while keeping the event motif.
- m=10 and m=40 also recover the events.
- nreps=2 is noisier (background max fold 2.8).

**E4, nonstationary amplitude (70% slow amplitude modulation, 90 min period).**

| block-sec | 0 (whole record) | 3600 | 900 | 300 |
|---|---|---|---|---|
| AM-only, max fold (soft) | 423 | 76 | 2.3 | 2.0 |

A whole-record null of a modulated recording produces spurious motifs at the
high-amplitude phase, whatever the null model or score. Block-wise nulls
(`block-sec`) fix this. **But with events added, block-wise nulls did not bring
the events to the top** (top-5 precision 0, except one family at 0.88 under kl).
Modulation changes event amplitude in scaled units, so the template matches only
part of the events.

**E5, transfer (discover in A, apply unchanged to B).** B has different per-feature gain and offset,
30% more background and 40 events.
- With A's scaling (`renorm=F`): **zero matches** in B.
- With `renorm=T`: the event motif transferred with precision 1.00 but recall 0.10–0.17 (N=4–7, fold 4–13).
  On an event-free B, one motif gave 3 false matches.
- Radii chosen near min-occ are tight, so recall in a new recording is low.

## Real PSG workflow (existing Luna commands)

Four SHHS-1 recordings with NSRR XML (staging, arousals, apneas/hypopneas,
desaturations, SpO2 artifacts). Feature derivation; every parameter was checked in cmddefs:

```
SIGNALS keep=EEG,EMG,THOR_RES,ABDO_RES,NEW_AIR,H.R.,SaO2
HILBERT sig=EEG f=0.5,4 tag=DELTA
HILBERT sig=EEG f=4,8 tag=THETA
HILBERT sig=EEG f=8,12 tag=ALPHA
HILBERT sig=EEG f=11,15 tag=SIGMA
HILBERT sig=EEG f=15,30 tag=BETA
HILBERT sig=EMG f=10,50 tag=HF
HILBERT sig=THOR_RES,ABDO_RES,NEW_AIR f=0.1,0.8 tw=0.1 tag=RESP
SIGNALS drop=EEG,EMG,THOR_RES,ABDO_RES,NEW_AIR
RESAMPLE sig=* sr=1
RENAME sig=SaO2,H.R.,EEG_DELTA_ht_mag,EEG_THETA_ht_mag,EEG_ALPHA_ht_mag,EEG_SIGMA_ht_mag,EEG_BETA_ht_mag,EMG_HF_ht_mag,THOR_RES_RESP_ht_mag,ABDO_RES_RESP_ht_mag,NEW_AIR_RESP_ht_mag new=SPO2,HR,DELTA,THETA,ALPHA,SIGMA,BETA,EMG,THOR,ABDO,AIRF
WRITE edf-dir=feat/ edf-tag=f1hz sample-list=feat.lst with-annots
```

This takes about 9 s per recording. The RENAME is needed: EDF labels are 16 characters, and
`THOR_RES_RESP_ht_mag` would otherwise be truncated. The results below used this sinc
`RESAMPLE`. The repository version (`tests/motif/psg/feat.txt`) replaces it with
`MOVING-AVERAGE sig=* hw=1 tri` + `RESAMPLE sig=* sr=1 method=linear`, which cannot
produce non-positive envelope values (see the IAAFT limitations, "data hygiene").

Discovery, comparison of nulls, and save/apply:

```
MOTIF sig=SPO2,HR,DELTA,THETA,ALPHA,SIGMA,BETA,EMG,THOR,ABDO,AIRF
      log=DELTA,THETA,ALPHA,SIGMA,BETA,EMG,THOR,ABDO,AIRF
      excl=W,SpO2_artifact|SpO2_artifact
      dur=15,30,60,120 cands=300 nreps=10 null=iaaft,shift select=enrich score=soft
      block-sec=300 top=5 occ=T save=subj.motifs
MOTIF motifs=subj.motifs renorm=T excl=... nreps=10 null=iaaft,shift block-sec=300 occ=T curves=T
MOTIF sig=... log=... excl=... diag=T diag-only=T null=iaaft,mphase,phase,shift
```

Annotation class names differ between NSRR XML versions: `W` vs `SDO:WakeState`.
A class that is not found only triggers a warning, so both names can be listed.

The findings below were obtained with enrichment selection (the only mode at the time;
now `select=enrich`). Recurrence-mode results on the same data are summarized under
"Recurrence vs. enrichment".

## Real PSG findings (4 SHHS subjects; small n, exploratory)

1. **Block concentration.** With `block-sec=900`, a motif's occurrences often sat
   in one block (median max-block share 0.33–0.44; e.g. 15 of 22 in one
   15 min block). These reflect a persistent local state recurring within a bout,
   not recurrent events. `block-sec=300` reduced the share to 0.14–0.18.
   `min-blocks=8` had less effect.
2. **min-occ binds.** With logfold/soft, most reported motifs have N = min-occ + 1
   or 2. The radius optimizer goes to the smallest support allowed. Reported folds
   are therefore those of a tight neighbourhood, and depend on min-occ.
3. **Calibration (E6, offline).** The identical discovery was run on 8 IAAFT surrogates of
   each recording, treating each surrogate as if it were observed data ("null discovery").
   - Across subjects, **39 of 80** observed motifs (soft, 4 durations × top 5) exceeded
     the maximum score of all 8 null discoveries. Per subject: 11, 4, 13 and 11 of 20.
   - Real data therefore contain more recurrent structure than the IAAFT null.
   - Margins are modest. Fold is 2–4 at 15–30 s, against null-discovery maxima of 1.5–1.9.
     At 60–120 s it is 1.2–1.8, against null-discovery maxima of 1.2–1.8.
4. **What was found.** Occurrences were scored against NSRR events relative to the
   base rate for all valid windows of the same length:
   - The strongest short motifs (shhs1-200167, 15 s) are a recovery pattern: HR
     falling from elevated, SpO2 rising, airflow increased. They co-occur with
     desaturations at 3.1–3.3× the base rate and with respiratory events at 1.6×.
   - Without strata, some 30 s motifs are N3-specific (95% of occurrences in N3).
   - With `strata=N1,N2,N3,R`, these drop out. The 60–120 s motifs become EMG+/BETA+
     bursts that overlap arousals at 2.5–3× the base rate.
   - Template amplitudes are modest (≤1.3 robust SD).
   - In the severe-OSA subject, respiratory events overlap 59–91% of all windows,
     so event alignment is uninformative there. Its periodic apnea cycling is
     preserved by the null (see above).
5. **Cross-individual transfer.**
   - Fixed scaling (`renorm=F`): no matches in any other subject.
   - `renorm=T` at the saved radius: 0–60 matches, mostly far fewer than in the source.
   - With `curves=T`, the best fold over radii with ≥20 matches in the targets had a median of 1.2–1.5,
     at 1.1–1.8× the saved radius. The source median was 2.0–2.2. The best-over-radii
     value is optimistic: no correction for choosing the radius.
   - Individually discovered motifs therefore transfer only weakly and need a looser radius.

## Limitations (current approach)

- **Null-free recurrence cannot separate weak recurring structure from chance
  resemblance.** Smooth, low-dimensional windows resemble each other by chance at a
  relative distance fixed by their degrees of freedom. With `select=recur`, such
  templates can rank among the top motifs (E12: noise templates at ranks 2–3 next to
  periodic breathing; weak warped events not recovered). Read recurrence together with
  REL_DIST, BLOCKS/COVERAGE and the reported fold. Persistent states (e.g. N3) are
  legitimately recurrent; use `strata=` to condition on them.
- **The automatic recurrence radius is relative to the recording.** It depends on the
  candidate population, so counts are not comparable across recordings or durations
  without a fixed `rec-r`.

- **Scores are uncalibrated.** Best-of-selection inflation is substantial (null
  discoveries reach fold 1.5–1.9). The E6 offline null discovery is the only
  calibration available, and it is not in the command.
- **KL/CDF/excess (`kl` is the default) select broad background templates**
  whenever the data have structured background. logfold/soft were better in every
  simulation, but they push support to min-occ. The default has not been changed yet; this
  is an open decision.
- **Fixed radius in absolute scaled units** is fragile across recordings: gain,
  offset and noise-level differences remove matches. `renorm=T` corrects offset and scale
  only. A prevalence-defined radius (choose r in the target to match a quantile)
  would be a new feature and has not been added.
- **Variable events fragment.** Warped or chirped events split across families (recall
  ≈0.3 per motif). Euclidean distance has no time-warping or amplitude invariance.
- **Discovery is per recording.** There is no pooled multi-subject discovery in the
  command, so population-level discovery currently means discovering per subject
  and cross-applying.
- **Nonstationarity** needs `block-sec` (~300 s for sleep) or `strata=`. Under
  slow amplitude modulation, events are still masked even with block nulls (E4).
- All real-data results come from 4 SHHS-1 subjects with one EEG channel.

## Implemented vs. deferred

Implemented:
- Phase 1, plus parts of Phases 2 and 5: the items listed in the previous version of this note.
- Shared surrogates across durations and candidates.
- `score=` kl/cdf/excess/logfold/soft.
- Multi-`null=` comparison at the selected radius (MOTIF×NULL).
- `curves=T` (MOTIF×NULL×RIDX).
- `diag=T`/`diag-only=T` observed-vs-surrogate diagnostics (SRC×CH, SRC×CH×LAG,
  SRC×CH×B, SRC×CH1×CH2, SRC×CH1×CH2×B).
- `renorm=T` for apply mode.
- `timing=T`.
- `select=recur|enrich` (recurrence default), `rec-r=auto|<fraction>`, `null=none`;
  D_REF/REL_RADIUS/REL_DIST and REC_R outputs.
- IAAFT options `iaaft-out`, `iaaft-iter`, `iaaft-tol`, `iaaft-rot`, `iaaft-init`, `iaaft-tisean`.
- cmddefs entries for all of the above.

Deferred:
- Phase 3 (feature-specific profiles, subspace selection).
- Group weighting.
- Boundary refinement.
- Progressive screening.
- Block-permutation null.
- In-command calibration.
- Prevalence-matched radius for transfer.
- Pooled multi-recording discovery.
- Partial-feature validity.
- Circular features.
- Distance-trace output.
- Multithreading.
- Storing IAAFT settings in saved motif files.
- Recurrence statistics beyond a single radius (e.g. k-NN distance profiles, recurrence curves).
