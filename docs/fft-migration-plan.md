# Luna FFT migration and multichannel performance plan

## Implementation and local validation

PocketFFT is now the default. The [transform API](../fftw/transform.h) borrows contiguous buffers and accepts packed batches. Welch batches windows, MTM batches tapers and PSI batches channels. GFT gathers strided samples into a packed buffer. RESAMPLE stays separate. The [build instructions](../README.md) retain an optional FFTW3 build for comparisons while release testing is pending.

Both backends passed 312 integrated tests on macOS. Across 203,125 CLI rows, the updated FFTW3 build matched the original within a relative tolerance of `1e-5` or absolute tolerance of `1e-9`. PocketFFT exceeded both limits on one row. Gamma power after filtering changed from `3.51132e-05` to `3.51085e-05` with quantized sample storage. The printed values agreed with quantization disabled. Runs with PocketFFT thread limits of one and four produced byte-identical output on this comparison set.

### 64-channel timings

Median wall time in milliseconds across five runs after one warmup on a synthetic 120-second EDF at 128 Hz. The order of builds alternated. Timings include CLI startup and output formatting with stdout redirected to `/dev/null`.

| Command | Original FFTW3 | Updated FFTW3 | PocketFFT | PocketFFT, up to 4 threads |
|---|---:|---:|---:|---:|
| `PSD spectrum` | 38.02 | 37.28 | 34.75 | 34.34 |
| `MTM` | 115.32 | 111.09 | 110.78 | 111.97 |
| `COH` | 307.02 | 134.85 | 134.26 | 133.52 |
| `PSI` | 598.64 | 490.12 | 481.77 | 487.11 |
| `FILTER bandpass=1,25 tw=1 ripple=0.01` | 59.34 | 35.90 | 34.40 | 34.47 |
| `SPINDLES fc=12,13.5` | 453.00 | 368.94 | 331.16 | 331.40 |

Most of the COH and FILTER gains also appeared with FFTW3 after changing buffer reuse and accumulation. A higher thread limit only affects eligible batches and gave no consistent advantage here. Keep one FFT thread as the default. Longer recordings and release builds on other platforms still need validation.

Use [the timing harness](../tests/fft_benchmark.py) on an EDF with at least two channels at the same sampling rate. The default workload runs the six commands above. Pass `--sig C1,C2` to select channels or use repeated `--command` arguments for a smaller workload.

```sh
python3 tests/fft_benchmark.py recording.edf ./luna --threads 1 4
python3 tests/fft_benchmark.py recording.edf ./luna-fftw ./luna --command COH --command PSI
```

## Original review and plan

The remaining sections describe the working tree at `8180189`, including local changes such as `dsp/arousals2.cpp`. Line numbers and descriptions of the original implementation refer to that snapshot.

## Recommendation

Move the transform itself behind a small C++17 interface. Keep windowing, spectral estimates, normalization and command output in Luna. Use separate FFTW3 and PocketFFT builds for the transition, with FFTW3 as the initial reference. Establish serial parity, switch the default, retire FFTW3 from supported builds, then optimize repeated transforms and parallel execution against the saved baseline.

Start with **Welch** for power and normalization, **PSI** for direct multichannel complex output, and **blocked FIR** for convolution and memory use. Together they exercise the three main data flows. Treat CWT and SPINDLES as required acceptance cases for complex phase, timing and event decisions.

### Implementation sequence

| Step | Deliverable | Exit criterion |
|---|---|---|
| 0 | Capture reference results, workload sizes, cold and warm timings, and memory on the current FFTW build. Inventory undefined behavior below. | Reproducible inputs, outputs and build details exist before changing the wrappers. |
| 1 | Introduce typed transform views, reusable execution state, and isolated implementations. Test FFTW and PocketFFT on identical inputs. | Both pass independent DFT checks, bounds, preservation and scaling tests. Existing commands still run through the reference path. |
| 2 | Adapt `FFT`, `real_FFT`, `real_iFFT` and COH. Route each build through its selected implementation. Resolve the real-spectrum and lifetime issues below. | Reference-backed adapter matches defined old behavior. PocketFFT matches it on the same fixtures. The two builds can temporarily still link FFTW for unmigrated sites. |
| 3 | Port FIR response, MOTIF, GFT and the standalone test. Isolate version reporting and remove header leakage. | A clean PocketFFT build succeeds without FFTW headers, archives or runtime libraries. All supported commands, library targets and standalone tests pass. |
| 4 | Switch defaults, verify releases and retain a reproducible FFTW comparison revision. Then retire the FFTW adapter, selection flag and dependency plumbing. | Release packages pass platform tests and carry the PocketFFT license. The archived reference can reproduce numerical and timing comparisons. |
| 5 | Measure one change at a time on serial PocketFFT, then evaluate batches and bounded parallel work. | Keep changes that improve representative command timings within the memory budget and pass the same numerical and event checks. |

## Direct FFTW3 inventory

All observed calls use double precision and one-dimensional transforms. `N` means transform length and `K = floor(N/2) + 1` means the number of complex bins in a real spectrum. R2C, C2R and C2C denote real-to-complex, complex-to-real and complex-to-complex transforms.

| Source | Current calls | Migration |
|---|---|---|
| [FFT](../fftw/fftwrap.cpp) 58–265 | `fftw_plan_dft_1d` with `FFTW_FORWARD` or `FFTW_BACKWARD`, `FFTW_ESTIMATE` and `fftw_execute`. Two complex arrays of length N. Real input is expanded, optionally windowed and padded. Complex input is copied and padded. | Use C2C with explicit direction. Retain the full spectrum for existing callers. |
| [real_FFT](../fftw/fftwrap.cpp) 332–486 | `fftw_plan_dft_r2c_1d`, `FFTW_ESTIMATE`, `fftw_execute`. Allocates N complex slots for K valid outputs. | Use R2C, expose K valid bins and provide an explicit compatibility path for callers expecting N. |
| [real_iFFT](../fftw/fftwrap.cpp) 548–675 | `fftw_plan_dft_c2r_1d`, `FFTW_ESTIMATE`, `fftw_execute`. Copies `Ndata` complex values to N slots. FFTW needs K inputs. | Use C2R with explicit real length. Read only the needed bins and scale in the adapter. |
| [FIR response](../dsp/fir.cpp) 1244, 1364–1420 | `fir_t::outputFFT` uses `fftw_plan_dft_r2c_1d` with `FFTW_MEASURE` and `fftw_execute` at `max(2048, tap count)`. | Preserve the response grid, gain, phase and reporting. This is separate from filtering samples. |
| [MOTIF](../dynamics/motif-core.cpp) 219–234, 328–454 | Overlap-save distance engine creates R2C and C2R plans with `FFTW_ESTIMATE` and calls `fftw_execute_dft_r2c` and `fftw_execute_dft_c2r` on its scratch arrays. Stores interleaved chunk spectra and applies `1/L` to dot products. | Maintain prepared spectra, chunk boundaries, weights, lag extraction and scaling. |
| [MOTIF](../dynamics/motif-core.cpp) 500–707, 1615–1647 | Surrogates reuse block-length R2C and C2R plans. Welch auto/cross diagnostics reuse a segment R2C plan. All use `FFTW_ESTIMATE` and `fftw_execute`. | Preserve random draw order, DC/Nyquist treatment, phase relationships and IAAFT iteration order. Preserve diagnostic Hann and 50% overlap. |
| [GFT](../dsp/gft.cpp) 31–49, 280–318 | `fftw_plan_many_dft`, rank 1, `howmany=1`, in-place interleaved complex samples, arbitrary stride, both directions, `FFTW_ESTIMATE` and `fftw_execute`. Divides inverse by the band length. | Preserve the compiled Stockwell routines and public signatures. Use a small gather/execute/scatter bridge for raw interleaved doubles if typed access is unsafe. Verify stride 1 and column stride with sentinel gaps. No registered Luna command or external in-tree caller was found. |
| [Standalone MOTIF simulation](../tests/motif_sim.cc) 556–566 | `fftw_plan_dft_r2c_1d`, `FFTW_ESTIMATE` and `fftw_execute`. [Runner](../tests/motif/run_eval.sh) links FFTW independently. | Link the selected transform implementation directly. Keep this small program independent of CLI globals. |

The owning FFTW paths use `fftw_malloc`, `fftw_free` and `fftw_destroy_plan`. GFT operates on caller memory and destroys its plan after each call. There is no true FFTW batch, wisdom setup or FFTW thread initialization in the reviewed paths.

[main.cpp](../main.cpp) 37 and 571 includes the header and reports `fftw_version`. [fftwrap.h](../fftw/fftwrap.h) exposes FFTW types through [luna.h](../luna.h) 88. [cwt-design.h](../dsp/cwt-design.h) 31 also includes FFTW. [cohfft.cpp](../fftw/cohfft.cpp) 102–107 reaches into `real_FFT` through friendship for the normalization and raw output. Replace that access with read-only coefficients and an explicit scale.

## Analysis inventory

These are the transform sites and their main downstream consumers. A command may use several paths depending on its options. File names below are relative to the repository root.

| Path | What currently runs | What to preserve or measure |
|---|---|---|
| PSD and Welch | `spectral/welch.cpp:526,567` takes a sample view when possible. `fftw/fftwrap.cpp:685,841,936` creates one real plan per `PWELCH` and reuses it for overlapping segments. | Preserve sample-rate rounding, epoch preprocessing, segment count and increment, exact vs padded FFT length, window energy, mean/median, log-SD, adjacent bins and band outputs. Reuse workspace across compatible epochs. |
| Additional Welch users | `spectral/irasa.cpp:392,433,450`, `pops/indiv.cpp:1290`, `suds/features.cpp:681`, `stats/dpp.cpp:742`, `artifacts/artifacts.cpp:153`, `dynamics/e-cycles.cpp:397`, `lunapi/segsrv.cpp:228`. Also `dsp/` files `combine_emg.cpp:444`, `ecgsuppression.cpp:1752`, `polarity.cpp:603–604`, `qc.cpp:1072,1716,2282,2638` and `wrappers.cpp:481` via `ctypes.cpp:481`. | Verify feature values as well as PSD bins for learned models, QC, ECG/RR, EMG and SIGSTATS. IRASA calls Welch on original, upsampled and downsampled data. |
| MTM | `spectral/mtm/mtm-wrapper.cpp:307,602` caches tapers by segment size. `mtm.cpp:94,198,606` reuses a real plan across segments and DPSS tapers, with power-of-two padding and no additional window. `spectral/mt_spectrogram.cpp:67` uses the same engine. | Fuse taper multiplication with input preparation. Preserve per-taper power, adaptive weighting, restricted segments and frequency grids. |
| COH | `dsp/coherence.cpp:224,275–340` prepares spectra by channel before pairing. `fftw/cohfft.cpp:32–167` stores coefficients by channel, frequency and segment, then computes auto/cross products. Also `pops/indiv.cpp:1130,1694` and `stats/dpp.cpp:910`. | Preserve `X * conj(Y)` and COH's own factor of twice the window normalization. Separate preparation from pair time. Make the static `coherence_t::precoh` instance-owned before concurrent use. |
| PSI | `dsp/psi.h:51`, `dsp/psi.cpp:331,649–766` and `stats/dpp.cpp:971`. One real plan per PSI object. Copies epoch and segment matrices, applies `hanning_window`, copies columns into the FFT and materializes a vector per spectrum. | Pack windowed columns directly from the source into a reusable slab. Write K bins per channel directly. Preserve pair orientation, frequency indexing, jackknife and signed results. |
| CWT and CWT-DESIGN | `cwt/cwt.cpp:123–270,357–484` uses C2C for data, complex kernels and inverse products. Ordinary CWT reuses the data transform for fixed-length alternate wavelets. Wrapped CWT transforms data once per run. `dsp/wrappers.cpp:97–99` can invoke one run per frequency. `dsp/cwt-design.cpp:97` transforms the wavelet. | Keep complex phase, kernel rescaling, padding, trial geometry, wrapping and trimming. Reuse data spectra across frequencies with identical input and padded geometry, including across the outer wrapper loop where possible. |
| SPINDLES and other wavelet users | `spindles/spindles.cpp:680–694,4695` runs wavelet banks, `:4235` uses Hann R2C per spindle for modal frequency. Also FIR at `:3324,3348` and Hilbert at `:733,1533`. See `spindles/plot-spindles.cpp:348` and `dsp/` files `fiplot.cpp:763`, `pac.cpp:191,201`, `peri.cpp:458`, `conncoupl.cpp:488,530`. | Compare coefficients, thresholds, detections, timing, instantaneous frequency and coupling, including the alternate FIR/RMS route. |
| FILTER and FIR design | `dsp/fir.cpp:722,812,1464–1540`. Each FFT block calls whole-vector convolution with two full C2C forwards, multiplication and a manually scaled complex inverse. The default block size is 65,536 output samples. Zero requests the whole trace. `:366` uses R2C for Gaussian response. | Preserve centered delay, neighboring samples and edge padding. Time repeated filter transforms and block copies. Cover filtered Hilbert, slow waves, spindles, PLM, ECG, polarity, ripples, EDF insertion/alignment and RUN-POPS preprocessing where enabled. |
| Gaussian, line noise and synthesis | `dsp/ngaus.cpp:66–76`, `dsp/ged.cpp:301`, `dsp/linedenoiser.cpp:134–213`, `dsp/simul.cpp:467,473,878,1030` and `dsp/freqsampling.cpp:43–113`. R2C/C2R, including synthesized or modified spectra. | Review all N-length loops before shortening outputs. Preserve frequency grids, gain, noise replacement, RNG order and inverse scaling. |
| HILBERT | `dsp/hilbert.cpp:48–133` uses optional FIR, R2C, an N-bin analytic spectrum and inverse C2C. Paths include `dsp/` wrappers, SYNC, CFC, PCOUPL, GED, EMD, DFA, polarity, ripples, TCLST, arousals2, plus slow waves, SPINDLES, DPP and `lunapi/segsrv.cpp:1976`. | Double positive bins except DC and even Nyquist, zero negative frequencies and retain complex time output. Check wrapped phase differences where amplitude is meaningful. |
| ACF and XCORR | `dsp/acf.cpp:83–106` uses demeaned data padded to 2N, then C2C power and inverse. `dsp/xcorr.cpp:259–316` uses two forwards, conjugate product and inverse at the next power of two covering linear correlation. Also `dsp/ctypes.cpp:1769`, `dsp/peri.cpp:293,366`, `edf/insert.cpp:389`. | Preserve lag sign, centering, tie behavior, normalization and max-lag truncation. Consider R2C/C2R after parity. |
| Raw and short spectra | `dsp/wrappers.cpp:507,573,593` covers FFT and `--fft`. `edf/slice.cpp:521,584,678`, `staging/zratio.cpp:129`, `dsp/dfa.cpp:382`, `dsp/qc.cpp:556`, `dsp/arousals.cpp:646,852` and `dsp/arousals2.cpp:798,804,954,1331,1751` use C2C on real input. `dsp/sync.cpp:101`, `lunapi/segsrv.cpp:1121` and `fftw/fftwrap.cpp:1042` use R2C. | Keep raw/scaled coefficients, command-specific amplitude and power conventions, phases, band boundaries and server window sampling. Arousals and the server already reuse plans in their inner loops. |
| Independent and development code | Catch22 has its own C FFT in `stats/catch22/fft.c`, used by `CO_AutoCorr.c` and `SP_Summaries.c`. `spectral/mtm/jrealft.cpp` calls `jfour1.cpp` in the legacy path exercised by `dummy.cpp:1669`. `dummy.cpp` also exercises wrappers. `pops-online-demo/online/spectral.h` is a local standalone implementation. | Keep independent FFT implementations outside the FFTW dependency removal. The old FIR copies in `dsp/firWindowing/{fir.cpp,filters.cpp,filters.c}` also call FFTW with `FFTW_MEASURE` but are outside `Makefile.sources`. Classify these separately in dependency scans. |

### RESAMPLE stays separate

`dsp/resample.cpp:56` uses libsamplerate's `src_simple` and `:234` implements zero-order hold. Keep their conversion, padding, interpolation and output-length rules independent. For IRASA and any channel-rate matching, run end-to-end checks with identical resampled inputs. Exclude resampling time from FFT-only timing.

## Interface contract

Put the public contract in a small header under `fftw/` and implementation details in a private translation unit. Use the existing C++17 standard. Avoid a new runtime setting in the CLI. A proposed `FFT_BACKEND=fftw3|pocketfft` make variable selects one implementation per build during validation. Keep the existing `FFTW=` installation prefix separate. Add backend-specific object directories or a mode stamp so switching in the same tree cannot silently reuse old objects. Record the selected library and revision in version output.

### Operations and layouts

| Operation | Input per transform | Output per transform | Direction and scale |
|---|---|---|---|
| `r2c` | N real doubles | K complex doubles | Negative exponent, raw |
| `c2r` | K complex doubles | N real doubles | Positive exponent, raw |
| `c2c` | N complex doubles | N complex doubles | Explicit forward or backward, raw |

* Require the logical N for every operation. Both 512 and 513 real samples produce 257 bins. The highest bin is real-only for even N. Ignore imaginary DC and even Nyquist consistently on C2R. A forward followed by the raw inverse returns N times the input.
* Borrow typed pointers with extents in elements, const for inputs and writable for outputs. Supply shape and layout separately from the buffers. Let vectors, valid matrix column views, and contiguous sample views call this API without an intermediate vector. Confirm the lifetime of `edf.sample_view` before reusing its backing scratch or submitting work asynchronously.
* Start with count 1 and contiguous storage. The batch contract is N, count B, input and output element strides, and distances between transform starts, all measured in the respective buffer's element type. A packed real forward uses distances N and K. A regular time-interleaved B-channel input uses stride B and distance 1. Support only layouts with tests. Gather unrelated pointers or differently windowed overlapping segments into bounded scratch when a regular layout cannot express them.
* Validate positive sizes, representable backend dimensions, positive strides and required extent `(B-1)*distance + (length-1)*stride + 1` with checked arithmetic. Reject partial aliasing, overlapping outputs and short buffers before execution. Support exact in-place C2C with identical layout through a mutable entry point. Start with out-of-place real transforms.
* Default to preserving inputs, including C2R. Allow consuming a mutable spectrum only through an explicit overload if measured useful. Plan against private storage. Use caller output buffers directly when valid. A returned scratch view expires on the next execution, resize, reset or destruction. Persistent results such as COH spectra belong to the caller.
* Use noncopyable, movable RAII execution state. Reinitialization and reset must safely release old state, including partially initialized objects. On error, report the operation and dimensions through Luna's error handling at the boundary. A workspace belongs to one active computation. Share only immutable data.

### Backend details

**FFTW3 reference.** Keep plan flags and current direction during parity checks. Reuse plans for matching kind, direction, layout, placement, preservation and alignment classes. Use new-array execution for compatible borrowed buffers. On mismatch use correctly aligned scratch or a matching plan. For preserving C2R, request `FFTW_PRESERVE_INPUT` or copy K bins into reusable input scratch. Serialize planning and destruction, and execute only with separate mutable buffers when parallel. If a batch reference is needed during transition, use rank-one `fftw_plan_many_dft_r2c`, `fftw_plan_many_dft_c2r` and `fftw_plan_many_dft`. [New-array constraints](https://www.fftw.org/doc/New_002darray-Execute-Functions.html) · [Planner flags](https://www.fftw.org/doc/Planner-Flags.html) · [Thread safety](https://www.fftw.org/doc/Thread-safety.html)

**PocketFFT.** Use only the public `r2c`, `c2r` and `c2c` functions. For packed batches use real shape `{B,N}`, transform only axis 1 and convert each stride to bytes once using its own element size. Pass the real output shape to C2R. Set forward true for R2C, false for C2R, factor 1 and one thread initially. The header's `POCKETFFT_CACHE_SIZE` defaults to zero. Reusing Luna's workspace alone does not guarantee internal plan reuse. Compare zero against a small bounded cache and record retained memory with long signals. Keep macro configuration local to the implementation. Define `POCKETFFT_NO_MULTITHREADING` for the existing single-threaded WASM build. [Vendored header](../fftw/pocketfft_hdronly.h) lines 50, 495, 2768, 3383–3477.

The local header and [license](../fftw/pocketfft-LICENSE.md) are untracked at review time. Include both in the implementation change and verify from a clean checkout. The snapshot is the Eigen-specific upstream tag `release_for_eigen`, commit `ea778e37710c07723435b1be58235996d1d43a5a`. The unmodified upstream header SHA-256 is `4983075ffefbeaf02e97c9aaac36df44fb59b977ac8bf38c9efdedd9ba3e63bd`. Luna patches one line: the C++17 `::aligned_alloc` branch is skipped under `__MINGW32__` and `_MSC_VER`, whose C runtime lacks it, so those builds use the header's portable allocator. [Pinned upstream source](https://github.com/mreineck/pocketfft/tree/ea778e37710c07723435b1be58235996d1d43a5a)

### Avoiding copies and preserving semantics

1. **Keep analysis state separate.** Distinguish observed samples `Ndata` from padded N. Retain existing window definitions, detrending order and frequency grid `k * Fs / N`. Preserve current sampling-rate types during parity work. FFT planning does not depend on sample rate, window or band definitions. Cache windows separately by type and data length.
2. **Skip staging where possible.** A full-length unwindowed input may be borrowed directly. Otherwise write transformed samples once into reusable storage, with explicit zero fill for the padded tail on every reuse. Preserve the existing complex-input overload's treatment of windows. For centered or detrended data maintain the same fit domain and arithmetic order.
3. **Compute only requested products.** Keep legacy `apply()` fields valid until callers migrate. Give coefficient-only callers raw output access and power-only callers a reduction that avoids square roots and vector returns. Retain the factor `1/(Fs * sum(w²))` where currently used, the normalization override, and the current doubling rule `0 < k < K-1`. That rule leaves the last positive bin undoubled even for odd N. Test it explicitly and review any scientific change separately. Apply `1/N` exactly once where scaled accessors or manual inverse normalization currently do so.
4. **Resolve the real-spectrum tail before shrinking buffers.** `real_FFT::transform()` and `scaled_transform()` currently read N entries from a buffer with only K initialized FFT bins. Preserve the old N-length accessor with a defined conjugate mirror when a full real spectrum is needed. Use K-bin views internally. Hilbert should construct its analytic spectrum explicitly. Gaussian filtering and line denoising can work on K bins. SIMUL can supply K bins directly. `freqsampling.cpp` uses all N entries for gain normalization, so check its intended frequency grid and normalization against an explicit reference. Undefined tail values cannot serve as a baseline. Test with poisoned spare memory and verify repeatability.
5. **Resolve bounds separately.** `real_iFFT::apply` currently reads `Ndata` entries after only an upper-bound check. Accept a checked K-bin input or a legacy full spectrum through the adapter. Validate all pointer lengths. `average_adjacent()` mutates `cutoff` and indexes `i+1`. Welch invokes it before processing and again inside the segment loop. Test multiple segments and an unpaired final bin. Keep full-resolution workspace immutable in shape and apply any agreed bin reduction once to each segment. Isolate behavior fixes in their own changes so numerical differences have a clear cause.

## Verification and rollout

### Tests before the default switch

* **Primitive checks.** Compare small transforms to a direct DFT with impulses, constants, centered and off-bin tones, complex exponentials, alternating signs and seeded random inputs. Include lengths 1, 2, 3, 7, 15, 16, 255, 256, 257, 400, 512, 513, 800, 1000 and 1024 where supported. Include odd/even padding, round trips, prefilled scratch, misaligned subviews, invalid lengths, alias errors, repeated reset and mixed-size reuse. Compare each batch to individual calls and verify unused stride gaps.
* **Existing checks.** Run `make test` in each build. Retain `filter/blocked-fft-samples`, `motif/fft-vs-direct-and-block-windows` and DPP checks in [tests/tests.cpp](../tests/tests.cpp). Run the MOTIF simulation and the native/browser workload comparison described in [WASM validation](../wasm/VALIDATION.md). A comparison that uses the same wrapper on both sides also needs an independent fixture.
* **Command checks.** Use one small reproducible multichannel recording with known delays, phase shifts, bursts and channel permutations. Include constant and low-amplitude channels, mixed sample rates where supported, gaps and masked epochs. Exercise FFT, PSD options, MTM, COH, PSI, SYNC, both CWT modes, SPINDLES, HILBERT, FIR whole and blocked, ACF, XCORR, SIMUL, MOTIF, IRASA and representative POPS, DPP and API calls. Verify FIR against direct convolution at both ends, every seam and the short final block. Check phase direction with a delayed channel and PSI sign under channel reversal. Check seeded surrogate invariants separately from individual floating-point outputs.
* **Comparison policy.** Compare keys, row counts, channel and frequency labels, masks, lengths, event samples and discrete decisions exactly on stable fixtures. Compare full-precision numeric arrays before CLI formatting. Start with `abs(error) <= 1e-11 + 1e-9 * abs(reference)` on unit-scale fixtures, calibrate per quantity against direct results and repeat runs, and record the largest discrepancy and its location. Use wrapped phase errors above a stated magnitude floor. Match missing and nonfinite classifications, inspect near-threshold event differences and report pre-existing defects separately. Run address and undefined-behavior sanitizers, an uninitialized-read check where supported, and thread sanitization on the parallel path.

### Build and dependency removal

1. Update `Makefile.inc`, `Makefile` (including the explicit static archive prerequisite), `Makefile.sources` and `wasm/Makefile`. The shared source list globs `fftw/*.cpp`, and WASM filters by tracked files. Ensure an inactive backend never requires its third-party headers. Test switching both ways with incremental and clean builds. Rebuild downstream C++ consumers because the wrapper member layout changes.
2. Cover CLI, static and shared libluna, linked utilities, Luna API, standalone MOTIF, and browser builds. Update `main.cpp` version output, `wasm/build.sh`, `tests/motif/run_eval.sh`, `.github/workflows/main.yml` and `scripts/ci/build_linux_portable.sh`. Remove dependency downloads, cache keys, Windows DLL staging, macOS/Linux static links and FFTW license packaging when retired. Include the vendored PocketFFT license in distributed artifacts.
3. Run Linux, macOS Intel/ARM, Windows and WASM jobs from clean environments without FFTW installed. Inspect imported libraries and symbols in binaries and archives, plus link lines for static dependencies. Keep the exclusion checks in `scripts/ci/test_linux_abi.py`, `test_bundle_macos.py` and `check_duckdb.py` effective. Update installation and version examples in the root, online and WASM READMEs and review the archived `archive/link_bin.sh` separately.
4. Before retiring the adapter, save the last dual-build commit and benchmark metadata. If a regression blocks the switch, select the reference build at that revision and isolate the failing workload. After removal, verify that supported sources and build recipes require no FFTW symbols, includes, flags or downloads. Keep the backend-neutral interface.

## Performance experiments after parity

Measure the original FFTW build, FFTW through the adapter, serial PocketFFT through the adapter and each subsequent PocketFFT change. Use identical build flags, input, command options, output mode and machine. Retain the reference executable from each stage. Separate setup from repeated execution and report absolute timings even when quoting speedups.

| Priority | Experiment | Decision metric |
|---|---|---|
| 1 | Reuse buffers, windows and compatible execution state across Welch epochs. Test PocketFFT cache settings and coefficient-only paths. Remove the PSI epoch copy and write directly into channel spectra. | Allocations, bytes staged, setup time, transforms per second and full command time. |
| 2 | Cache FIR kernel spectra by exact coefficients and padded length within a filtering operation. Write directly into the retained output range. Then compare real convolution with current complex convolution. | Samples per second, peak memory and seam parity for short, full and final blocks. |
| 3 | Compare one-thread regular batches with serial calls for PSI channels, MTM tapers, Welch windows and COH channels. Start with B = 1, 4, 8, 16, 32 and handle a partial batch. Benchmark native storage against packing. | End-to-end time including windowing, packing and reductions. For COH and PSI, report pair processing separately. |
| 4 | Reuse CWT data spectra by compatible length and wavelet spectra across channels with identical kernel parameters. Batch a few inverse products at a time. | Time per channel and frequency, peak memory and detected event parity. One complex double array costs about 16N bytes. At N = 8,388,608 that is 128 MiB per array before temporary storage. |
| 5 | Compare PocketFFT's internal batch threading with an outer bounded pool running serial transforms. Test 1, 2, 4 and 8 threads up to available cores. | Wall time, CPU use, throughput per recording and peak memory at each concurrency level. Include multiple subject workers. |

Use 1, 8, 32 and 64 channels at representative 100, 128, 200 and 256 Hz rates. Include short windows, 30-second epochs and a long overnight case. Use at least two channels for pairwise commands. Test sparse pairs and all pairs. At 64 channels there are 2,016 unique unordered pairs. Profile the existing per-pair temporary vectors and repeated auto-products if pair processing dominates. Test cached auto-spectra and streaming cross-product sums independently of FFT changes.

Time input access, setup, preprocessing, FFT, postprocessing, pair reductions, writer and total wall time. Record cold startup, median and spread of at least five warm runs, plus peak resident memory. Keep single-channel and small-job results visible. Preserve serial execution for small cases when batching overhead outweighs the gain.

**Threading boundary.** Keep timeline traversal, shared EDF scratch, writer, logging and result publication on the owning thread. Prepare stable inputs, dispatch independent numerical work to private scratch, and reduce in a fixed order. Make COH state local before concurrency. Preserve RNG order for MOTIF and SIMUL. Budget threads across `workers=N` and any internal library pool, with one parallel layer active at a time. Bound simultaneous batches by measured scratch and output memory. PocketFFT selects available parallel work from the dimensions outside the transform axis. A single vector provides no channel parallelism. Verify repeatability, cancellation and cleanup on partial failures before enabling parallel defaults.
