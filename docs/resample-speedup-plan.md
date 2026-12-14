# Resampling speed-up: fixed-ratio polyphase path (+ optional threading)

> **Status (2026-12-13): implemented, uncommitted.** Polyphase is the
> default (not opt-in as planned): `dsp/resample-poly.{h,cpp}`, called from
> `dsptools::resample()` with an unchanged interface. Global option
> `legacy-resample=T` restores direct libsamplerate. Results are
> bit-identical to libsamplerate in all tests: the polyphase path covers
> any ratio >= 1/16 with <= 4096 distinct filter phases and finite input,
> and falls back to libsamplerate otherwise (no dyadic whitelist needed).
> Halts for `n2 == 0` and short output (Q1/Q2) are in. Threading (#2) not done.

Status: **plan, revision 2** (incorporates the Codex review of revision 1);
since implemented, with the differences noted above.

## 0. Changes since revision 1

| topic | revision 1 | revision 2 (after review) |
|---|---|---|
| order of work | threading first, then polyphase | **polyphase first** (opt-in), threading only if measurements justify it |
| engine switch | global option or argument, default flipping to `poly` | `RESAMPLE engine=src\|poly`, **default `src`** |
| output length | `n * L/M` | **`(int)(n * (sr2/sr1))` exactly as today**; L/M only schedules phases |
| filter arithmetic | exact phases, unrounded increment | **emulate libsamplerate's 12-bit fixed-point** increment, start index and fraction |
| precision | double throughout | **keep float input/output** initially; double is a separate later decision |
| dispatch | any rational L/M under a cap | **small whitelist of validated ratios**; extreme downsampling stays on the legacy path |
| table access | duplicate headers or patch vendor | **reuse the existing headers, vendor source untouched**; measure binary size (native + WASM) |
| caching | cap per tap bank | cap per bank **and** total cached bytes |
| performance claims | 6–9× (scratch, `-ffast-math`) | treated as an upper bound; decide on **production `-O2`, end-to-end timings** |
| wrapper bugs | noted | **fixed separately**: zero-frame returns, zero-length output |

## 1. Background (unchanged in substance)

All sinc resampling goes through `dsptools::resample()` in `dsp/resample.cpp`.
That function calls `src_simple()` from the vendored libsamplerate (2016)
with one of three kernel tables: fastest, medium or best. These are windowed
sinc kernels sampled at `index_inc` points per zero crossing, and their
stop-band attenuation is about 100, 121 and 155 dB respectively.

For each output sample, libsamplerate evaluates the kernel at every tap:
- it computes a 12-bit fixed-point table position,
- linearly interpolates two coefficients,
- and accumulates the products.

When downsampling, the kernel is stretched by `1/ratio`; this is the
anti-aliasing. Nothing is cached between output samples, and the loop
cannot be vectorised.

For a rational ratio `L/M` there are only `L` distinct output phases. So the
interpolated taps can be computed once per phase (polyphase), and each output
becomes one contiguous dot product using the same filter.

The scratch prototype (`-O3 -ffast-math`) was 6–9× faster on one channel. The
review notes that this is a kernel-only figure, from non-production flags.
The real gain must be measured as described in §5.

## 2. Scope

- **New, opt-in only:** a polyphase path inside `dsptools::resample()`,
  selected by `RESAMPLE engine=poly`. The default stays `engine=src`, so
  existing output is unchanged. Other internal callers (POPS, SleepFM, IRASA,
  canonical signals and so on) keep using libsamplerate until validation is
  complete.
- **Unchanged:** the vendored libsamplerate sources, the filter tables,
  quality presets, `zoh` / `linear`, and `resample_channel_zoh()`.
- **Separate fixes to the current wrapper** (§4) go in a separate commit,
  because they change behaviour on the default path.

## 3. Polyphase path

### 3.1 Bit-faithful emulation of libsamplerate

The goal is agreement with `engine=src` at float rounding level, including
the edges. The rules below mirror `sinc_mono_vari_process()` and
`calc_output_single()`.

1. **Output length.**
   `n2 = (int)(n * (sr2/sr1))`, computed from the original double expression,
   exactly as today. Example: 100→58 Hz with 50 inputs gives 28 (because
   `0.58` is inexact), not the 29 that `L/M = 29/50` would give.
2. **Increment.**
   `float_increment = index_inc * min(ratio, 1)`, with
   `increment = lrint(float_increment * 4096)`. This is libsamplerate's
   rounded 12-bit fixed-point step, not the unrounded `einc` that the
   prototype used. The unrounded value changes the effective filter even for
   some integer decimations: 500→100 fastest differed by about 9e-6 relative
   RMS in the review's checks.
3. **Phase and start index.** For output `o`, take the fractional input
   position `rem` (see §3.2), then compute
   `start_filter_index = lrint(rem * float_increment * 4096)`.
4. **Tap positions.**
   - Left half: `start + k*increment`, for k = coeff_count down to 0, with the
     loop running while the position is `>= 0`.
   - Right half: `(increment - start) + k*increment`, with the loop running
     while the position is `> 0`.

   `coeff_count = (int_to_fp(half_len) - start) / increment`, as in the
   source.
5. **Coefficient value.**
   `c[idx] + frac * (c[idx+1] - c[idx])`, where `idx = pos >> 12` and
   `frac = (pos & 4095) / 4096.0`. Compute it in double, as the source does,
   then store the tap.
6. **Gain.** Multiply the output by `float_increment / index_inc`, then
   convert to float.
7. **Precision.** The input is converted to float as now, accumulation is in
   double, and the output is stored as float and then returned as double.
   Whether to drop the float round trip later is a separate, measured
   decision.
8. **Boundary conditions.** Assume zero history before sample 0, as
   libsamplerate's `prepare_data()` does. Assume the wrapper's current 10
   trailing zeros plus libsamplerate's end-of-input zero fill after the last
   sample.

With these rules, each phase's taps are exactly the values libsamplerate
would compute at run time. The remaining differences come only from
summation order (§3.4).

### 3.2 Which ratios are admitted (dispatch whitelist)

libsamplerate advances the position with a double accumulator
(`input_index += 1/src_ratio`, then `fmod_one`). The polyphase path
reproduces its phases exactly only when that accumulation is exact.

**Initial rule:** use polyphase only if all of the following hold:

- `converter` is one of the three sinc presets;
- `sr1` and `sr2` are integers (within 1e-9);
- `1/ratio = sr1/sr2` is a dyadic rational, i.e. exactly representable in
  binary, which makes `input_index` accumulation exact;
- `ratio >= 1/16`. Extreme downsampling stays on the legacy path for now
  (see §4);
- `L <= 256`, each tap bank is at most 8 MB, and the total cached bytes are
  at most 32 MB.

Anything else goes to libsamplerate.

Initial validated set:

| conversion | L/M | 1/ratio |
|---|---|---|
| 256→128 | 1/2 | 2 |
| 512→128 | 1/4 | 4 |
| 512→256 | 1/2 | 2 |
| 200→128 | 16/25 | 1.5625 |
| 100→128 | 32/25 | 0.78125 |
| 500→100 | 1/5 | 5 |
| 128→256 | 2/1 | 0.5 |

Precise test: `sr1/sr2` must equal `M/L` exactly as a double, with `L` a
power of two. Then the running sum stays exact for any realistic n2
(integer part < 2^52 / L). This excludes, for example, 100→58
(1/ratio = 50/29) and 250→128 (125/64 is dyadic and passes, but it is not
in the initial list until tested).

Only after sample-count and phase-alignment tests pass (§6) is dispatch
broadened to other dyadic ratios (e.g. 250→128) and to non-dyadic ones (e.g. 100→58), with explicit handling
of accumulator drift.

### 3.3 Tables and caching

- Reuse the existing coefficient headers (`fastest_coeffs.h`,
  `mid_qual_coeffs.h`, `high_qual_coeffs.h`) by including them in the new
  translation unit (`dsp/resample-poly.cpp`). Vendor sources are not
  modified.
- Measure the linked binary size on native and WASM builds. The headers are
  `static const`, so this may duplicate about 1.45 MB. Settle the packaging
  only after that measurement (e.g. a one-line accessor later, or a
  native-only build of the poly path).
- Tap banks are cached by `(L, M, converter)` and built on first use. The
  caps from §3.2 apply. Eviction is to clear the cache if the total would
  exceed the cap. If threading is added later, build banks before spawning
  workers or guard the cache with a mutex.

### 3.4 Inner loop

- Plain C++ under Luna's ordinary `-O2`, with 4–8 independent accumulators
  so the compiler can vectorise without `-ffast-math`. Taps can be stored
  in double or float; benchmark both.
- Explicit SIMD (NEON / AVX2) only if the measurements in §5 justify it.
- Multiple accumulators change the summation order relative to
  libsamplerate. Expect last-bit differences (well under float precision).
  This is the only intended numerical difference.

## 4. Separate fixes to the current wrapper (default path)

These are pre-existing issues in `dsptools::resample()`, found in the review,
and are independent of the polyphase path.

1. **Zero-frame returns.** In 636 sinc calls with a positive output length,
   eight returned short. All were 256→1 or 251→1, and in each one
   libsamplerate returned **zero frames with a success status**, so Luna
   silently produced an all-zero signal. Fix: check `src.output_frames_gen`.
   **Decided: halt** with a clear message (rates, input length, frames
   produced vs requested) if it is less than `n2`. No fallback.
2. **Zero-length output.** If `n2 == 0`, the wrapper indexes `f2[0]` on an
   empty vector, which is undefined behaviour. **Decided: halt** with a
   clear message (input too short for the requested rate) before calling
   libsamplerate.
3. Item 1 covers every short return, not only the zero-frame case: any
   `output_frames_gen < n2` halts, so trailing zeros are never left
   silently.
4. Note for callers: some internal callers pass short segments directly to
   `dsptools::resample()`. With these halts, a too-short input stops Luna
   rather than producing zeros, so check callers that may legitimately see
   very short inputs (and guard them, if needed) when implementing.

## 5. Measurement plan (production builds)

Use normal Luna `-O2` builds on arm64 (macOS) and x86-64 (Linux).

- Run `RESAMPLE` on a 20-channel full-night PSG, with `engine=src` versus
  `engine=poly`, for fastest, medium and best, over the validated ratios.
- Time the following separately:
  - **extraction:** `slice_t` / `fixedrate_signal`. The review notes it also
    builds timestamps and record metadata that `RESAMPLE` does not use, so it
    may be worth a lighter accessor;
  - **conversion:** double → float, resampling, float → double;
  - **write-back:** `update_signal`.
- Decide on SIMD and on threading from these numbers. If resampling is no
  longer the dominant cost, threading may not be worth adding.

## 6. Validation before any default change

1. **Equivalence harness** (`tests/resample_test.cc`): poly versus src on all
   validated ratios and all three presets.
   - Signals: white noise, impulses, steps, DC, and very short inputs
     (n < kernel length, n not a multiple of M).
   - Metrics: whole-output max absolute and relative RMS difference
     **including edges**, plus an exact sample-count match.
   - The review's checks already found edge errors on the scale of the
     interior error, and about 4e-8 whole-output RMS for 256→128 and
     512→128. That needs confirming with the fixed-point emulation in place.
2. **Frequency behaviour:** targeted tones in the passband, near the new
   Nyquist frequency and above it (alias region). Check that gain and alias
   rejection match `engine=src`.
3. **Fallback:** every non-whitelisted case gives byte-identical output to
   today.
4. **Real EDFs:** compare downstream features (PSD / band power, spindles,
   POPS features) between engines on several EDFs.
5. Only then consider switching the default, or routing internal callers to
   poly, with a release note.

## 7. Threading (conditional, after §5)

Only if measurements show that resampling still dominates `RESAMPLE` time:

- Add `RESAMPLE threads=N`, **default 1**.
- Extraction and write-back stay serial on the main thread. They are not
  thread-safe: `slice_t` / `fixedrate_signal` read and cache records, and
  `update_signal`, `header.n_samples` and `logger` are shared.
- Only the pure `resample()` calls run in workers. Workers never call
  `Helper::halt`; errors are collected and the main thread halts after
  joining.
- Batch sizes are bounded by both thread count and memory (input + output
  bytes per batch).
- Serial under `__EMSCRIPTEN__`.
- Must produce byte-identical output for `threads=1` and `threads=N`.

## 8. Implementation order

1. Wrapper fixes (§4) in their own commit (both cases halt; Q1 and Q2 decided).
2. `dsp/resample-poly.cpp`, the whitelist dispatch,
   `RESAMPLE engine=src|poly` (default `src`), and the equivalence harness
   (§6.1, §6.3).
3. Production timings (§5) and binary-size measurement (§3.3).
4. Frequency and real-EDF validation (§6.2, §6.4).
5. Decide: SIMD, threading (§7), broader ratios, and the default engine.

## 9. Open questions

- **Q1 (decided):** fewer frames than requested from libsamplerate → halt.
- **Q2 (decided):** `n2 == 0` → halt.
- **Q3:** Is the `ratio >= 1/16` floor and the dyadic-only rule the right
  starting whitelist, or should the list be explicit (enumerated ratios)?
- **Q4:** Should `engine=poly` stay a `RESAMPLE`-only option, or also become
  a global option so internal callers (POPS / SleepFM) can opt in during
  validation?
