# MOTIF evaluation material

Everything needed to reproduce the evaluations in `docs/motif-design.md`.
None of this is part of `luna __LUNA_TESTS__ motif` (the unit tests live in
`tests/tests.cpp`); these produce reports, not pass/fail results.

| File | Purpose |
|------|---------|
| `../motif_sim.cc` | Simulation / evaluation harness on the C++ core (experiments E1-E12) |
| `run_eval.sh` | Builds the harness and runs the experiments on synthetic data and (optionally) Luna MATRIX exports |
| `psg/feat.txt` | Luna script: 11 PSG features at 1 Hz (HILBERT envelopes, SpO2, HR) written to EDF |
| `psg/eeg32.txt` | Luna script: 16 narrow EEG band envelopes x 2 channels at 1 Hz, as a MATRIX export |
| `psg/assess.py` | Overlap of MOTIF occurrences with scored events/stages vs. the base rate of all windows |
| `psg/transfer.py` | Tabulates motifs discovered in one recording and applied unchanged to others |

## Downsampling envelopes to 1 Hz

Hilbert magnitudes are non-negative, but a sinc resampler (`RESAMPLE sr=1`,
the default method) undershoots next to large transients and produces
scattered zero/negative values (up to ~80 samples per channel per night in
narrow low-frequency bands; 315 of 21,375 valid samples across 32 bands in one
SHHS recording). With `log=` each such sample invalidates that second and
breaks the run of valid data, so short windows survive but long ones (and any
analysis requiring long blocks) lose much of the night. Both scripts
therefore smooth with a non-negative 2 s triangular kernel and resample by
linear interpolation, which cannot produce non-positive values:

```
MOVING-AVERAGE sig=* hw=1 tri
RESAMPLE sig=* sr=1 method=linear
```

(the triangular kernel's first spectral null is at 0.5 Hz, the new Nyquist
frequency). The 11-feature results reported before 2026-12-06 used the sinc
resampler (at most 25 non-positive samples per recording, negligible); the
32-band IAAFT results in the design note use the smoothed pipeline.

## Workflow (Luna sample list `s.lst` with EDF + NSRR annotations)

```
luna s.lst < tests/motif/psg/feat.txt                 # -> feat/*.edf, feat.lst
luna feat.lst -s 'MATRIX file=mat/^.txt annot=W,SDO:WakeState,SpO2_artifact|SpO2_artifact,SignalArtifactEvent'
luna s.lst < tests/motif/psg/eeg32.txt                # -> mat/<id>_eeg32.txt
luna s.lst -t ann -s ANNOTS                           # scored events, for assess.py
luna feat.lst -t st -s 'MOTIF sig=SPO2,HR,DELTA,THETA,ALPHA,SIGMA,BETA,EMG,THOR,ABDO,AIRF
     log=DELTA,THETA,ALPHA,SIGMA,BETA,EMG,THOR,ABDO,AIRF
     excl=W,SDO:WakeState,SpO2_artifact|SpO2_artifact
     dur=15,30,60,120 cands=300 nreps=10 null=iaaft,shift block-sec=300 top=5 occ=T'
python3 tests/motif/psg/assess.py st
```

Annotation class names differ between NSRR XML versions (`W` vs
`SDO:WakeState`); a class that is absent only produces a warning, so both are
listed. `mat/`, `feat/` and `ann/` must exist (or be creatable) in the working
directory.

## Harness

```
tests/motif/run_eval.sh                 # synthetic experiments only
MAT=/path/to/mat tests/motif/run_eval.sh  # plus real-data experiments on $MAT/<id>.txt, $MAT/<id>_eeg32.txt
```
