#!/bin/bash
# Build the MOTIF evaluation harness and run its experiments.
#   tests/motif/run_eval.sh                  synthetic experiments (E1-E5, E7, E8, E10, E12)
#   MAT=<dir> tests/motif/run_eval.sh        also real-data experiments on Luna MATRIX
#                                            exports <dir>/<id>.txt (11 features, 4 annotation
#                                            columns) and <dir>/<id>_eeg32.txt (32 bands)
# Run from the luna-base directory after `make`.  Output goes to stdout.
set -e
OUT=${OUT:-./motif_sim}
FFTW_INC=${FFTW_INC:-/opt/homebrew/include}
FFTW_LIB=${FFTW_LIB:-/opt/homebrew/lib}
g++ -O2 -std=gnu++17 -I. -I"$FFTW_INC" tests/motif_sim.cc dynamics/motif-core.o -L"$FFTW_LIB" -lfftw3 -o "$OUT"

"$OUT" score=soft                      # E1-E5: nulls x scores, seeds, sensitivity, blocks, transfer
"$OUT" iaaft iaaft-hos iaaft-conv recur  # E7, E8, E10, E12 (synthetic parts)

if [ -n "$MAT" ]; then
  LG=DELTA,THETA,ALPHA,SIGMA,BETA,EMG,THOR,ABDO,AIRF
  for f in "$MAT"/*.txt; do
    case "$f" in *_eeg32.txt) continue;; esac
    "$OUT" "iaaft-conv=$f,4;$LG" "iaaft-enrich=$f,4;$LG" "iaaft-disc=$f,4,$LG"   # E10, E11, E9
    "$OUT" score=soft "calib=$f,4,8,300,1,$LG"                                  # E6
  done
  for f in "$MAT"/*_eeg32.txt; do
    [ -e "$f" ] || continue
    L32=$(head -1 "$f" | tr '\t' '\n' | tail -32 | paste -sd, -)
    "$OUT" "iaaft-conv=$f,4;$L32" "iaaft-enrich=$f,4;$L32"
  done
fi
