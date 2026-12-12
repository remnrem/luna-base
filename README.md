# Luna

![lunabase CI](https://github.com/remnrem/luna-base/workflows/lunabase%20CI/badge.svg) [![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

**Luna is the core C/C++ analysis engine of the Luna sleep research ecosystem.** It provides command-line and embeddable tooling for large-scale analysis of EDF/EDF+ polysomnography data, annotation handling, signal processing, sleep staging, spectral analysis, cohort summaries, and derived-model workflows.  Please see the [primary documentation](https://zzz.nyspi.org/luna/) for more details on usage and installation.

![Lunascope interface built on Luna](docs/assets/lunascope-interface.webp)

## Technical report

For a higher-level overview of how Luna fits together with `lunapi` and Lunascope, see the technical report, [*The Luna ecosystem: integrated tools for sleep signal visualization and analysis*](https://doi.org/10.5281/zenodo.20025864). It describes the broader Luna ecosystem and the shared workflow spanning scripted and graphical analysis.

## What Luna provides

Luna is designed for reproducible sleep research workflows that need to scale from a single recording to large cohorts while preserving a common analytical core across command-line, C++ embedding, Python, and interactive desktop review.

- Native C/C++ tooling for EDF/EDF+, annotations, masking, restructuring, and batch execution
- A broad command set for spectral analysis, spindle and slow-wave detection, connectivity, artifact handling, actigraphy, staging, and predictive models
- A reusable static/shared library (`libluna.a`, `libluna.dylib`, `libluna.so`) for embedding Luna in other applications
- A command-line executable (`luna`) for scripted and cohort-scale processing
- Shared analytical infrastructure used by `lunapi` and Lunascope

## Ecosystem

Luna is one part of a larger stack. The same analytical engine is exposed through multiple interfaces depending on the workflow:

| Project | Role | Repository | Web documentation |
|---|---|---|---|
| `luna-base` | Core C/C++ engine and CLI | https://github.com/remnrem/luna-base | https://zzz.nyspi.org/luna/ |
| `lunapi` | Python interface for notebooks and scripted workflows | https://github.com/remnrem/luna-api | https://zzz.nyspi.org/luna/python/ |
| `Lunascope` | Interactive desktop application for visualization, annotation, and review | https://github.com/Lorcan7274/lunascope | https://zzz.nyspi.org/luna/lunascope/ |

## Quick usage

Luna processes either a single EDF or a [sample list](https://zzz.nyspi.org/luna/luna/args/#sample-lists) plus one or more commands:

```bash
./luna sample.lst -o out.db -s 'EPOCH & PSD sig=C3 spectrum'
```

### Useful built-in help:

```bash
./luna -h
./luna -h PSD
./luna -hs spindle
```

Before using workflows that require LightGBM (such as POPS) or ONNX Runtime,
check the capabilities compiled into your executable:

```bash
./luna -v
# --version reports the same information
```

The Libraries section includes dependency versions and lists both enabled and
disabled optional dependencies, for example:

```text
Libraries:
  Eigen:         v3.4.0
  SQLite:        v3.41.2
  FFT:           PocketFFT ea778e3
  LightGBM:      enabled (v4.6.0)
  ONNX Runtime:  disabled
```

Enabled features include dependency versions when available. LightGBM's version
is read from `LGBM_PATH/VERSION.txt` at build time, or can be supplied with
`make LGBM_VERSION=4.6.0`; otherwise it reports `version unavailable`. ONNX
Runtime reports the linked runtime's version. Build support does not establish
that the model files required by a workflow are installed: obtain those files
and configure their paths separately. `luna -v` does not check model availability.

## Building from source

```bash
python3 scripts/download_duckdb.py     # optional: pinned DuckDB SDK into ./duckdb-sdk
make -j8
make install                           # to /usr/local/bin; or make install PREFIX=$HOME/.local
```

Add `LGBM=1 LGBM_PATH=...` to `make` for LightGBM support (e.g. POPS). The
platform (`ARCH=LINUX`, `MAC` or `WINDOWS`) is detected; pass `ARCH=...` to override.

**FFT backend.** Luna bundles PocketFFT and uses one FFT thread by default.
Set `LUNA_FFT_THREADS=4` before starting Luna to allow up to four threads
per process on sufficiently large batches of Welch windows, MTM tapers or PSI
channels. When using `workers=N`, budget threads across all processes.
For numerical comparisons, `make -j8 FFT_BACKEND=fftw3 FFTW=/opt/homebrew`
selects an installed FFTW3 library. Omit `FFTW=` for a system installation.
Run `make -j8 FFT_BACKEND=pocketfft` to switch back. `luna -v` reports the backend.

**DuckDB.** If `./duckdb-sdk` exists, `make` builds with DuckDB automatically:
Luna can write typed result databases (`-d results.duckdb`), `destrat` reads
both DuckDB and SQLite result files, and the original SQLite-only reader is
also built as `destrat-sqlite`. Without an SDK, Luna builds without DuckDB
output and `destrat` is the original SQLite-only reader. `destrat -v` reports
which one you have. To use an SDK elsewhere, pass `DUCKDB=1 DUCKDB_PATH=/path`.

The SDK installer needs Python 3 and a C/C++ compiler. On x86-64 it uses
Git, CMake and Make to build the pinned DuckDB source with baseline CPU
flags. On ARM64 it uses curl to fetch the SHA-256-pinned upstream archives.
Both paths check that the SDK links and runs before installing it.
On compatible x86-64 machines, `--upstream-prebuilt` downloads the pinned
upstream archive. The Linux x86-64 archive requires x86-64-v3.
See [duckdb/README.md](duckdb/README.md) for details.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for bug reports, feature requests, and pull request guidance specific to this C++ codebase.
