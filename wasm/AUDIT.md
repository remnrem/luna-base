# Luna WASM compatibility audit

This audit describes the initial build. The extended distribution links LightGBM 4.6.0 without OpenMP and loads DuckDB-Wasm in a separate browser worker on demand. The [build instructions](README.md) describe both features.

The audit starts from Luna v1.9.0 at `4c3640d`. The native Makefile builds the CLI and library with GNU C++17, -O2, generated header dependencies, and platform-specific linkage. Commit `61ffc6a` experimented with Emscripten flags and a prebuilt FFTW, reused in-tree object paths, and allowed unresolved symbols. The remaining `WASM` condition in the native Makefile only changes the list of targets. The `online/` subtree contains experimental LSL replay.

| Dependency | Browser build disposition |
| --- | --- |
| Eigen 3.4.0 | Vendored, scalar baseline |
| FFTW 3.3.10 | Pinned double-precision static build, portable C without threads or FFTW SIMD kernels |
| SQLite 3.41.2 | Vendored amalgamation, single-threaded with extension loading disabled. Required by the CLI and result writer, including text-table mode |
| zlib 1.3.1 | Vendored, used by compressed EDF and text output paths |
| TinyXML 2.6.2, libsamplerate 0.1.9, bundled catch22 and filter code | Compile repository sources. TinyXML parses XML annotations, and libsamplerate implements RESAMPLE |
| LightGBM, ONNX Runtime, DuckDB | Optional native SDKs. Native CI uses LightGBM 4.6.0 and ONNX Runtime 1.29.0, and the local native SDK reports DuckDB 2.0.1. The browser build excludes dependent inference, DuckDB output, and experimental DuckDB-backed LSF |
| pybind11/Python, R, LSL | Outside the CLI target. Compile any C++ library code required by the CLI without language bindings |

The portable CLI and `-t` output retain Luna's existing command parser and per-command/stratum table layout. lunapi also supplies structured return objects and a bail callback, but embedding it would require managing global command, writer, annotation, and model state. A fresh module per CLI invocation gives the same initialization and shutdown path as native. The CLI uses `exit()` for fatal errors and some utilities, and can also report validation failures through return codes. Browser execution must preserve both paths and flush the CLI before extracting files.

The native `workers=` path launches subprocesses via POSIX spawn/wait/signal APIs or Win32 process APIs. Leave it out of the browser link. A dedicated browser Worker per invocation remains independent of Luna subprocess support. Emscripten lacks POSIX `ftw()`, which sample-list and waveform utilities use. The browser target uses C++ filesystem directory traversal in those two paths. EDF uses stdio binary reads and seeks with read-only WORKERFS inputs. Plain output uses buffered writers and needs writable MEMFS. The browser build uses `fseeko()` and `ftello()` for EDF offsets because C long is 32-bit on wasm32. WORKERFS reads selected File slices on demand, while Luna's decoded records, FFT buffers and results still consume memory.

The source tree contains native CLI regressions and fixture generators, including `make test`, `tests/write_names.py` and `tests/lsf_roundtrip.py`, but no tracked EDF fixture. Validate with generated EDF/EDF+ and an externally provided or openly redistributable real recording. The workstation has a local SHHS recording suitable for a private comparison.
