# Luna Online

Luna Online runs the existing Luna CLI in a browser. Select a local EDF, optionally attach Luna annotation files, and enter a command script. Each run uses a fresh Web Worker. The page shows stdout and stderr in the console and lets you browse and download Luna's text tables. The recording, its name, the command script, and the results stay in the browser. The static host serves the application files.

## Build and serve

Use a Git checkout, GNU Make, CMake, curl, and the Emscripten SDK version listed in `emscripten-version`. The build downloads and checks FFTW 3.3.10, then cross-compiles it as a static, single-threaded double-precision library. It compiles Luna with `-O3`, GNU C++17, and portable Eigen, and links at `-O1` with a 2 MiB stack. The larger stack accommodates Luna's command registration, and the link optimization level keeps build times practical. SQLite, zlib, and the signal-processing dependencies come from the source tree.

```sh
sdk=$(cat wasm/emscripten-version)
git clone --depth 1 --branch "$sdk" https://github.com/emscripten-core/emsdk.git /tmp/luna-emsdk
/tmp/luna-emsdk/emsdk install "$sdk"
/tmp/luna-emsdk/emsdk activate "$sdk"
source /tmp/luna-emsdk/emsdk_env.sh
JOBS=4 ./wasm/build.sh
python3 -m http.server 8000 --bind 127.0.0.1 --directory dist
```

Open `http://127.0.0.1:8000/`. The default target stages `luna.js`, `luna.wasm`, and the static app in `dist/`. Build objects and dependencies live in `wasm/build/`. Set `FFTW_ARCHIVE` to an existing copy of the pinned archive for offline reuse. For the experimental SIMD variant, use `WASM_SIMD=1 DIST_DIR="$PWD/wasm/build/dist-simd" ./wasm/build.sh`. That enables compiler SIMD for Luna while both variants use the same scalar FFTW build.

Host the distribution as a directory on any static HTTPS server with `application/wasm` for the WASM binary and a JavaScript MIME type for the modules. The worker uses the same origin as the page. A site-level Content Security Policy must allow same-origin scripts, workers and fetches, and WebAssembly compilation via `'wasm-unsafe-eval'`. There is no cross-origin isolation requirement. Use a recent Chromium, Firefox, or Safari browser. Gzip previews require `DecompressionStream`. The raw download remains available if previewing fails.

## Analyze a recording

For a recording with a channel named C3 and an attached N2 annotation, enter this Luna script.

```text
MASK ifnot=N2
RE
PSD sig=C3
```

Use a newline or `&` between commands. `HEADERS` lists channel labels and sampling rates. `DESC` prints a recording summary to the console. For PSD across the recording, enter `PSD sig=C3` by itself. The table selector includes the command and stratum in each filename. Previews show at most 200 rows, and downloads contain the complete individual result files.

The input accepts one uncompressed EDF or EDF+ recording and multiple Luna-supported annotation files with suffixes such as `.annot`, `.eannot`, `.xml`, `.tsv`, or `.txt`. Embedded EDF+ annotations are handled by Luna. Relative files written by commands are collected with the tables. A run uses Luna's `-t` text output path. SQLite remains linked for CLI internals. DuckDB output, LSF, LightGBM-dependent functions such as POPS and CTYPES, and ONNX Runtime inference are unavailable. The browser app exposes a recording and its annotations as inputs, so commands requiring other model or configuration files have no picker for those files. Native subprocess workers and language bindings are outside this browser target.

WORKERFS mounts recordings read-only. A 256 KiB read-ahead buffer keeps sequential record reads from repeatedly opening small File slices. Decoded samples, working buffers and generated files still consume browser memory. For example, `RE` can load the entire recording when converting a plain EDF to EDF+. Cancel terminates the worker and clears the current run. Reloading the page clears local app state.

## Run validation and benchmarks

Build the native binary from the same checkout using your platform's FFTW location if needed.

```sh
make -j4 LGBM=0 DUCKDB=0 ORT=0 test
test_tools=$(mktemp -d)
npm install --prefix "$test_tools" playwright@1.57.0
"$test_tools/node_modules/.bin/playwright" install chromium firefox
PLAYWRIGHT_MODULE="$test_tools/node_modules/playwright" \
  VALIDATION_REPORT="$PWD/wasm/build/validation.json" \
  node wasm/tests/validate.mjs
```

On Linux, use Playwright's `install --with-deps` if browser shared libraries are missing. Append WebKit to the install command and set `BROWSERS=chromium,firefox,webkit` to exercise it. Set `LARGE_SEEK=1` to generate a sparse 2.02 GiB EDF and test signal access beyond the 2 GiB offset. Use `REAL_EDF=/absolute/path/to/recording.edf REAL_SIG=channel_label` to add a real recording. CI uses `SC4001E0-PSG.edf` and `REAL_SIG=EEG_Fpz_Cz`. The recording comes from Kemp et al., Sleep-EDF Database Expanded, PhysioNet, under the Open Data Commons Attribution License. [Dataset and attribution](https://physionet.org/content/sleep-edfx/1.0.0/)

Set `BENCHMARK_RUNS=3` to include repeated timing and memory measurements, and `BENCHMARK_ONLY=1` to run just the benchmark scenarios. `LUNA_NATIVE` and `WASM_DIR` select alternate builds. The native timer includes process startup and exit. WASM CLI time starts after worker module initialization and the virtual filesystem mount, and stops before result extraction. The main-thread heartbeat uses a 16 ms interval. Peak linear memory is the final high-water capacity because WebAssembly linear memory only grows within an instance. It excludes the File's backing store, JavaScript runtime memory, and extracted downloads.

The [compatibility audit](AUDIT.md) documents build choices, and the [validation report](VALIDATION.md) records the browser results and benchmarks. The [CI workflow](../.github/workflows/wasm.yml) builds and tests the static bundle, then publishes it as a commit-versioned artifact.
