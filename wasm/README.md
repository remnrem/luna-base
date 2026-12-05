# Luna Online

Luna Online runs the existing Luna engine in a browser. The default page combines the signal viewer with a persistent command console, a hypnogram, quick analyses, and a results browser. Click **Load example** to explore a scored EEG excerpt, or drop an EDF and optional annotations. Recording files, commands, and results stay in the browser. The static host serves the application assets.

The **CLI & DuckDB** link opens the original interface, which starts a fresh worker per run and preserves CLI exports. See the [viewer guide](VIEWER.md) for the session behavior, examples, and tests.

## Build and serve

Use a Git checkout, GNU Make, CMake, curl, Node.js and npm for bundling DuckDB, and the Emscripten SDK version listed in `emscripten-version`. The build downloads and checks FFTW 3.3.10, then cross-compiles it as a static, single-threaded double-precision library. It also builds LightGBM 4.6.0 without OpenMP and stages the locked DuckDB-Wasm 1.32.0 package. Luna uses `-O3`, GNU C++17, and portable Eigen, and links at `-O1` with a 2 MiB stack. The larger stack accommodates Luna's command registration, and the link optimization level keeps build times practical. SQLite, zlib, and the signal-processing dependencies come from the source tree.

```sh
sdk=$(cat wasm/emscripten-version)
git clone --depth 1 --branch "$sdk" https://github.com/emscripten-core/emsdk.git /tmp/luna-emsdk
/tmp/luna-emsdk/emsdk install "$sdk"
/tmp/luna-emsdk/emsdk activate "$sdk"
source /tmp/luna-emsdk/emsdk_env.sh
JOBS=4 ./wasm/build.sh
python3 -m http.server 8000 --bind 127.0.0.1 --directory dist
```

Open `http://127.0.0.1:8000/`. The default target stages `luna.js`, `luna.wasm`, the static app, and the scored example in `dist/`. It downloads and checks the example inputs at build time. `WASM_EXAMPLE=0` skips those assets for builds that supply their own example. Build objects and dependencies live in `wasm/build/`. Set `FFTW_ARCHIVE` to an existing copy of the pinned archive for offline reuse. For the experimental SIMD variant, use `WASM_SIMD=1 DIST_DIR="$PWD/wasm/build/dist-simd" ./wasm/build.sh`. That enables compiler SIMD for Luna while both variants use the same scalar FFTW build.

For a smaller distribution, use `WASM_LIGHTGBM=0 WASM_DUCKDB=0 DIST_DIR="$PWD/wasm/build/dist-lite" ./wasm/build.sh`. DuckDB loads its single-threaded WASM engine only when you load result tables. It uses WebAssembly exception handling in current browsers.

Host the distribution as a directory on any static HTTPS server with `application/wasm` for the WASM binary and a JavaScript MIME type for the modules. The worker uses the same origin as the page. A site-level Content Security Policy must allow same-origin scripts, workers and fetches, and WebAssembly compilation via `'wasm-unsafe-eval'`. There is no cross-origin isolation requirement. Use a recent Chromium, Firefox, or Safari browser. Gzip previews require `DecompressionStream`. The raw download remains available if previewing fails.

## Run an analysis in the original CLI interface

For a recording with a channel named C3 and an attached N2 annotation, enter this Luna script.

```text
MASK ifnot=N2
RE
PSD sig=C3
```

Use a newline or `&` between commands. `HEADERS` lists channel labels and sampling rates. `DESC` prints a recording summary to the console. For PSD across the recording, enter `PSD sig=C3` by itself. The table selector includes the command and stratum in each filename. Previews show at most 200 rows, and downloads contain the complete individual result files.

The input accepts one uncompressed EDF or EDF+ recording and multiple Luna-supported annotation files with suffixes such as `.annot`, `.eannot`, `.xml`, `.tsv`, or `.txt`. A drop replaces the annotation selection. A drop containing an EDF also selects that recording. Embedded EDF+ annotations are handled by Luna. Relative files written by commands are collected with the tables. A run uses Luna's `-t` text output path. SQLite remains linked for CLI internals.

Select your POPS model and its companion files with the model picker. Luna sees their original basenames in the read-only `/models/` directory. For an `s2` model and an EEG channel named C3, use `RUN-POPS sig=C3 lib=s2 path=/models`. Keep the files from one model release together. The app supplies no model files. For CTYPES prediction tables, put `REPORT ensure cmd=CTYPES fac=CH,CTYPE vars=PP` before `CTYPES path=/models ...`.

After an analysis, select **Load result tables** under **DuckDB**. The panel lists the SQL table names and accepts queries such as `SELECT CH, AVG(PSD) FROM "PSD_B_CH" GROUP BY CH`. You can download the first 200 query rows as CSV. DuckDB infers SQL column types from the text tables, keeps `ID` as text, and maps Luna's `NA` output to SQL `NULL`. Starting another analysis clears the database. The complete Luna text tables are available in **Results**.

The browser CLI excludes the native DuckDB `-d` writer, LSF, ONNX Runtime, subprocess workers, and language bindings.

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
