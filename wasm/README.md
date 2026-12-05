# Luna Online

Luna Online runs the existing Luna engine in a browser. The default page combines the signal viewer with a persistent command console, a hypnogram, quick analyses, and a results browser. Click **Load example** to explore a scored EEG excerpt, or drop an EDF and optional annotations. Recording files, commands, and results stay in the browser. The static host serves the application assets.

The **CLI & DuckDB** link opens the original interface, which starts a fresh worker per run and preserves CLI exports. See the [viewer guide](VIEWER.md) for the session behavior, examples, and tests.

## Quick start on your Mac

### 1. Build

In Terminal, go to the top-level `luna-base` directory. If your checkout and installed SDK are in the locations below, copy and run this block.

```bash
cd "$HOME/luna-base"
source "$HOME/Dropbox (Personal)/emsdk/emsdk_env.sh"

EM_CACHE="$PWD/wasm/build/em-cache" \
FFTW_ARCHIVE="$HOME/luna-api/depends/fftw-3.3.10.tar.gz" \
./wasm/build.sh
```

The Wasm build writes the complete site to `dist/`, including LightGBM, DuckDB, and the sample EEG recording. Run the activation line again when you build from a new terminal. If your SDK lives elsewhere, change that path. If you don't have the local FFTW archive, omit the `FFTW_ARCHIVE` line and the build will download and verify it.

### 2. Start the app

From the same `luna-base` directory, start a local static file server.

```bash
python3 -m http.server 8000 --bind 127.0.0.1 --directory dist
```

Open [http://localhost:8000/](http://localhost:8000/) and click **Load example**, or drop your EDF and any annotation files onto **Recording**. Leave Terminal open while you use the app. Press **Ctrl+C** to stop the server.

If `dist/` already contains a built site, start at step 2. Emscripten and the other build tools are only needed to rebuild. Python here serves the files from your own machine, and Luna runs the analyses in your browser.

## First-time build setup

Start from a Git checkout on the `wasm` branch. Install Git, GNU Make, CMake, and curl, plus Node.js and npm for the default DuckDB bundle. Use Python 3 if you plan to serve the site with the command above. On macOS, the Xcode Command Line Tools provide Git and Make, and Homebrew can install missing tools with `brew install cmake node python`.

If you need a new Emscripten installation, run these commands from the top-level `luna-base` directory. They install the exact version listed in `wasm/emscripten-version` (currently 6.0.6).

```bash
sdk=$(cat wasm/emscripten-version)
sdk_dir="$HOME/luna-emsdk"
git clone --depth 1 --branch "$sdk" https://github.com/emscripten-core/emsdk.git "$sdk_dir"
"$sdk_dir/emsdk" install "$sdk"
"$sdk_dir/emsdk" activate "$sdk"
source "$sdk_dir/emsdk_env.sh"
emcc -dumpversion

EM_CACHE="$PWD/wasm/build/em-cache" ./wasm/build.sh
```

The first build needs internet access to fetch dependencies and the public example. Build objects and dependencies are cached in `wasm/build/`. Once the build completes, follow [Start the app](#2-start-the-app).

### Bundle local POPS model files

If your copy of the `s2a` model is in `~/pops`, build with the following command after activating Emscripten. Keep the model and its companion files from the same release together.

```bash
POPS_MODEL_DIR="$HOME/pops" \
EM_CACHE="$PWD/wasm/build/em-cache" \
FFTW_ARCHIVE="$HOME/luna-api/depends/fftw-3.3.10.tar.gz" \
./wasm/build.sh
```

The build copies `s2a.*` into `dist/models/`. If you put the files there yourself, use `POPS_MODEL_DIR="$PWD/dist/models"` to rebuild the model list in place. The browser fetches the packaged files from that static directory when it first runs POPS with `s2a`, then mounts them read-only at Luna's virtual `/models` path. The viewer's **RUN-POPS** button sets `lib=s2a path=/models` for the chosen channel. The **Model files** picker can still supply a different local set. A selected `s2a.mod` takes precedence over the bundled model and should be selected with its companion files.

Packaging is optional. Model files in an existing `dist/models/` remain there across builds and are available to anyone who can reach that static site. Use a fresh output directory if you want to distribute the app without the local model files.

### Troubleshooting

- **Missing emcc**. Run `source` on your SDK's `emsdk_env.sh` in the same terminal, then check `emcc -dumpversion` against `cat wasm/emscripten-version`.
- **Address already in use**. Use port `8001` in the server command and open [http://localhost:8001/](http://localhost:8001/).
- **The app can't load the WASM file or example**. Start the server from `luna-base`, open its HTTP address in your browser, and check that `dist/luna.wasm` and `dist/examples/sleep-example.edf` exist.

## Build options and deployment

The build checks FFTW 3.3.10 and cross-compiles it as a static, single-threaded double-precision library. It builds LightGBM 4.6.0 without OpenMP and stages DuckDB-Wasm 1.32.0 from the lockfile. Luna uses `-O3`, GNU C++17, and portable Eigen, and links at `-O1` with a 2 MiB stack for command registration. SQLite, zlib, and other signal-processing dependencies come from the source tree.

- Set `WASM_EXAMPLE=0` to skip preparing the bundled example.
- For an experimental SIMD build, run `WASM_SIMD=1 DIST_DIR="$PWD/wasm/build/dist-simd" ./wasm/build.sh`. FFTW remains scalar.
- For a smaller build, run `WASM_LIGHTGBM=0 WASM_DUCKDB=0 DIST_DIR="$PWD/wasm/build/dist-lite" ./wasm/build.sh`. In the default build, DuckDB loads when you load result tables.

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

Select your POPS model and its companion files with the model picker, or use the optional bundled `s2a` model. Luna sees their original basenames in the read-only `/models/` directory. For an `s2` model and an EEG channel named C3, use `RUN-POPS sig=C3 lib=s2 path=/models`. Keep the files from one model release together. For CTYPES prediction tables, put `REPORT ensure cmd=CTYPES fac=CH,CTYPE vars=PP` before `CTYPES path=/models ...`.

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
