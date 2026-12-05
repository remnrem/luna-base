#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
emscripten_version=$(cat wasm/emscripten-version)
fftw_version=3.3.10
fftw_sha256=56c932549852cddcfafdab3820b0200c7742675be92179e59e6215b340e26467
jobs=${JOBS:-4}
dist=${DIST_DIR:-"$PWD/dist"}
fftw_archive=${FFTW_ARCHIVE:-"$PWD/wasm/build/fftw-$fftw_version.tar.gz"}
lightgbm_version=4.6.0
lightgbm_commit=d02a01ac6f51d36c9e62388243bcb75c3b1b1774

for tool in emcc em++ emcmake; do
  if ! command -v "$tool" >/dev/null; then
    printf 'Missing %s. Load Emscripten %s in this shell with source "/path/to/emsdk/emsdk_env.sh", then rerun ./wasm/build.sh.\n' \
      "$tool" "$emscripten_version" >&2
    exit 1
  fi
done
for tool in cmake make; do
  if ! command -v "$tool" >/dev/null; then
    printf 'Missing %s. Install it and rerun ./wasm/build.sh.\n' "$tool" >&2
    exit 1
  fi
done
if [[ $(emcc -dumpversion) != "$emscripten_version" ]]; then
  echo "Expected Emscripten $emscripten_version, found $(emcc -dumpversion)." >&2
  exit 1
fi

case ${WASM_SIMD:-0} in
  0) variant=scalar; simd_flags= ;;
  1) variant=simd; simd_flags=-msimd128 ;;
  *) echo 'WASM_SIMD must be 0 or 1.' >&2; exit 1 ;;
esac
display_variant=$variant
lightgbm=
lightgbm_label=
case ${WASM_LIGHTGBM:-1} in
  0) ;;
  1)
    variant="$variant-lightgbm"
    lightgbm_label=" · LightGBM $lightgbm_version"
    lightgbm="wasm/build/lightgbm-$lightgbm_version/source"
    if [[ ! -f "$lightgbm/lib_lightgbm.a" ]]; then
      if [[ ! -d "$lightgbm/.git" ]]; then
        git clone --recurse-submodules --shallow-submodules --depth 1 \
          --branch "v$lightgbm_version" https://github.com/microsoft/LightGBM.git "$lightgbm"
      fi
      if [[ $(git -C "$lightgbm" rev-parse HEAD) != "$lightgbm_commit" ]]; then
        echo 'LightGBM checkout differs from the pinned commit.' >&2
        exit 1
      fi
      emcmake cmake -S "$lightgbm" -B "wasm/build/lightgbm-$lightgbm_version/obj" \
        -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS=-fexceptions \
        -DUSE_OPENMP=OFF -DBUILD_CLI=OFF -DBUILD_STATIC_LIB=ON
      cmake --build "wasm/build/lightgbm-$lightgbm_version/obj" --target _lightgbm --parallel "$jobs"
    fi
    ;;
  *) echo 'WASM_LIGHTGBM must be 0 or 1.' >&2; exit 1 ;;
esac
build="$PWD/wasm/build/$variant"
fftw="$PWD/wasm/build/fftw-$fftw_version-$emscripten_version"
mkdir -p "$build" "$fftw" "$dist"

if [[ ! -f "$fftw_archive" ]]; then
  curl --fail --location --retry 3 "https://www.fftw.org/fftw-$fftw_version.tar.gz" -o "$fftw_archive.part"
  mv "$fftw_archive.part" "$fftw_archive"
fi
printf '%s  %s\n' "$fftw_sha256" "$fftw_archive" | shasum -a 256 --check
if [[ ! -f "$fftw/lib/libfftw3.a" ]]; then
  tar -xzf "$fftw_archive" -C "$fftw"
  emcmake cmake -S "$fftw/fftw-$fftw_version" -B "$fftw/obj" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$fftw" \
    -DCMAKE_INSTALL_LIBDIR=lib -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTS=OFF \
    -DENABLE_THREADS=OFF -DENABLE_OPENMP=OFF -DENABLE_FORTRAN=OFF
  cmake --build "$fftw/obj" --parallel "$jobs"
  cmake --install "$fftw/obj"
fi

# Use one path spelling in Make dependencies. This needs no quoting in Make's
# target list, including when the source checkout is in a directory with spaces.
make -f wasm/Makefile -j"$jobs" BUILD="wasm/build/$variant" \
  FFTW="wasm/build/fftw-$fftw_version-$emscripten_version" \
  SIMD_FLAGS="$simd_flags" LIGHTGBM="$lightgbm" LIGHTGBM_VERSION="$lightgbm_version" CC=emcc CXX=em++
cp "$build/luna.js" "$build/luna.wasm" wasm/web/* LICENSE.txt "$dist/"
if [[ -n "$lightgbm" ]]; then cp "$lightgbm/LICENSE" "$dist/LIGHTGBM-LICENSE"; fi
duckdb_label=
case ${WASM_DUCKDB:-1} in
  0) ;;
  1)
    duckdb="$PWD/wasm/build/duckdb"
    mkdir -p "$duckdb" "$dist/duckdb"
    if ! command -v npm >/dev/null; then
      echo 'Install npm to build DuckDB-Wasm, or use WASM_DUCKDB=0.' >&2
      exit 1
    fi
    if [[ ! -x "$duckdb/node_modules/.bin/esbuild" ]] ||
        ! cmp -s wasm/duckdb/package-lock.json "$duckdb/.installed-lock"; then
      cp wasm/duckdb/package.json wasm/duckdb/package-lock.json "$duckdb/"
      npm ci --prefix "$duckdb" --ignore-scripts --no-audit --no-fund
      cp wasm/duckdb/package-lock.json "$duckdb/.installed-lock"
    fi
    package="$duckdb/node_modules/@duckdb/duckdb-wasm"
    "$duckdb/node_modules/.bin/esbuild" "$package/dist/duckdb-browser.mjs" \
      --bundle --platform=browser --format=esm --minify --outfile="$dist/duckdb/duckdb.mjs"
    cp "$package/dist/duckdb-browser-eh.worker.js" "$package/dist/duckdb-eh.wasm" "$dist/duckdb/"
    duckdb_label=" · DuckDB-Wasm $(node -p 'require(process.argv[1]).version' "$package/package.json")"
    ;;
  *) echo 'WASM_DUCKDB must be 0 or 1.' >&2; exit 1 ;;
esac
if [[ ${WASM_EXAMPLE:-1} == 1 ]]; then
  ./wasm/example.sh "$dist/examples"
fi
if [[ -n ${POPS_MODEL_DIR:-} ]]; then
  if [[ -z "$lightgbm" ]]; then
    echo 'POPS_MODEL_DIR requires a LightGBM-enabled build.' >&2
    exit 1
  fi
  for suffix in conf ftr mod; do
    if [[ ! -s "$POPS_MODEL_DIR/s2a.$suffix" ]]; then
      printf 'Missing POPS model resource %s\n' "$POPS_MODEL_DIR/s2a.$suffix" >&2
      exit 1
    fi
  done
  mkdir -p "$dist/models"
  for model in "$POPS_MODEL_DIR"/s2a.*; do
    [[ -f "$model" ]] || continue
    if [[ "$model" -ef "$dist/models/${model##*/}" ]]; then continue; fi
    cp "$model" "$dist/models/"
  done
fi
if [[ -n ${POPS_MODEL_DIR:-} || ! -s "$dist/models.js" || -z "$lightgbm" ]]; then
  {
    printf 'export const bundledModels = [\n'
    if [[ -n "$lightgbm" ]]; then
      for model in "${POPS_MODEL_DIR:-"$dist/models"}"/s2a.*; do
        [[ -f "$model" ]] || continue
        name=${model##*/}
        [[ "$name" =~ ^s2a\.[a-zA-Z0-9._-]+$ ]] || continue
        printf '  "%s",\n' "$name"
      done
    fi
    printf '];\n'
  } > "$dist/models.js"
fi
luna_version=$(sed -n 's/^  version = "\([^" ]*\).*";$/\1/p' defs/defs.cpp)
printf 'Luna %s (%s) · Emscripten %s · %s%s%s\n' \
  "$luna_version" "$(git rev-parse --short HEAD)" "$emscripten_version" "$display_variant" "$lightgbm_label" "$duckdb_label" > "$dist/version.txt"
printf 'WASM size: %s bytes (%s bytes gzip)\n' \
  "$(wc -c < "$dist/luna.wasm" | tr -d ' ')" "$(gzip -n -c "$dist/luna.wasm" | wc -c | tr -d ' ')"
