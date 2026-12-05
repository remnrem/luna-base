#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
emscripten_version=$(cat wasm/emscripten-version)
fftw_version=3.3.10
fftw_sha256=56c932549852cddcfafdab3820b0200c7742675be92179e59e6215b340e26467
jobs=${JOBS:-4}
dist=${DIST_DIR:-"$PWD/dist"}
fftw_archive=${FFTW_ARCHIVE:-"$PWD/wasm/build/fftw-$fftw_version.tar.gz"}

for tool in emcc em++ emcmake cmake make; do
  if ! command -v "$tool" >/dev/null; then
    echo "Missing $tool. Activate Emscripten $emscripten_version and install CMake and Make." >&2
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
  SIMD_FLAGS="$simd_flags" CC=emcc CXX=em++
cp "$build/luna.js" "$build/luna.wasm" wasm/web/* LICENSE.txt "$dist/"
luna_version=$(sed -n 's/^  version = "\([^" ]*\).*";$/\1/p' defs/defs.cpp)
printf 'Luna %s (%s) · Emscripten %s · %s\n' \
  "$luna_version" "$(git rev-parse --short HEAD)" "$emscripten_version" "$variant" > "$dist/version.txt"
printf 'WASM size: %s bytes (%s bytes gzip)\n' \
  "$(wc -c < "$dist/luna.wasm" | tr -d ' ')" "$(gzip -n -c "$dist/luna.wasm" | wc -c | tr -d ' ')"
