#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
destination=$1
cache=wasm/build
mkdir -p "$cache" "$destination"
base=https://physionet.org/files/sleep-edfx/1.0.0/sleep-cassette
fetch() {
  local name=$1 sha=$2
  if [[ ! -f "$cache/$name" ]]; then
    curl --fail --location --retry 3 "$base/$name" -o "$cache/$name.part"
    mv "$cache/$name.part" "$cache/$name"
  fi
  printf '%s  %s\n' "$sha" "$cache/$name" | shasum -a 256 --check
}
fetch SC4001E0-PSG.edf 2b40a18adf76af69a42d6db1f30f31d26b369f6d27ca0050ef30147ef892b131
fetch SC4001EC-Hypnogram.edf a4cf67694ade1b52a0ddd06d5817fd45d2d3e8bac5302f640f3e9cfbbf12a996
node wasm/example.mjs "$cache" "$destination"
