#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

dist=$1
lightgbm=$2
version=v0.0.1
cache="$PWD/wasm/build/luna-resources-$version"
base="https://github.com/remnrem/luna-resources/releases/download/$version"
root="luna-resources-$version"
mkdir -p "$cache"

fetch() {
  local name="luna-resources-$1.zip" sha=$2
  if [[ ! -f "$cache/$name" ]]; then
    curl --fail --location --retry 3 "$base/$name" -o "$cache/$name.part"
    printf '%s  %s\n' "$sha" "$cache/$name.part" | shasum -a 256 --check
    mv "$cache/$name.part" "$cache/$name"
  else
    printf '%s  %s\n' "$sha" "$cache/$name" | shasum -a 256 --check
  fi
}

if [[ ${WASM_EXAMPLE:-1} == 1 ]]; then
  fetch tutorial 584660477dc28da86000318323751c4ca30a42b35790aa586f3fd0650c34fed4
  mkdir -p "$dist/examples"
  unzip -jo "$cache/luna-resources-tutorial.zip" \
    "$root/tutorial/edfs/learn-nsrr02.edf" "$root/tutorial/edfs/learn-nsrr02-profusion.xml" -d "$dist/examples"
fi

fetch hdpc 126877f477276a187c0cffb888d0ab913dbf8eaa95d5afcc191696f4e7e54714
hdpc=(hdstats-pc-core.model.json hdstats-pc-core.desc.json)
mkdir -p "$dist/models"
unzip -jo "$cache/luna-resources-hdpc.zip" "$root/hdpc/${hdpc[0]}" "$root/hdpc/${hdpc[1]}" -d "$dist/models"

models=()
if [[ -n "$lightgbm" ]]; then
  model_dir=${POPS_MODEL_DIR:-"$cache/pops"}
  if [[ -z ${POPS_MODEL_DIR:-} ]]; then
    fetch pops 848a21fbb2d681d920be265bb7d3266452f1fbba27674c750286f93db3beed4f
    mkdir -p "$model_dir"
    unzip -jo "$cache/luna-resources-pops.zip" "$root/pops/s2a.*" -d "$model_dir"
  fi
  for suffix in conf ftr mod; do
    if [[ ! -s "$model_dir/s2a.$suffix" ]]; then
      printf 'Missing POPS model resource %s\n' "$model_dir/s2a.$suffix" >&2
      exit 1
    fi
  done
  for model in "$model_dir"/s2a.*; do
    [[ -f "$model" ]] || continue
    name=${model##*/}
    [[ "$name" =~ ^s2a\.[a-zA-Z0-9._-]+$ ]] || continue
    if [[ ! "$model" -ef "$dist/models/$name" ]]; then cp "$model" "$dist/models/$name"; fi
    models+=("$name")
  done
elif [[ -n ${POPS_MODEL_DIR:-} ]]; then
  echo 'POPS_MODEL_DIR requires a LightGBM-enabled build.' >&2
  exit 1
fi

{
  printf 'export const bundledModels = [\n'
  printf '  "%s",\n' "${hdpc[@]}" ${models[@]+"${models[@]}"}
  printf '];\n'
} > "$dist/models.js"
