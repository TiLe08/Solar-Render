#!/usr/bin/env bash
# Usage: bash dis_mons/above.sh [spire|clear|both] [final|preview] [gap_degrees] [--online]
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
export PYTHONPATH="$src/../../.."
mode=${1:-both}
quality=${2:-final}
gap=${3:-0.85}
online=${4:-}
case "$mode" in spire|clear) modes=("$mode");; both) modes=(spire clear);; *) exit 2;; esac
case "$quality" in final) w=3840; h=2880; spp=12;; preview) w=1280; h=960; spp=3;; *) exit 2;; esac
[[ "$gap" =~ ^[0-9]+([.][0-9]+)?$ && ( -z "$online" || "$online" == --online ) ]] || exit 2
cache="$src/../../../.build/dis-mons"
dest="$src/../../../results/above-$gap-$quality"
mkdir -p "$dest" "$cache"
cd "$cache"
cp "$src/sources.json" .
python3 "$src/fetch.py"
python3 "$src/clearance.py" --gap "$gap" $online
python3 "$src/inputs.py"
version=$(sha256sum "$src/highland.cpp" "$src/relief.hpp" "$src"/../../../engine/{render.cpp,fragments.hpp} geom.in profile.raw | sha256sum | cut -c1-20)
mkdir -p "$version"
cd "$version"
for f in profile.raw juno.raw opal.raw; do ln -sf "../$f" "$f"; done
if [[ ! -x detail ]]; then
    g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp "$src/highland.cpp" -o detail
fi
cp "$cache"/{sky.json,sources.json,shadow.csv} "$dest/"
for variant in "${modes[@]}"; do
    name="Io-Jupiter-$variant"
    ./detail "$w" "$h" "$spp" 6.5 49.5 "$dest/$name.raw" "$variant" "$quality" <../geom.in
    (cd "$dest"
     python3 "$src/develop.py" "$w" "$name.raw" 2.54 "$name.png"
     python3 "$src/verify_gap.py" "$variant" "$w" "$h" "$spp")
done
