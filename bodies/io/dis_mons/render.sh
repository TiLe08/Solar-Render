#!/usr/bin/env bash
# Process the exposure separately from ray tracing, so changing exposure is cheap.
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
export PYTHONPATH="$src/../../.."
dest="$src/../../../results/dis-mons"
cache="$src/../../../.build/dis-mons"
mkdir -p "$dest" "$cache"
cd "$cache"
cp "$src/sources.json" .
python3 "$src/fetch.py"
python3 "$src/solve.py"
python3 "$src/inputs.py"
version=$(sha256sum "$src/highland.cpp" "$src/relief.hpp" "$src"/../../../engine/{render.cpp,fragments.hpp} geom.in profile.raw | sha256sum | cut -c1-20)
mkdir -p "$version"
cd "$version"
for f in profile.raw juno.raw opal.raw; do ln -sf "../$f" "$f"; done
if [[ ! -x detail ]]; then
    g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp "$src/highland.cpp" -o detail
fi
./detail 3840 2400 12 7 62 "$dest/improved.raw" <../geom.in
cd "$dest"
cp "$cache"/{sky.json,sources.json,shadow.csv} .
python3 "$src/develop.py" 3840 improved.raw 2.54 Io-Dis-Mons-v2.png
python3 "$src/check.py"
echo "$dest/Io-Dis-Mons-v2.png"
