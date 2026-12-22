#!/usr/bin/env bash
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
case "${1:-preview}" in
  preview) wide=(1920 1280 1200); tall=(1344 1680 896);;
  final) wide=(5760 3840 3840); tall=(4608 5760 3072);;
  *) echo "Usage: bash bodies/io/pillan/render.sh [preview|final]" >&2; exit 2;;
esac
out="$src/../../../results/pillan-${1:-preview}"
mkdir -p "$src/../../../.build/pillan" "$out"
cd "$src/../../../.build/pillan"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
export OPENBLAS_NUM_THREADS=1
python3 "$src/model.py"
python3 "$src/plume.py"
g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp "$src/falls.cpp" -o falls
render() {
  local name="$1" width="$2" height="$3" final="$4"
  ./falls "$width" "$height" "$name.raw" "${5:-ground}" <solar.txt
  python3 "$src/expose.py" "$width" "$name.raw" 1.16 "$out/$name.png" "$final"
  rm "$name.raw"
  echo "Saved $name.png"
}
render Pillan-Falls "${wide[@]}"
render Pillan-Plume "${tall[@]}" sky
cp geometry.json "$out/Pillan.json"
