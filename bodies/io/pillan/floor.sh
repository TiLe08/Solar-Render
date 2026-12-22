#!/usr/bin/env bash
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
case "${1:-preview}" in
  preview) main=(1920 1120 1296);;
  final) main=(5184 3024 3456);;
  *) echo "Usage: bash bodies/io/pillan/floor.sh [preview|final]" >&2; exit 2;;
esac
out="$src/../../../results/pillan-floor-${1:-preview}"
mkdir -p "$src/../../../.build/ground" "$out"
cd "$src/../../../.build/ground"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
export OPENBLAS_NUM_THREADS=1
python3 "$src/ground.py"
g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp "$src/falls.cpp" -o falls
render() {
  local name="$1" drop="$2" width="$3" height="$4" final="$5"
  { cat solar.txt; echo "$drop"; } | ./falls "$width" "$height" "$name.raw" surface > "$drop.area"
  python3 "$src/expose.py" "$width" "$name.raw" 2.75 "$out/$name.png" "$final" photopic
  rm "$name.raw"
  echo "Saved $name.png at $drop m" "$(cat "$drop.area")"
}
render Pillan-Ground 440 "${main[@]}"
render Pillan-Low 220 1536 896 1296
render Pillan-High 660 1536 896 1296
python3 "$src/compare.py" "$out"
