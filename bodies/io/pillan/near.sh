#!/usr/bin/env bash
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
case "${1:-preview}" in
  preview) width=1680; height=1344; final=1120;;
  final) width=4800; height=3840; final=3200;;
  *) echo "Usage: bash bodies/io/pillan/near.sh [preview|final]" >&2; exit 2;;
esac
out="$src/../../../results/pillan-near-${1:-preview}"
mkdir -p "$src/../../../.build/near" "$out"
cd "$src/../../../.build/near"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
export OPENBLAS_NUM_THREADS=1
python3 "$src/ground.py" --near
g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp "$src/falls.cpp" -o camera
./camera "$width" "$height" near.raw near <solar.txt >near.txt
python3 "$src/expose.py" "$width" near.raw 2.75 "$out/Pillan-Near.png" "$final" photopic
python3 - "$out" <<'PY'
import json, sys
from pathlib import Path
from PIL import Image
out = Path(sys.argv[1])
info = json.loads(Path('geometry.json').read_text())
d, z, el, a, b = map(float, Path('near.txt').read_text().split())
info['modeled_lip'] = dict(horizontal_m=d, above_eye_m=z, elevation_deg=el)
info['projected_1300K_equivalent_m2'] = {'750nm':a, '1000nm':b}
with Image.open(out/'Pillan-Near.png') as im:
    info['display'] = dict(pixels=im.size, exposure=2.75, space='sRGB')
    im.verify()
(out/'Pillan-Near.json').write_text(json.dumps(info,indent=2)+'\n')
print(info['modeled_lip'],info['display'])
PY
rm near.raw
