#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ ! -f ../../engine/render.cpp || ! -f ../../bodies/io/pillan/observer.csv ]]; then
  echo 'Run this from a complete Solar Render checkout.' >&2
  exit 1
fi
export PYTHONPATH="../..:${PYTHONPATH:-}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
python color.py
cxx="${CXX:-g++}"
flags=(-I../.. -std=c++17 -O3 -march=native -ffast-math -fopenmp)
"$cxx" "${flags[@]}" check.cpp -o check
python check.py
"$cxx" "${flags[@]}" infall.cpp -o infall
case "${1:-preview}" in
  preview)
    ./infall 1024
    DEVELOP=1 ./infall 1024 1024 640 2 212 1.5,0,212,.98 | convert -size 1024x640 -depth 8 rgb:- preview.png ;;
  still|film|both)
    ./infall 3456
    if [[ $1 != film ]]; then
      DEVELOP=1 ./infall 3456 4096 2560 12 212 1.5,0,212,.98 | convert -size 4096x2560 -depth 8 rgb:- -colorspace sRGB -set comment "The Last Sky | Solar Render | Inward free fall at r = 1.5 GM/c^2 | Simulated sky" The-Last-Sky.png
    fi
    if [[ $1 != still ]]; then
      python descent.py
      python score.py
      bash mux.sh
    fi ;;
  *) echo 'Use preview, still, film or both.' >&2; exit 1 ;;
esac
