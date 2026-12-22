#!/bin/sh
# Linux, Embree 4 single-ray ABI. Rebuild whenever the shared renderer changes.
set -eu
cd "$(dirname "$0")"
"${CXX:-g++}" -std=c++17 -O3 -march=native -ffast-math -fopenmp valley.cpp -l:libembree4.so.4 -o valley
