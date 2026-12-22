#!/bin/sh
set -eu
cd "$(dirname "$0")"
"${CXX:-g++}" -std=c++17 -O3 -march=native -ffast-math -fopenmp flood.cpp -l:libembree4.so.4 -o flood
"${CXX:-g++}" -std=c++17 -O3 -march=native -ffast-math -fopenmp footprint.cpp -l:libembree4.so.4 -o footprint
