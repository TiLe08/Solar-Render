#!/bin/sh
set -eu
cd "$(dirname "$0")"
"${CXX:-g++}" -std=c++17 -O3 -march=native -ffast-math -fopenmp summit.cpp -l:libembree4.so.4 -o summit
