#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp -fPIC -shared field.cpp -o field.so
