#!/bin/bash
# Build tetrabin into ./bin (relative to this script's directory).
set -e
cd "$(dirname "$0")"
mkdir -p bin
CXX=${CXX:-g++}
command -v "$CXX" >/dev/null 2>&1 || CXX=c++
$CXX -O3 -march=native -fopenmp -std=c++17 -o bin/tetrabin src/binner.cpp 2>/dev/null \
  || $CXX -O3 -fopenmp -std=c++17 -o bin/tetrabin src/binner.cpp
echo "built bin/tetrabin"
