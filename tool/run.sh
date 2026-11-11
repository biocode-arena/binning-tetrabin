#!/bin/bash
# usage: run.sh <contigs.fna> <depth.tsv> <bams manifest|-> <out.tsv> <threads>
set -e
DIR="$(cd "$(dirname "$0")" && pwd)"
BIN="$DIR/bin/tetrabin"
if [ ! -x "$BIN" ]; then
  # fall back to a private build if build.sh was not run (source dir may be read-only)
  TMPB="$(mktemp -d "${TMPDIR:-/tmp}/tetrabin.XXXXXX")"
  g++ -O3 -march=native -fopenmp -std=c++17 -o "$TMPB/tetrabin" "$DIR/src/binner.cpp" 2>/dev/null \
    || g++ -O3 -fopenmp -std=c++17 -o "$TMPB/tetrabin" "$DIR/src/binner.cpp"
  BIN="$TMPB/tetrabin"
fi
THREADS="${5:-8}"
export OMP_NUM_THREADS="$THREADS"
exec "$BIN" "$1" "$2" "$3" "$4" "$THREADS"
