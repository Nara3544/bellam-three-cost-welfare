#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p .build/tmp results
export TMPDIR="$PWD/.build/tmp"
"${CXX:-c++}" -std=c++20 -O3 -fno-fast-math -ffp-contract=off -I src stability/slopes.cpp -o .build/slopes
.build/slopes >.build/slopes.log
python3 -B stability/test.py >.build/stability-tests.log
for f in slopes stability-tests; do
  cp ".build/$f.log" "results/$f.log"
  cat "results/$f.log"
done
