#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p .build/tmp
export TMPDIR="$PWD/.build/tmp"
python3 -B shape/generate.py >.build/series.hpp
for target in region grid terms bends transitions;do
  "${CXX:-c++}" -O3 -std=c++20 -fno-fast-math -ffp-contract=off -Wall -Wextra -I .build -I src shape/$target.cpp -o .build/shape-$target
done
