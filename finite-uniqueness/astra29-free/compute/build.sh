#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p .build/tmp results
export TMPDIR="$PWD/.build/tmp"
for target in chart fast; do
    "${CXX:-c++}" -O3 -std=c++20 -fno-fast-math -ffp-contract=off -Wall -Wextra -I src compute/$target.cpp -o .build/$target
done
.build/chart >results/chart.log
.build/chart export >.build/charts.txt
