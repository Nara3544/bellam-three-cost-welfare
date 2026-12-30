#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
mkdir -p results
./compile.sh centers
./shape/build.sh
.build/shape-region >.build/shape-region.log
.build/shape-bends >.build/shape-bends.log
.build/shape-transitions >.build/shape-transitions.log
.build/shape-grid >.build/shape-grid.log
python3 -B shape/test.py >.build/shape-tests.log
python3 -B shape/short.py >.build/check-widths.log
tail -n 1 .build/check-widths.log >.build/short-widths.log
for name in shape-region shape-grid shape-bends shape-transitions short-widths shape-tests; do
    cp ".build/$name.log" "results/$name.log"
    cat "results/$name.log"
done
