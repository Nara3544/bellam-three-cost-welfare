#!/bin/sh
# Optional independent checks of memory and integer arithmetic in extensions.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch/san logs
export TMPDIR="$PWD/scratch" LC_ALL=C
export UBSAN_OPTIONS=halt_on_error=1 ASAN_OPTIONS=halt_on_error=1
for p in poly_test solver_box limit bend_test flow_test bend_finite values; do
    ./compile.sh "$p.cpp" -O1 -g0 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -o "scratch/san/$p"
done
for p in solver_box limit; do
    scratch/san/"$p" > scratch/san/"$p.txt"
    tail -1 scratch/san/"$p.txt"
done
for p in poly_test bend_test flow_test; do
    "${PYTHON:-python3}" -B "$p.py" scratch/san/"$p"
done
for m in 7 21 191; do scratch/san/bend_finite "$m" "$m"; done
for m in 7 21 191 192 4000; do scratch/san/values "$m"; done
echo "PASS additional sanitizer smoke tests"
