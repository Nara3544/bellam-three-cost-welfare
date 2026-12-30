#!/bin/sh
# Additional implementation checks, independent of the certificate run.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch/san logs
export TMPDIR="$PWD/scratch"
export LC_ALL=C
export UBSAN_OPTIONS=halt_on_error=1
export ASAN_OPTIONS=halt_on_error=1
for p in domain activation plateau ratio order uniform crosscheck finite; do
    ./compile.sh "$p.cpp" -O1 -g0 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -o "scratch/san/$p"
done
for p in domain activation plateau ratio order uniform; do
    scratch/san/"$p" > scratch/san/"$p.txt"
    tail -n 1 scratch/san/"$p.txt"
done
"${PYTHON:-python3}" -B check.py scratch/san/crosscheck
for m in 7 12 21 40 80 191; do
    scratch/san/finite "$m"
done
echo "PASS sanitizer smoke tests"
