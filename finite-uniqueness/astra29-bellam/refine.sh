#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
python="${PYTHON:-python3}"
./compile.sh global/emit.cpp -o scratch/g_emit
"$python" -B global_test.py ./scratch/g_emit >scratch/global_test.new
"$python" -B small/refine.py scratch/coordinates.new >scratch/small_refine.new
"$python" -B small/compare.py scratch/coordinates.new >scratch/small_compare.new
mv scratch/global_test.new logs/global_test.txt
mv scratch/coordinates.new small/coordinates.csv
mv scratch/small_refine.new logs/small_refine.txt
mv scratch/small_compare.new logs/small_compare.txt
cat logs/global_test.txt logs/small_refine.txt logs/small_compare.txt
