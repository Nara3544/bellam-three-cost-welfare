#!/bin/sh
# Alternate curvature calculation using only nonroot projections.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch/gen logs
export TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
python="${PYTHON:-python3}"
record() {
  name="$1"
  shift
  "$@" >"scratch/$name.new"
  mv "scratch/$name.new" "logs/$name.txt"
  tail -n 1 "logs/$name.txt"
}
record defects_collect "$python" -B defects/collect.py
"$python" -B defects/collect.py --header >scratch/gen/collected.inc
for src in reference finite uniform; do
  ./compile.sh -Iscratch/gen "defects/$src.cpp" -o "scratch/defects_$src"
done
record defects_identity "$python" -B defects/identity.py ./scratch/defects_reference
record defects_uniform scratch/defects_uniform
record defects_finite scratch/defects_finite
record defects_check "$python" -B defects/check.py
