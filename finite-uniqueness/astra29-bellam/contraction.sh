#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
for name in check limit identity odds
do
  "${PYTHON:-python3}" -B "contraction/$name.py" >"scratch/contraction_$name.new"
  mv "scratch/contraction_$name.new" "logs/contraction_$name.txt"
done
./compile.sh contraction/spectrum.cpp -o scratch/spectrum
scratch/spectrum >scratch/spectrum.new
mv scratch/spectrum.new logs/contraction_spectrum.txt
"${PYTHON:-python3}" -B contraction/verify.py
