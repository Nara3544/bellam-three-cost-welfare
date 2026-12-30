#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
./compile.sh continuum.cpp -o scratch/continuum
scratch/continuum >scratch/continuum.new
mv scratch/continuum.new logs/continuum.txt
cat logs/continuum.txt
