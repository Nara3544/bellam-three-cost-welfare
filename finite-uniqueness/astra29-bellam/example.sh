#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
./compile.sh finite-example/check.cpp -o scratch/example
scratch/example <finite-example/cases.txt >scratch/example.new
mv scratch/example.new logs/example.txt
tail -1 logs/example.txt
