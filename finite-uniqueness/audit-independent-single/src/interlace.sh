#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p logs scratch
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
./compile.sh interlace.cpp -o scratch/interlace
scratch/interlace 7 2499 >scratch/interlace.new
mv scratch/interlace.new logs/interlace.txt
"${PYTHON:-python3}" -B verify_interlace.py
