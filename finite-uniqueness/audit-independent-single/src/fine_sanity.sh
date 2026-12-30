#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
./compile.sh fine/identity.cpp -o scratch/fine_identity
"${PYTHON:-python3}" -B fine/identity.py >scratch/fine_identity.new
mv scratch/fine_identity.new logs/fine_identity.txt
cat logs/fine_identity.txt
