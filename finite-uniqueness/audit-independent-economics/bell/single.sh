#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
py="${PYTHON:-python3}"
"$py" -B single/propose.py scratch/trial.json
"$py" -B single/verify.py scratch/trial.json > logs/single_trial.txt
"$py" -B single/interpolate.py scratch/trial.json > logs/single_interpolate.txt
./compile.sh single/active.cpp -o scratch/single_active
scratch/single_active > logs/single_active.txt
"$py" -B single/check.py logs > logs/single_check.txt
cat logs/single_check.txt
