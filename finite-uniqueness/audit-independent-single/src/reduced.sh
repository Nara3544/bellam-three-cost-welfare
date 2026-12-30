#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs pair13/reduced
export TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
python_run="${PYTHON:-python3}"
tmp=$(mktemp -d "$TMPDIR/reduced-XXXXXXXX")
nice -n 8 "$python_run" -B law/balanced.py "$tmp" >scratch/law_balanced.new
"$python_run" -B law/standalone.py "$tmp" >scratch/law_sweep.new
"$python_run" -B law/readback.py "$tmp" >scratch/law_caps_check.new
"$python_run" -B law/support_test.py >scratch/law_support.new
for table in seller bounds buyer_1 buyer_13 buyer_64 buyer_256 buyer_2049; do
    mv "$tmp/$table.csv" "pair13/reduced/$table.csv"
done
rmdir "$tmp"
for name in balanced sweep caps_check support; do
    mv "scratch/law_$name.new" "logs/law_$name.txt"
    tail -1 "logs/law_$name.txt"
done
