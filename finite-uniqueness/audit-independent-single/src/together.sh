#!/bin/sh
# Complete common proof for k>=8, from polynomial construction through curvature.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
py="${PYTHON:-python3}"
./single.sh
"$py" -B contact.py >logs/contact.txt
for f in plateau station_domain order ratio;do
    ./compile.sh "$f.cpp" -o "scratch/$f"
    "scratch/$f" >"logs/$f.txt"
    tail -1 "logs/$f.txt"
done
./sweep.sh
"$py" -B single/check.py logs --all >logs/together.txt
cat logs/together.txt
