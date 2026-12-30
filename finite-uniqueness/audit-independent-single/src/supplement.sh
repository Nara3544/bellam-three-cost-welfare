#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
PYTHON_RUN=${PYTHON:-python3}
for name in descent transport ties local; do
    nice -n 8 "$PYTHON_RUN" -B "$name"_test.py >"scratch/$name.new"
    mv "scratch/$name.new" "logs/$name.txt"
    tail -1 "logs/$name.txt"
done
