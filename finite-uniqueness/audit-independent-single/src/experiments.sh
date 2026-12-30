#!/bin/sh
# Exact examples for the directional and algorithmic arguments.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
"${PYTHON:-python3}" -B symbolic.py >scratch/symbolic.new
mv scratch/symbolic.new logs/symbolic.txt
cat logs/symbolic.txt
for name in tangent projection; do
    "${PYTHON:-python3}" -B "${name}_test.py" >"scratch/$name.new"
    mv "scratch/$name.new" "logs/$name.txt"
    cat "logs/$name.txt"
done
