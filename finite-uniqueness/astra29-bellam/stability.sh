#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
for tool in limit stability; do
    ./compile.sh "$tool.cpp" -o "scratch/$tool"
    "scratch/$tool" >"scratch/$tool.new"
    mv "scratch/$tool.new" "logs/$tool.txt"
    tail -n 1 "logs/$tool.txt"
done
"${PYTHON:-python3}" -B verify_stability.py >scratch/stability_check.new
mv scratch/stability_check.new logs/stability_check.txt
cat logs/stability_check.txt
