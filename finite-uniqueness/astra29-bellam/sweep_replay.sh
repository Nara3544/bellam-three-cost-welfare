#!/bin/sh
# Verify coverage exactly and recompute only the curvature leaves.
set -eu
cd "$(dirname "$0")"
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
py="${PYTHON:-python3}"
d=scratch/sweep_replay
mkdir -p "$d" logs
"$py" -B sweep/reduce.py "$d/sweep_form.inc" >"$d/identity"
./compile.sh -I"$d" sweep/replay.cpp -o "$d/run"
"$py" -B sweep/replay.py logs "$d/run" >"$d/replay"
mv "$d/replay" logs/sweep_replay.txt
cat logs/sweep_replay.txt
