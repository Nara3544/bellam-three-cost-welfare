#!/bin/sh
# Optional strict concavity of actual cost gaps, independent of the Hessian check.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
python="${PYTHON:-python3}"
record() {
  name="$1"
  shift
  "$@" >"scratch/$name.new"
  mv "scratch/$name.new" "logs/$name.txt"
  tail -n 1 "logs/$name.txt"
}
for tool in bend_test flow_test bend_uniform bend_finite; do
  ./compile.sh "$tool.cpp" -o "scratch/$tool"
done
record bend_test "$python" -B bend_test.py scratch/bend_test
record flow_test "$python" -B flow_test.py scratch/flow_test
record bend_uniform scratch/bend_uniform
record bend_finite scratch/bend_finite
record bend_check "$python" -B verify_bend.py
