#!/bin/sh
# Requires the Hessian margins of stability.sh. Compile and recompute all
# trial points from scratch, including the linear hull tests.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
python="${PYTHON:-python3}"
for s in solver_box poly_test values; do
    ./compile.sh "$s.cpp" -o "scratch/$s"
done
scratch/solver_box >scratch/solver_box.new
mv scratch/solver_box.new logs/solver_box.txt
tail -1 logs/solver_box.txt
"$python" -B poly_test.py scratch/poly_test >scratch/poly_test.new
mv scratch/poly_test.new logs/poly_test.txt
cat logs/poly_test.txt
scratch/values 7 191 >scratch/pinitial.txt
scratch/values 192 4000 >scratch/pbig.txt
cat scratch/pinitial.txt scratch/pbig.txt >scratch/values.new
mv scratch/values.new logs/values.txt
"$python" -B verify_values.py >scratch/values_check.new
mv scratch/values_check.new logs/values_check.txt
cat logs/values_check.txt
