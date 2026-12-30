#!/bin/sh
set -eu
cd "$(dirname "$0")"
export TMPDIR="$PWD/scratch" LC_ALL=C
mkdir -p scratch/sweepinc logs
python3 -B sweep/reduce.py scratch/sweepinc/sweep_form.inc > logs/sweep_symbolic.txt
./compile.sh sweep/check.cpp -Iscratch/sweepinc -o scratch/sweep_jets
scratch/sweep_jets > logs/sweep_jets.txt
./compile.sh sweep/main.cpp -Iscratch/sweepinc -o scratch/sweep_main
if [ "${1:-}" = build ];then exit 0;fi
for step in small_location large_location small_curve large_curve;do
  scratch/sweep_main "$step" > "logs/sweep_$step.txt"
  tail -1 "logs/sweep_$step.txt"
done
python3 -B sweep/check.py > logs/sweep_check.txt
cat logs/sweep_check.txt
