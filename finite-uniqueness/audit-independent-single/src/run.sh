#!/bin/sh
# Rebuild and verify all new certificates sequentially.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export TMPDIR="$PWD/scratch"
export PYTHONDONTWRITEBYTECODE=1
export LC_ALL=C
python="${PYTHON:-python3}"
{
  uname -srm
  "${CXX:-c++}" --version
  "$python" --version
  printf '%s\n' 'c++ -std=c++20 -ffp-contract=off -fno-fast-math -O3 -Wall -Wextra -I.'
} >logs/machine.txt
for src in domain activation plateau order ratio uniform finite crosscheck; do
  ./compile.sh "$src.cpp" -o "scratch/$src"
done
record() {
  name="$1"
  shift
  "$@" >"scratch/$name.new"
  mv "scratch/$name.new" "logs/$name.txt"
  tail -n 1 "logs/$name.txt"
}
record identity "$python" -B identity.py
record crosscheck "$python" -B check.py scratch/crosscheck
record domain scratch/domain
record active_test "$python" -B active_test.py
record active scratch/activation
record contact "$python" -B contact.py
record plateau_test "$python" -B plateau_test.py
record plateau scratch/plateau
record order scratch/order
record ratio scratch/ratio
record uniform scratch/uniform
record finite scratch/finite 7 191
record check "$python" -B verify_logs.py
