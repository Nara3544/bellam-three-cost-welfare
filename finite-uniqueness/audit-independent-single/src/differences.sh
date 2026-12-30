#!/bin/sh
# The finite-difference and interlacing extension needs a C++20 compiler
# and MPFR/GMP. Run stability.sh and values.sh before using these conclusions.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch/diff logs/mp
export LC_ALL=C TMPDIR="$PWD/scratch/diff" PYTHONDONTWRITEBYTECODE=1
if [ "${1-}" = "--mp" ]; then
  prefix=mp
  target=logs/mp
  CXX="${MP_CXX:-g++-16}"
  export CXX
  bits=384
  set -- 11 7 14 128 54
else
  prefix=std
  target=logs
  bits=256
  set -- 11 7 13 96 48
fi
temp="scratch/diff/$prefix"
differences/build.sh "-DBITS=$bits" formal.cpp -o "../$temp-formal"
nice -n 8 "$temp-formal" "$@" "$temp-curves" 8 >"$temp-formal.txt"
"${PYTHON:-python3}" -B differences/major.py "$temp-curves" values.csv >"$temp-signs"
"${PYTHON:-python3}" -B differences/rates.py "$temp-curves" values.csv >"$temp-rates"
mv "$temp-rates" "$target/rates.txt"
mv "$temp-formal.txt" "$target/formal.txt"
mv "$temp-curves" "$target/curves.txt"
mv "$temp-signs" "$target/differences.txt"
tail -3 "$target/differences.txt"
tail -1 "$target/rates.txt"
