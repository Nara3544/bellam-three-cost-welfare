#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs/mp
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
python_run="${PYTHON:-python3}"
if [ "${1-}" = "--mp" ]; then
  dst=logs/mp
  CXX="${MP_CXX:-g++-16}"
  export CXX
  nice -n 10 "$python_run" -B mpverify.py --law
  set -- 384 128 48 6
else
  dst=logs
  ./compile.sh law/finite.cpp -o scratch/law_finite
  nice -n 8 scratch/law_finite 2500 >scratch/law_finite.new
  mv scratch/law_finite.new logs/law_finite.txt
  set -- 256 96 40 4
fi
tmp="scratch/law-$1"
differences/build.sh "-DBITS=$1" ../law/tail.cpp -o "../$tmp"
nice -n 8 "$tmp" "$2" "$3" "$4" >"$tmp.txt"
mv "$tmp.txt" "$dst/law_tail.txt"
"$python_run" -B law/bounds.py "$dst/curves.txt" >"$tmp.bounds"
mv "$tmp.bounds" "$dst/law_bounds.txt"
"$python_run" -B law/tree_test.py >"$tmp.tree"
mv "$tmp.tree" logs/law_tree.txt
"$python_run" -B law/check.py "$dst" >"$tmp.check"
mv "$tmp.check" "$dst/law_check.txt"
cat "$dst/law_check.txt"
