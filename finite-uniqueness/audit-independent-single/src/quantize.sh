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
  "$python_run" -B quantization/mpfinite.py >scratch/quant_finite_mp.new
  mv scratch/quant_finite_mp.new logs/mp/quant_finite.txt
  set -- 384 128 48 6
else
  dst=logs
  ./compile.sh quantization/finitelog.cpp -o scratch/quant_finite
  nice -n 8 scratch/quant_finite >scratch/quant_finite.new
  mv scratch/quant_finite.new logs/quant_finite.txt
  set -- 256 96 40 4
fi
tmp="scratch/quant-$1"
differences/build.sh "-DBITS=$1" ../quantization/phase.cpp -o "../$tmp"
nice -n 8 "$tmp" "$2" "$3" "$4" >"$tmp.txt"
sed 's/ time[0-9.]*$//' "$tmp.txt" >"$tmp.phase"
mv "$tmp.phase" "$dst/quant_phase.txt"
if [ "$dst" = logs ]; then
  for pair in uniform-law/profile:uniform_profile uniform-law/blocks:uniform_blocks quantization/tree:quant_tree quantization/match:quant_match quantization/dual:quant_dual; do
    "$python_run" -B "${pair%:*}.py" >"$tmp.log"
    mv "$tmp.log" "logs/${pair#*:}.txt"
    tail -1 "logs/${pair#*:}.txt"
  done
  ./compile.sh quantization/saving.cpp -o scratch/quant_saving
  nice -n 8 scratch/quant_saving 65536 >"$tmp.log"
  mv "$tmp.log" logs/quant_saving.txt
  "$python_run" -B quantization/check.py >"$tmp.check"
else
  "$python_run" -B quantization/check.py --mp >"$tmp.check"
fi
mv "$tmp.check" "$dst/quant_check.txt"
cat "$dst/quant_check.txt"
