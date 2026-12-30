#!/bin/sh
# Separate regressions. The proof itself never invokes these samplers.
set -eu
cd "$(dirname "$0")"
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
d=scratch/sweep_sanity
mkdir -p "$d" logs
py="${PYTHON:-python3}"
"$py" -B sweep/reduce.py "$d/sweep_form.inc" >"$d/algebra"
for src in fields walk;do
 ./compile.sh -I"$d" "sweep/$src.cpp" -o "$d/$src"
done
"$py" -B sweep/fields.py "$d/fields" >logs/sweep_fields.txt
"$d/walk" >logs/sweep_walk.txt
tail -1 logs/sweep_fields.txt
tail -1 logs/sweep_walk.txt
if [ "${1:-}" = fast ];then exit 0;fi
export UBSAN_OPTIONS=halt_on_error=1 ASAN_OPTIONS=halt_on_error=1
for src in fields walk check;do
  ./compile.sh -I"$d" "sweep/$src.cpp" -O1 -g0 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -o "$d/$src-san"
done
{
 "$d/check-san"
 "$py" -B sweep/fields.py "$d/fields-san"
 "$d/walk-san" 14
 echo "PASS sweep sampler sanitizer"
} >"$d/sanity"
mv "$d/sanity" logs/sweep_sanity.txt
tail -1 logs/sweep_sanity.txt
