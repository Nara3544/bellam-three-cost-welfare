#!/bin/sh
# Optional regression on the saved polynomial certificate and the activation tree.
set -eu
cd "$(dirname "$0")"
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
d=scratch/single_sanity
mkdir -p "$d" logs
py="${PYTHON:-python3}"
"$py" -B single/propose.py "$d/trial.json"
cmp "$d/trial.json" single/certificate.json
"$py" -B single/verify.py single/certificate.json >"$d/verify"
cmp "$d/verify" logs/single_trial.txt
"$py" -B single/interpolate.py single/certificate.json >"$d/nodal"
cmp "$d/nodal" logs/single_interpolate.txt
./compile.sh single/active.cpp -O1 -g0 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -o "$d/active-san"
export UBSAN_OPTIONS=halt_on_error=1 ASAN_OPTIONS=halt_on_error=1
"$d/active-san" >"$d/full"
cmp "$d/full" logs/single_active.txt
{
 echo 'PASS regenerated polynomial certificate is byte-identical'
 echo 'PASS both exact integer verifiers reproduce logs'
 echo 'PASS one and many inactive ranks, complete ASan and UBSan replay'
} >logs/single_sanity.txt
cat logs/single_sanity.txt
