#!/bin/sh
# A regression for the endpoint response, plus an optional sanitizer build.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch/def_san logs
export TMPDIR="$PWD/scratch" LC_ALL=C
where=scratch/def_san
./compile.sh defects/response.cpp -o "$where/response"
"$where/response" >logs/defects_response.txt
cat logs/defects_response.txt
if [ "${1:-}" = "--response" ]; then exit 0; fi
export UBSAN_OPTIONS=halt_on_error=1 ASAN_OPTIONS=halt_on_error=1
"${PYTHON:-python3}" -B defects/collect.py --header >"$where/collected.inc"
for p in response reference finite uniform; do
    ./compile.sh -I"$where" "defects/$p.cpp" -O1 -g0 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all -o "$where/$p"
done
{
 "$where/response"
 "${PYTHON:-python3}" -B defects/identity.py "$where/reference"
 for m in 7 8 9 12 13 14 22 191; do "$where/finite" "$m" "$m"; done
 "$where/uniform" > "$where/uniform.txt"
 tail -1 "$where/uniform.txt"
 echo "PASS alternate sanitizer checks"
} >"$where/out.txt"
mv "$where/out.txt" logs/defects_sanity.txt
cat logs/defects_sanity.txt
