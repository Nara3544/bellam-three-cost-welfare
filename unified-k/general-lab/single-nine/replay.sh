#!/usr/bin/env bash
# Run from any directory; all generated files stay beside this script.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build logs
CXX=${CXX:-clang++}
FLAGS=(-std=c++17 -O3 -ffp-contract=off -fno-fast-math)

python3 -B verify_constants.py 2>&1 | tee logs/constants.log
python3 -B verify_case_split.py 2>&1 | tee logs/case_split.log
python3 -B verify_penalty.py 2>&1 | tee logs/penalty.log

methods=("$@")
if ((${#methods[@]} == 0)); then
  methods=(strict shared weighted)
fi
for method in "${methods[@]}"; do
  case "$method" in
    strict|shared|weighted) ;;
    *) printf 'unknown method: %s\n' "$method" >&2; exit 2 ;;
  esac
  for mode in padded directed; do
    binary="build/${method}_${mode}"
    log="logs/${method}_${mode}.log"
    printf 'BUILD %s %s\n' "$method" "$mode"
    if [[ "$mode" == directed ]]; then
      "$CXX" "${FLAGS[@]}" -DDIRECTED_REPLAY "verify_${method}.cpp" -o "$binary"
    else
      "$CXX" "${FLAGS[@]}" "verify_${method}.cpp" -o "$binary"
    fi
    printf 'RUN %s %s\n' "$method" "$mode"
    "$binary" 2>&1 | tee "$log"
  done
done
