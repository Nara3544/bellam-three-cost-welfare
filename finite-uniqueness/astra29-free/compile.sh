#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p .build/tmp
export TMPDIR="$PWD/.build/tmp"
if [ "$#" = 0 ]; then
    set -- activation coarse metric region cone prelude outer zone finite test_enclosures test_trans adverse centers
fi
for name in "$@"; do
  case "$name" in
    test_*|adverse) dir=tests ;;
    centers) dir=extras ;;
    *) dir=src ;;
  esac
  "${CXX:-c++}" -O3 -std=c++20 -fno-fast-math -ffp-contract=off -Wall -Wextra -I src "$dir/$name.cpp" -o ".build/$name"
done
