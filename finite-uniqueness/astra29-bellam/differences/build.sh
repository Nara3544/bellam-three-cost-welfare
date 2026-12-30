#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p ../scratch/diff
export TMPDIR="$PWD/../scratch/diff" LC_ALL=C
if [ -z "${MP_FLAGS-}" ] && [ -d /opt/homebrew/opt/mpfr ]; then
 MP_FLAGS='-I/opt/homebrew/opt/mpfr/include -I/opt/homebrew/opt/gmp/include -L/opt/homebrew/opt/mpfr/lib -L/opt/homebrew/opt/gmp/lib'
fi
exec "${CXX:-c++}" -std=c++20 -O3 -fno-fast-math -ffp-contract=off -Wall -Wextra ${MP_FLAGS-} "$@" -lmpfr -lgmp
