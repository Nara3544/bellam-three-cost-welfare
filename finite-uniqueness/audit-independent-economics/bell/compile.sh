#!/bin/sh
set -eu
cd "$(dirname "$0")"
export TMPDIR="$PWD/scratch"
mkdir -p scratch logs
exec "${CXX:-c++}" -std=c++20 -ffp-contract=off -fno-fast-math -O3 -Wall -Wextra -I. "$@"
