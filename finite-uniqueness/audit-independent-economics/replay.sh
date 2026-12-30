#!/bin/bash
set -eu
cd "$(dirname "$0")"
export TMPDIR="$PWD" PYTHONDONTWRITEBYTECODE=1
mkdir -p bell/global free
cp -R ../astra29-free/{general,src} free/
cp ../astra29-bellam/*.{hpp,inc} ../astra29-bellam/{compile.sh,small.sh,single.sh,verify_small.py,contact.py,plateau.cpp} bell/
cp -R ../astra29-bellam/{single,small} bell/
cp ../astra29-bellam/global/*.hpp bell/global/
sh free/general/replay.sh --jobs 3 >free.log
(cd free; c++ -std=c++20 -O3 -ffp-contract=off -fno-fast-math -Isrc ../../astra29-free/tests/adverse.cpp -o adverse && ./adverse) >adverse.log
(cd bell; ./single.sh) >single.log
(cd bell; python3 -B contact.py >contact.log; ./compile.sh plateau.cpp -o scratch/plateau; scratch/plateau >plateau.log; ./small.sh) >bell.log
python3 -B bids.py >bids.log
python3 -B two.py >two.log
