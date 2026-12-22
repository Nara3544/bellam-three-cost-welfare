#!/bin/bash
# Reproduce the original-split audit slice runs (single core, one slice
# process at a time). Read-only on the repo; builds into a temp dir.
#
# Usage: bash build_and_run.sh <workdir> <slice> [slice ...]
# Example: bash build_and_run.sh /tmp/osplit-repro 7 8 9 10
#
# Binaries built (all from archived, read-only sources):
#   teamb   = wave3/teamB_localization/verify_order_split.cpp
#             (Dec-20 original; cap I(91)/20 interval; exp-only floors;
#             margin lo/hi; bare-double logR with 1e-10 slack)
#             flags: clang++ -std=c++17 -O3 -ffp-contract=off   (as documented)
#   dropuni = general-lab/drop-uniform/verify_order_split_drop_uniform.cpp
#             (witness-cap lineage minus inv7; cap (I(448146)/100000).h;
#             hardened 1-ulp lo/hi; certified logR)
#             flags: g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off
#   witcap  = eight-lab/order-split-witness-cap/verify_order_split_witness_cap.cpp
#             (hardened + inv7; cap (I(454362)/100000).h)
#   v1      = dropuni source with cap reverted to (I(454362)/100000).h
#             (the drop-uniform README section 6 "cap reverted" diagnostic)
#   v4      = dropuni source with cap set to (I(91)/20).h
#             (hardened exp-only arithmetic at the original cap)
set -u
WORK="${1:?workdir required}"; shift
UK="$(cd "$(dirname "$0")/../../.." && pwd)"
mkdir -p "$WORK"
cd "$WORK" || exit 1

TEAMB_SRC="$UK/wave3/teamB_localization/verify_order_split.cpp"
DROPUNI_SRC="$UK/general-lab/drop-uniform/verify_order_split_drop_uniform.cpp"
WITCAP_SRC="$UK/eight-lab/order-split-witness-cap/verify_order_split_witness_cap.cpp"

shasum -a 256 "$TEAMB_SRC" "$DROPUNI_SRC" "$WITCAP_SRC"

clang++ -std=c++17 -O3 -ffp-contract=off "$TEAMB_SRC" -o teamb || exit 1
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off "$DROPUNI_SRC" -o dropuni || exit 1
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off "$WITCAP_SRC" -o witcap || exit 1
sed 's/I(448146)\/100000/I(454362)\/100000/' "$DROPUNI_SRC" > v1_cap454362.cpp
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off v1_cap454362.cpp -o v1 || exit 1
sed 's/I k=(I(448146)\/100000).h/I k=(I(91)\/20).h/' "$DROPUNI_SRC" > v4_cap91_20.cpp
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off v4_cap91_20.cpp -o v4 || exit 1
shasum -a 256 v1_cap454362.cpp v4_cap91_20.cpp

for s in "$@"; do
  for b in teamb dropuni witcap v1 v4; do
    echo "=== $b slice $s start $(date -u +%H:%M:%S) UTC ==="
    /usr/bin/time -l ./"$b" "$s" 2>&1 | grep -E "PASS|stop|real|user"
    echo "=== $b slice $s end $(date -u +%H:%M:%S) UTC ==="
  done
done
echo "=== ALL DONE $(date -u +%H:%M:%S) UTC ==="
