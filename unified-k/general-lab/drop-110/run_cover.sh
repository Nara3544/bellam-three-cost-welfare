#!/bin/bash
# Full 30-slice cover at exact cap 4071/1000, SINGLE CORE: exactly one slice
# process at a time, sequential loop, no parallel jobs.
# Usage: ./run_cover.sh [binary]   (default binary /tmp/drop110)
# Per-slice raw logs: logs/slice-XX.log ; summary: logs/cover-summary.txt
set -euo pipefail
cd "$(dirname "$0")"
BIN=${1:-/tmp/drop110}
SUM=logs/cover-summary.txt
: > "$SUM"
{
  echo "# full cover start $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "# binary: $BIN"
  echo "# source SHA-256: $(shasum -a 256 verify_order_split_drop_110.cpp | cut -d' ' -f1)"
  echo "# build flags: -std=c++17 -O3 -fno-fast-math -ffp-contract=off"
} >> "$SUM"
for j in $(seq 0 29); do
  L=$(printf "logs/slice-%02d.log" "$j")
  {
    echo "=== slice $j start $(date -u +%Y-%m-%dT%H:%M:%SZ) ==="
    /usr/bin/time -l "$BIN" "$j"
    echo "rc=$? end $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  } > "$L" 2>&1
  line=$(grep "^PASS " "$L" || true)
  if [[ "$line" =~ ^PASS[[:blank:]]$j[[:blank:]][1-9][0-9]*$ ]]; then
    echo "$line" >> "$SUM"
    echo "$line"
  else
    echo "SLICE $j NO-PASS (see $L)" >> "$SUM"
    echo "SLICE $j NO-PASS (see $L)"
    exit 1
  fi
done
echo "# full cover end $(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$SUM"
