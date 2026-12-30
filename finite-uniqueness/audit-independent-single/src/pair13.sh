#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs pair13
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d "$TMPDIR/pair13-XXXXXXXX")
trap 'rm -f "$tmp/coordinates.csv" "$tmp/seller.csv" "$tmp/buyer.csv" "$tmp/log" && rmdir "$tmp"' EXIT
PYTHON_RUN=${PYTHON:-python3}
nice -n 8 "$PYTHON_RUN" -B pair13.py "$tmp" >"$tmp/log"
for table in coordinates seller buyer; do
    mv "$tmp/$table.csv" "pair13/$table.csv"
done
mv "$tmp/log" logs/pair13.txt
cat logs/pair13.txt
"$PYTHON_RUN" -B verify_pair13.py >scratch/pair13_check.new
mv scratch/pair13_check.new logs/pair13_check.txt
cat logs/pair13_check.txt
