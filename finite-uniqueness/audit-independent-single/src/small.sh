#!/bin/sh
# Small-support part of the economic transfer.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
python="${PYTHON:-python3}"
"$python" -B small/contact.py >scratch/small_contact.new
mv scratch/small_contact.new logs/small_contact.txt
for part in active plateau; do
  name="small_$part"
  ./compile.sh "small/$part.cpp" -o "scratch/$name"
  nice -n 8 "scratch/$name" >"scratch/$name.new"
  mv "scratch/$name.new" "logs/$name.txt"
  tail -1 "logs/$name.txt"
done
"$python" -B verify_small.py >scratch/small_check.new
mv scratch/small_check.new logs/small_check.txt
cat logs/small_check.txt
