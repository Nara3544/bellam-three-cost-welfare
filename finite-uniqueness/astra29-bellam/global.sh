#!/bin/sh
# The remaining sublevel K<=91/20, m>=7 is the independent station.sh certificate.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
for part in domain order ratio close; do
  name="global_$part"
  ./compile.sh "global/$part.cpp" -o "scratch/$name"
  nice -n 8 "scratch/$name" >"scratch/$name.new"
  mv "scratch/$name.new" "logs/$name.txt"
  tail -1 "logs/$name.txt"
done
"${PYTHON:-python3}" -B verify_global.py >scratch/global_check.new
mv scratch/global_check.new logs/global_check.txt
cat logs/global_check.txt
