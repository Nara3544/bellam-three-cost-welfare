#!/bin/sh
# The order and relative-width tests are shared with run.sh.
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
for job in domain uniform finite; do
  name="station_$job"
  ./compile.sh "$name.cpp" -o "scratch/$name"
  if [ "$job" = finite ]; then set -- 7 191; else set --; fi
  nice -n 8 "scratch/$name" "$@" >"scratch/$name.new"
  mv "scratch/$name.new" "logs/$name.txt"
  tail -1 "logs/$name.txt"
done
"${PYTHON:-python3}" -B verify_station.py >scratch/station_check.new
mv scratch/station_check.new logs/station_check.txt
cat logs/station_check.txt
