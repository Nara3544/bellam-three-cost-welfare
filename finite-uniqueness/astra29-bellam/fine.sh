#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p scratch logs
export TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
for part in front witness interior
do
   name="fine_$part"
   ./compile.sh "fine/$part.cpp" -o "scratch/$name"
   "scratch/$name" >"scratch/$name.new"
   mv "scratch/$name.new" "logs/$name.txt"
done
"${PYTHON:-python3}" -B fine/check.py >scratch/fine_check.new
mv scratch/fine_check.new logs/fine_check.txt
cat logs/fine_check.txt
