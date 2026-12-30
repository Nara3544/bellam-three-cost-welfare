#!/bin/sh
# Complete k>=8 run using sweep for the stationary-point comparison.
set -eu
cd "$(dirname "$0")"
mkdir -p logs scratch
export LC_ALL=C TMPDIR="$PWD/scratch" PYTHONDONTWRITEBYTECODE=1
python="${PYTHON:-python3}"
rec(){
 name="$1"
 shift
 "$@" >"scratch/$name.sweep"
 mv "scratch/$name.sweep" "logs/$name.txt"
 tail -1 "logs/$name.txt"
}
for src in crosscheck domain station_domain activation plateau order ratio;do
 ./compile.sh "$src.cpp" -o "scratch/$src"
done
rec identity "$python" -B identity.py
rec crosscheck "$python" -B check.py scratch/crosscheck
rec domain scratch/domain
rec station_domain scratch/station_domain
rec active_test "$python" -B active_test.py
rec active scratch/activation
rec contact "$python" -B contact.py
rec plateau_test "$python" -B plateau_test.py
rec plateau scratch/plateau
rec order scratch/order
rec ratio scratch/ratio
./sweep.sh
rec sweep_all "$python" -B verify_logs.py --sweep
