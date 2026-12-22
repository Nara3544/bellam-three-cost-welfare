#!/usr/bin/env bash
# Order-bridge: replay all FULL_ORDER transitive dependency checkers.
# Run from this directory:  bash replay_checkers.sh
# Requires: python3 (3.11+ for verify_prefix_integral.py), clang++ or g++.
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
TEAMB="$HERE/../../wave3/teamB_localization"
PY=python3
# verify_prefix_integral.py needs Python 3.11+ (sys.set_int_max_str_digits)
PY311="$(command -v python3.11 || command -v python3.12 || command -v python3.13 || echo "$PY")"

echo "=== Order-bridge checker replay ==="
echo "teamB_localization: $TEAMB"
echo ""

cd "$TEAMB"

echo "--- FULL_ORDER section 1: verify_decline.cpp ---"
clang++ -O3 -std=c++17 -ffp-contract=off verify_decline.cpp -o /tmp/ob_decline
/tmp/ob_decline
# Expected: PASS 10255577

echo ""
echo "--- FULL_ORDER section 2: verify_wide.py ---"
"$PY" -B verify_wide.py
# Expected: PASS 1/10 3007 / PASS 1/8 2283 / PASS 3/20 5085

echo ""
echo "--- TERMINAL_GLOBAL: verify_terminal.py ---"
"$PY" -B verify_terminal.py
# Expected: PASS 6363

echo ""
echo "--- TOP_FLOOR: verify_top_floor.cpp ---"
clang++ -O3 -std=c++17 -ffp-contract=off verify_top_floor.cpp -o /tmp/ob_top_floor
/tmp/ob_top_floor
# Expected: PASS 11001893

echo ""
echo "--- FIRST_GLOBAL: verify_first_global.cpp ---"
clang++ -O3 -std=c++17 -ffp-contract=off verify_first_global.cpp -o /tmp/ob_first_global
/tmp/ob_first_global
# Expected: PASS 11181047

echo ""
echo "--- TAIL_MOTION: verify_tail.py ---"
"$PY" -B verify_tail.py
# Expected: PASS 2645

echo ""
echo "--- TAIL_MOTION prefix cap: verify_prefix_cap.py ---"
"$PY" -B verify_prefix_cap.py
# Expected: PASS 3363

echo ""
echo "--- SPLIT_JOINT: verify_split_joint.py ---"
"$PY" -B verify_split_joint.py
# Expected: PASS witness 10 444 / PASS witness 13 436 / PASS 2385 / PASS 431 / PASS 811

echo ""
echo "--- UNIFORM: verify_uniform.py ---"
"$PY" -B verify_uniform.py
# Expected: PASS 0 3565 / PASS 1/200 5877

echo ""
echo "--- GAP_CONTACT: verify_gap.cpp ---"
clang++ -O3 -std=c++17 -ffp-contract=off verify_gap.cpp -o /tmp/ob_gap
/tmp/ob_gap
# Expected: PASS 11382787

echo ""
echo "--- TOP_CONTACT: verify_top_contact.py ---"
"$PY" -B verify_top_contact.py
# Expected: PASS sellers, strip, later ranks, low comparisons: 100 43 49 1703

echo ""
echo "--- TOP_CONTACT: verify_low_tail.py ---"
"$PY" -B verify_low_tail.py
# Expected: PASS 169

echo ""
echo "--- PREFIX_INTEGRAL: verify_prefix_integral.py (Python 3.11+) ---"
"$PY311" -B verify_prefix_integral.py
# Expected: PASS base, improved, covariance-loss 22 28 8

echo ""
echo "=== All checker replays completed ==="
