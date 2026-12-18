#!/usr/bin/env bash
# End-to-end check of the three-cost theorem. Run inside lean/.
# Requires the toolchain in lean-toolchain (Lean 4.24.0) and the mathlib pinned in
# lake-manifest.json. Set SKIP_CACHE=1 where the mathlib cache host is unreachable;
# `lake build` then compiles mathlib from source.
set -euo pipefail
cd "$(dirname "$0")"
lean --version
lake --version
if [ "${SKIP_CACHE:-0}" != 1 ]; then
  lake exe cache get || echo "mathlib cache unavailable; building from source"
fi
lake build BellamMain BellamTies
lake env lean Audit.lean
out=$(lake env lean EndToEndAudit.lean)
echo "$out"
# Every main theorem must depend only on Lean's standard axioms.
n=$(echo "$out" | grep -c "depends on axioms: \[propext, Classical.choice, Quot.sound\]")
[ "$n" -eq 9 ] || { echo "FAIL: unexpected axioms"; exit 1; }
# No sorry, admit or project axiom in the sources.
if grep -nE '\bsorry\b|\badmit\b|^[[:space:]]*axiom[[:space:]]|native_decide|implemented_by|\bunsafe\b' ./*.lean; then
  echo "FAIL: sorry/admit/axiom/native_decide/implemented_by/unsafe found"; exit 1
fi
echo "PASS: guarantee3 = ofReal (1 - Lstar), standard axioms only"
