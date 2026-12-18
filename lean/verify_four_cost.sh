#!/usr/bin/env bash
# Check of the four-cost counterexample and the Appendix B family lower bound. Run inside lean/.
# Same toolchain and mathlib as verify_end_to_end.sh. Set SKIP_CACHE=1 where the
# mathlib cache host is unreachable.
set -euo pipefail
cd "$(dirname "$0")"
lean --version
if [ "${SKIP_CACHE:-0}" != 1 ]; then
  lake exe cache get || echo "mathlib cache unavailable; building from source"
fi
lake build Bellam4Witness Bellam4Family Bellam4Rho
out=$(lake env lean FourCostAudit.lean)
echo "$out"
n=$(echo "$out" | grep -c "depends on axioms: \[propext, Classical.choice, Quot.sound\]")
[ "$n" -eq 10 ] || { echo "FAIL: unexpected axioms"; exit 1; }
if grep -nE '\bsorry\b|\badmit\b|^[[:space:]]*axiom[[:space:]]|native_decide|implemented_by|\bunsafe\b' ./*.lean; then
  echo "FAIL: sorry/admit/axiom/native_decide/implemented_by/unsafe found"; exit 1
fi
echo "PASS: guarantee 4 <= ofReal rho_w < 419/500 <= famValue <= rho4, standard axioms only"
