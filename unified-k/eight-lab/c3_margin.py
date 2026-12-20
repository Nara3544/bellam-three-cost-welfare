#!/usr/bin/env python3
"""C3 margin certificates: exact induction base for the k = 8 reduction.

The seven-cost proof (seven-cost/SHARP.md section 3) reduces a hypothetical
strict failure to an active, ordered high test using two ingredients that must
be re-certified at k = 8:

  (i)   All 8 costs present with positive masses: a strict failure at target
        K (welfare ratio < K/(1+K)) is impossible for any instance with at
        most 7 seller costs, because such an instance has ratio >= gamma_7.
        Requires:  gamma_7 > K/(1+K)  for every 0 < K <= K_D^(8).
  (ii)  n_K(c_7) <= 1 (equivalently N_K(c_7) <= 1): conditioning away the top
        seller atom gives a 7-cost instance whose losses scale by F_6 and whose
        benchmark scales by at least F_6, contradicting the seven-cost
        guarantee.  Requires the same inequality.

Since K/(1+K) is strictly increasing in K and K_D^(8) <= K_witness < K_hi
(the family infimum is at most its witness value), it suffices to certify

        gamma_7_lo  >  K_hi / (1 + K_hi)

with the PROVED seven-cost lower bracket (seven-cost/SHARP.md section 1) and
the exact k = 8 witness upper bracket (breaker/witnesses_k8_9_10.json,
independently verified by breaker/verify_witnesses_k8_9_10.py).

We also compute the analogous certified margin used at k = 7 (six-cost bracket
K_D^(6) >= 2367/500 from six-cost/SHARP.md section 1 against the seven-cost
target k_7 = 462573/100000) to compare margin sizes exactly.

Zero floats in every certificate; floats are display only.  Run with
assertions enabled.
"""

from __future__ import annotations

import sys
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("c3 scripts must run with assertions enabled (never -O)")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from c3_ordered_majorant import load_k8_witness  # noqa: E402


def main() -> None:
    w = load_k8_witness()
    K_hi = w["K_hi"]
    K_lo = w["K_lo"]

    # Proved seven-cost lower bracket, seven-cost/SHARP.md section 1:
    # gamma_7 >= 82224527686805553773532258562829601032781477292846 / 10^50.
    gamma7_lo = Q(82224527686805553773532258562829601032781477292846, 10**50)

    # (i)+(ii) certificate at k = 8.
    target_hi = K_hi / (1 + K_hi)
    margin8 = gamma7_lo - target_hi
    assert margin8 > 0
    assert K_lo / (1 + K_lo) < target_hi  # monotonicity sanity
    print("CERT k=8 induction base (exact):")
    print(f"  gamma_7_lo          = {float(gamma7_lo):.15f}")
    print(f"  K_hi/(1+K_hi)       = {float(target_hi):.15f}   (K_hi = {float(K_hi):.16f})")
    print(f"  margin8 = gamma_7_lo - K_hi/(1+K_hi) = {margin8}")
    print(f"  margin8 float       = {float(margin8):.15e}  > 0  EXACT")
    print("  => for every 0 < K <= K_D^(8) < K_hi: gamma_7 > K/(1+K) exactly.")
    print("  => all 8 costs present; min cost shift to 0 valid; n_K(c_7) <= 1 by")
    print("     top-atom conditioning against the seven-cost guarantee. EXACT.")

    # Analogous certified margin at k = 7 (for comparison).
    # Six-cost family lower bracket K_D^(6) >= 2367/500 (six-cost/SHARP.md section 1,
    # diagonal forced-majorant lower bound) plus six-cost sharpness gamma_6 = tau_D^(6)
    # gives gamma_6 >= (2367/500)/(1 + 2367/500) = 2367/2867.
    gamma6_lo = Q(2367, 2867)
    k7 = Q(462573, 100000)  # seven-cost target odds, seven-cost/SHARP.md
    margin7 = gamma6_lo - k7 / (1 + k7)
    assert margin7 > 0
    print("CERT k=7 induction base (exact, for comparison):")
    print(f"  gamma_6_lo = 2367/2867 = {float(gamma6_lo):.15f}")
    print(f"  k_7/(1+k_7)             = {float(k7/(1+k7)):.15f}")
    print(f"  margin7 = {margin7} = {float(margin7):.15e}  > 0  EXACT")

    # Margin shrinkage factor.
    ratio = margin8 / margin7
    print(f"  margin8/margin7 = {float(ratio):.6f}  (induction margin shrinks at k=8)")
    assert ratio < 1

    # Witness dominance: K_D^(8) <= K_witness < K_hi (family inf <= witness value).
    assert w["K_w"] < K_hi
    print(f"  K_D^(8) <= K_witness = {float(w['K_w']):.17g} < K_hi = {float(K_hi):.17g}")
    print("c3_margin: ALL CERTIFICATES PASS")


if __name__ == "__main__":
    main()
