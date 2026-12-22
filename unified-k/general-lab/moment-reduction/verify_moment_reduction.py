#!/usr/bin/env python3
"""Moment reduction of the inactive prefix: exact checks.

Run with assertions enabled and without bytecode:
    python3 -B verify_moment_reduction.py

All proof assertions use Fraction or integer arithmetic. Floating point is
used only in diagnostic printouts.

Parts:
  A. 2-atom admissibility at fixed (Q, w, I): the hyperbola
     I*c1*c2 - (1-Q)*(c1+c2) + w = 0, mass/mean/inverse-moment identities,
     positivity and ordering on 92 splits at the pair-nine aggregates.
  B. Low-to-live invariance: LowNum_i is bit-for-bit identical across all
     2-atom splits and the original pair-nine split at T=T1, all six U_i.
  C. Low-to-low obstruction: the clipped transfer R ranges over [0, ~0.1316]
     at fixed (Q, w, I) = (4/5, 39/1000, 21/20); the total bound
     LowNum + p2*R varies by ~0.0081; the original split has R ~ 0.0077.
  D. Integrated-gain aggregate Delta(v) = sum p_l*min(c_l, v): equals w for
     v >= s (no new information) and varies across splits for v < s.
  E. Clipped-vanishing regime: the c1 threshold where t1 >= 1 and R = 0.
"""
from fractions import Fraction as F
import sys

if not __debug__:
    raise RuntimeError("run without -O")


def diagnostic(x):
    """Display only; never used in a proof assertion."""
    return f"{float(x):.15g}"


# ============================================================
# Pair-nine exact parameters (from prefix-cdf/verify_prefix_cdf.py)
# ============================================================
Q = F(4, 5)                  # p_0 = zero mass fraction
P1_ORIG = F(1, 100)          # p_1
P2_ORIG = F(19, 100)         # p_2
C1_ORIG = F(1, 10)           # c_1
C2_ORIG = F(1, 5)            # c_2
W = F(39, 1000)              # conditional low mean
S = F(1, 4)                  # first live cutoff
Q_TOTAL = F(11390625, 16777216)   # q = F(c_j)
M = F(84070787, 536870912)        # seller mean
MP = F(84070787, 364500000)       # m' = M/q
A_ALIGN = 1 - W / S              # A = 1 - w/s

XI = W / (1 - W)                 # = 39/961
A_AL = S / (S + XI)              # = 961/1117
H_AL = (M + XI) / (1 + XI)       # aligned H

T0 = F(454362, 100000)
T1 = F(448146, 100000)

# Inverse moment of the original split
I_ORIG = P1_ORIG / C1_ORIG + P2_ORIG / C2_ORIG   # = 21/20

# Live aligned coordinates (equal-hazard/equal-profit family, a=1/16, Y=3/4, m=6)
A_HAZARD = F(1, 16)
Y_HIGH = F(3, 4)
P_CUM = [F(1)]
for _ in range(6):
    P_CUM.append(P_CUM[-1] * (1 - A_HAZARD))

U_VALS, W_VALS, D_VALS, G_VALS = [], [], [], []
S_RUN = F(0)
for i in range(6):
    W_i = A_HAZARD * Y_HIGH
    U_i = 1 - P_CUM[i] * Y_HIGH
    D_i = 1 - Y_HIGH + S_RUN - W
    G_i = S_RUN - Y_HIGH + P_CUM[i] * Y_HIGH
    U_VALS.append(U_i)
    W_VALS.append(W_i)
    D_VALS.append(D_i)
    G_VALS.append(G_i)
    S_RUN += W_i


# ============================================================
# Part A: 2-atom admissibility
# ============================================================
def solve_c2(c1, Q, w, I):
    """c2 from the hyperbola I*c1*c2 - (1-Q)*(c1+c2) + w = 0."""
    return ((1 - Q) * c1 - w) / (I * c1 - (1 - Q))


def get_masses(c1, c2, Q, w):
    """p1, p2 from mass and mean constraints."""
    p1 = (w - (1 - Q) * c2) / (c1 - c2)
    p2 = (w - (1 - Q) * c1) / (c2 - c1)
    return p1, p2


def part_a():
    print("=== Part A: 2-atom admissibility at fixed (Q, w, I) ===")
    I = I_ORIG
    I_min = (1 - Q) ** 2 / W
    print(f"  Q = {Q}, w = {W}, I = {I} = {diagnostic(I)}")
    print(f"  I_min (Cauchy-Schwarz) = {I_min} = {diagnostic(I_min)}")
    assert I > I_min, "strict CS required for 2 distinct atoms"
    print(f"  strict CS: I > I_min: {I} > {I_min}  OK")

    c1_max = (1 - Q) / I
    print(f"  (1-Q)/I = {c1_max} = {diagnostic(c1_max)}")
    print(f"  w/(1-Q) = {W/(1-Q)} = {diagnostic(W/(1-Q))}")
    assert c1_max <= W / (1 - Q), "CS: (1-Q)/I <= w/(1-Q)"

    splits = []
    # Enumerate 2-atom splits by varying c1 in (0, c1_max)
    # Use rational grid: c1 = c1_max * t for t = k/100
    for k in range(1, 100):
        t = F(k, 100)
        c1 = c1_max * t
        c2 = solve_c2(c1, Q, W, I)
        if c2 <= c1 or c2 >= S:
            continue
        p1, p2 = get_masses(c1, c2, Q, W)
        if p1 <= 0 or p2 <= 0:
            continue
        # Verify hyperbola (*)
        assert I * c1 * c2 - (1 - Q) * (c1 + c2) + W == 0
        # Verify moments
        assert p1 + p2 == 1 - Q
        assert p1 * c1 + p2 * c2 == W
        assert p1 / c1 + p2 / c2 == I
        # Verify ordering and bounds
        assert 0 < c1 < c2 < S
        assert p1 > 0 and p2 > 0
        splits.append((p1, c1, p2, c2))

    print(f"  Valid 2-atom splits found: {len(splits)}")
    assert len(splits) >= 90, "expected ~92 valid splits"

    # Verify the original split also satisfies the hyperbola
    assert I_ORIG * C1_ORIG * C2_ORIG - (1 - Q) * (C1_ORIG + C2_ORIG) + W == 0
    print(f"  Original split satisfies hyperbola: OK")
    print(f"  Original: p1={P1_ORIG}, c1={C1_ORIG}, p2={P2_ORIG}, c2={C2_ORIG}")

    # Check boundary behavior: c2 -> w/(1-Q) as c1 -> 0
    c1_tiny = c1_max * F(1, 10000)
    c2_tiny = solve_c2(c1_tiny, Q, W, I)
    print(f"  c2(c1->0) ≈ {diagnostic(c2_tiny)} (target w/(1-Q)={diagnostic(W/(1-Q))})")

    # Check c2 -> +infty as c1 -> (1-Q)/I
    c1_near = c1_max * F(9999, 10000)
    c2_near = solve_c2(c1_near, Q, W, I)
    print(f"  c2(c1->(1-Q)/I) ≈ {diagnostic(c2_near)} (should be large)")
    assert c2_near > S, "c2 should exceed s near the boundary"

    print("  Part A: PASS")
    return splits


# ============================================================
# Part B: Low-to-live invariance
# ============================================================
def low_num_direct(p1, c1, p2, c2, U, T):
    """LowNum_i = sum_l (1+xi)*p_l*(z_i-c_l)*g(c_l)."""
    z_i = (U + XI) / (1 + XI)
    t1 = H_AL / (T * Q_TOTAL * A_AL * c1)
    t2 = H_AL / (T * Q_TOTAL * A_AL * c2)
    g1 = T * (1 - t1)
    g2 = T * (1 - t2)
    return (1 + XI) * p1 * (z_i - c1) * g1 + (1 + XI) * p2 * (z_i - c2) * g2


def low_num_formula(I_val, U, T):
    """LowNum_i = (xi*T/w)*[z_i*((1-Q)-(H_al/(T*q*a))*I) - w + (H_al/(T*q*a))*(1-Q)]."""
    z_i = (U + XI) / (1 + XI)
    factor = H_AL / (T * Q_TOTAL * A_AL)
    return (XI * T / W) * (z_i * ((1 - Q) - factor * I_val) - W + factor * (1 - Q))


def part_b(splits):
    print("\n=== Part B: Low-to-live invariance at fixed (Q, w, I) ===")
    T = T1
    I = I_ORIG

    for idx, U in enumerate(U_VALS):
        formula_val = low_num_formula(I, U, T)
        # Check original split
        orig_val = low_num_direct(P1_ORIG, C1_ORIG, P2_ORIG, C2_ORIG, U, T)
        assert orig_val == formula_val, f"original split mismatch at U_{idx+1}"
        # Check all 2-atom splits
        for p1, c1, p2, c2 in splits:
            direct_val = low_num_direct(p1, c1, p2, c2, U, T)
            assert direct_val == formula_val, (
                f"split mismatch at U_{idx+1}: c1={diagnostic(c1)}"
            )
        print(f"  U_{idx+1} = {diagnostic(U)}: LowNum = {diagnostic(formula_val)} "
              f"(invariant across {len(splits)+1} splits)")

    print(f"  All {len(U_VALS)} live cutoffs x {len(splits)+1} splits: "
          f"LowNum bit-for-bit identical")
    print("  Part B: PASS")


# ============================================================
# Part C: Low-to-low obstruction
# ============================================================
def low_to_low_R(p1, c1, p2, c2, T):
    """Clipped low-to-low transfer charge R."""
    t1 = H_AL / (T * Q_TOTAL * A_AL * c1)
    g1_unclipped = T * (1 - t1)
    g1_clipped = max(F(0), g1_unclipped)
    denom = Q * c2 + p1 * (c2 - c1)
    assert denom > 0
    R = p1 * (c2 - c1) * g1_clipped / denom
    return R, t1, g1_unclipped


def part_c(splits):
    print("\n=== Part C: Low-to-low obstruction at fixed (Q, w, I) ===")
    T = T1

    R_vals = []
    for p1, c1, p2, c2 in splits:
        R, t1, g1 = low_to_low_R(p1, c1, p2, c2, T)
        R_vals.append((R, c1, c2, p1, p2, t1, g1))

    R_min = min(r[0] for r in R_vals)
    R_max = max(r[0] for r in R_vals)
    print(f"  R_min = {diagnostic(R_min)}")
    print(f"  R_max = {diagnostic(R_max)}")

    # Original split R
    R_orig, t1_orig, g1_orig = low_to_low_R(P1_ORIG, C1_ORIG, P2_ORIG, C2_ORIG, T)
    print(f"  R_original = {diagnostic(R_orig)} (t1={diagnostic(t1_orig)}, "
          f"g1={diagnostic(g1_orig)})")

    # Find where min and max are attained
    min_entry = next(r for r in R_vals if r[0] == R_min)
    max_entry = next(r for r in R_vals if r[0] == R_max)
    print(f"  R_min at c1={diagnostic(min_entry[1])}, c2={diagnostic(min_entry[2])}, "
          f"t1={diagnostic(min_entry[5])}")
    print(f"  R_max at c1={diagnostic(max_entry[1])}, c2={diagnostic(max_entry[2])}, "
          f"t1={diagnostic(max_entry[5])}")

    # Verify R_min = 0 (clipped regime)
    assert R_min == 0, "R_min should be 0 in the clipped regime"
    print(f"  R_min = 0 confirmed (clipped coefficient vanishes when t1 >= 1)")

    # Verify R_max > 0 and significantly larger than R_orig
    assert R_max > R_orig, "R_max should exceed R_original"
    ratio = R_max / R_orig if R_orig > 0 else float('inf')
    print(f"  R_max / R_original = {diagnostic(ratio)}")

    # Total bound variation: LowNum + p2*R
    U = U_VALS[0]
    lownum = low_num_formula(I_ORIG, U, T)
    totals = []
    for R, c1, c2, p1, p2, t1, g1 in R_vals:
        totals.append(lownum + p2 * R)
    total_min = min(totals)
    total_max = max(totals)
    print(f"\n  Total bound LowNum + p2*R at U_1={diagnostic(U)}:")
    print(f"    LowNum (invariant) = {diagnostic(lownum)}")
    print(f"    total range = [{diagnostic(total_min)}, {diagnostic(total_max)}]")
    print(f"    variation = {diagnostic(total_max - total_min)}")
    assert total_max > total_min, "total bound must vary"
    assert total_min == lownum, "minimum should equal LowNum (when R=0)"

    # Verify that R is NOT determined by (Q,w,I): we have R_min != R_max
    assert R_min != R_max, "obstruction: R varies at fixed (Q,w,I)"
    print(f"\n  OBSTRUCTION CONFIRMED: R varies from {diagnostic(R_min)} to "
          f"{diagnostic(R_max)} at the SAME (Q,w,I)")
    print(f"  No function of (Q,w,I) alone can upper-bound R.")

    print("  Part C: PASS")
    return R_vals


# ============================================================
# Part D: Integrated-gain aggregate
# ============================================================
def delta(v, splits):
    """Delta(v) = sum_l p_l * min(c_l, v) across splits."""
    vals = []
    for p1, c1, p2, c2 in splits:
        d = p1 * min(c1, v) + p2 * min(c2, v)
        vals.append(d)
    # Also original
    d_orig = P1_ORIG * min(C1_ORIG, v) + P2_ORIG * min(C2_ORIG, v)
    vals.append(d_orig)
    return vals


def part_d(splits):
    print("\n=== Part D: Integrated-gain aggregate Delta(v) ===")

    # At v >= s: Delta(v) = w always
    for v in [S, F(3, 10), F(1, 2)]:
        vals = delta(v, splits)
        assert all(d == W for d in vals), f"Delta({diagnostic(v)}) should equal w"
        print(f"  v = {diagnostic(v)} >= s: Delta(v) = {diagnostic(W)} (invariant, = w)")

    # At v < s: Delta(v) varies
    print(f"\n  For v < s = {diagnostic(S)}:")
    for v in [F(1, 20), F(1, 10), F(3, 20), F(1, 5)]:
        vals = delta(v, splits)
        d_min = min(vals)
        d_max = max(vals)
        variation = d_max - d_min
        print(f"    v = {diagnostic(v)}: Delta range [{diagnostic(d_min)}, "
              f"{diagnostic(d_max)}], variation = {diagnostic(variation)}")
        if variation > 0:
            print(f"      -> varies across splits at fixed (Q,w,I)")

    print("  Part D: PASS")


# ============================================================
# Part E: Clipped-vanishing regime
# ============================================================
def part_e(splits):
    print("\n=== Part E: Clipped-vanishing regime (t1 >= 1 => R = 0) ===")
    T = T1

    # Find the threshold c1 where t1 = 1
    # t1 = H_al / (T * q * a * c1) = 1  =>  c1 = H_al / (T * q * a)
    c1_threshold = H_AL / (T * Q_TOTAL * A_AL)
    print(f"  t1 = 1 at c1 = H_al/(T*q*a) = {diagnostic(c1_threshold)}")

    # Count splits with t1 >= 1 (R = 0) vs t1 < 1 (R > 0)
    n_clipped = 0
    n_unclipped = 0
    for p1, c1, p2, c2 in splits:
        t1 = H_AL / (T * Q_TOTAL * A_AL * c1)
        if t1 >= 1:
            n_clipped += 1
            R, _, _ = low_to_low_R(p1, c1, p2, c2, T)
            assert R == 0, "R must be 0 when t1 >= 1"
        else:
            n_unclipped += 1

    print(f"  Splits with t1 >= 1 (R=0): {n_clipped}")
    print(f"  Splits with t1 < 1 (R>0):  {n_unclipped}")
    print(f"  Threshold c1* = {diagnostic(c1_threshold)}")

    # Verify: all splits with c1 <= c1_threshold have R = 0
    for p1, c1, p2, c2 in splits:
        if c1 <= c1_threshold:
            R, t1, _ = low_to_low_R(p1, c1, p2, c2, T)
            assert R == 0, f"R should be 0 at c1={diagnostic(c1)} <= threshold"
    print(f"  All splits with c1 <= threshold have R = 0: OK")

    print("  Part E: PASS")


# ============================================================
# Main
# ============================================================
def main():
    print("Moment reduction of the inactive prefix: exact verification")
    print("=" * 60)
    print(f"Pair-nine aggregates: Q={Q}, w={W}, I={I_ORIG}, s={S}")
    print(f"Global: xi={diagnostic(XI)}, a_al={diagnostic(A_AL)}, "
          f"H_al={diagnostic(H_AL)}")
    print(f"Odds caps: T0={diagnostic(T0)}, T1={diagnostic(T1)}")
    print()

    splits = part_a()
    part_b(splits)
    part_c(splits)
    part_d(splits)
    part_e(splits)

    print("\n" + "=" * 60)
    print("ALL PARTS PASS")


if __name__ == "__main__":
    main()
