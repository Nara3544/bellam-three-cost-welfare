#!/usr/bin/env python3
"""Exact rational verification of the valid later-level decay deduction.

Verifies, in exact Fraction arithmetic:

1. INVALIDITY of the full-mass exponential subtraction (startup-jumps
   README section 2): a low-buyer atom at level u=1 has K(1,u)=K(1+s,u)=0
   (zero extension), so it contributes no decay, yet the full-mass formula
   subtracts (exp(s/p)-1)*mass from the bound.  Deterministic counterexample
   plus random-instance violation counts.

2. VALIDITY of the corrected single-threshold deduction (startup-jumps
   README last section / WINDOW.md):
       Z(s) <= B - c*max(0, W - B),
   on random discrete low measures with a nonincreasing positive rational
   surrogate for the projected curve Ybar, where
     - Z(s) = integral of K(1+s,u) dnu(u), kernel extended by zero at u<=1+s,
     - B >= Z(0) is any certified upper bound,
     - W <= nu({u >= 1+x0}) is a certified later-level mass,
     - c <= Ybar(1)/Ybar(1+a)-1 with a = min(s,x0) is any lower bound on the
       exact per-buyer drop factor on the eligible set.

3. NO DOUBLE COUNT for the multi-threshold nested extension.  With nested
   thresholds x0<...<xm and certified masses W_i <= nu({u>=1+x_i}), the
   summation-by-parts form
       drop >= c_0*(W_0-B)_+ + sum_{i>=1} (c_i-c_{i-1})*(W_i-B)_+
   never exceeds the true drop, while the naive nested sum
       sum_i c_i*(W_i-B)_+
   does exceed it on instances with mass at deep levels (double count
   demonstrated, not just asserted).

4. Directed-rounding soundness of the fixed-point primitives used by
   decay_valid.py: dd/md floor, mu/du ceil, and el(y) <= the exact degree-16
   Taylor sum of exp(y) (Fraction ground truth), so el(y)-U <= exp(y)-1.
   The step "Taylor sum <= exp(y)" is calculus (nonnegative remainder for
   y>=0) and is checked numerically against math.exp as a sanity check only.

Run: python3 -B verify_deduction.py
"""
from fractions import Fraction as F
from math import exp as real_exp
import random

U = 10**9

# ---------------------------------------------------------------- fixed point
def md(x, y):
    return x * y // U                      # floor(x*y/U)

def mu(x, y):
    return (x * y + U - 1) // U            # ceil(x*y/U)

def dd(x, y):
    return x * U // y                      # floor(x*U/y)

def du(x, y):
    return (x * U + y - 1) // y            # ceil(x*U/y)

def el(x):
    """Lower bound on exp(x) via nonnegative Taylor terms (inherited)."""
    assert 0 <= x <= 2 * U
    v = U
    for j in range(16, 0, -1):
        v = U + md(x, v) // j
    return v

def phi(x):
    """Upper bound on (exp(x)-1)/x (inherited; valid for 0<=x<=2)."""
    assert 0 <= x <= 2 * U
    v = 2 * U
    for j in range(16, 1, -1):
        v = U + (mu(x, v) + j - 1) // j
    return v

# ------------------------------------------------------------- exact helpers
def taylor16(y):
    """Exact degree-16 Taylor sum of exp at rational y (Fraction)."""
    y = F(y)
    total = F(1)
    term = F(1)
    for j in range(1, 17):
        term *= y / j
        total += term
    return total


def make_instance(rng, n_atoms, n_thresholds, with_deep_mass=False):
    """Random discrete low measure + nonincreasing rational Ybar surrogate.

    Returns dict with atoms [(u, m)], Ybar values on all needed points,
    thresholds xs, certified masses Ws, bound B, and s.
    """
    # comparison levels and atom levels, all rational in [1, 4]
    s = F(rng.randint(1, 300), 100)              # s in (0,3]
    xs = sorted(F(rng.randint(1, 300), 100) for _ in range(n_thresholds))
    xs = [x for x in xs if x > 0]
    if not xs:
        xs = [F(1, 10)]
    atoms = []
    for _ in range(n_atoms):
        u = F(1) + F(rng.randint(0, 300), 100)   # level in [1,4]
        m = F(rng.randint(1, 50), 10)            # mass in (0,5]
        atoms.append((u, m))
    if with_deep_mass:
        # force substantial mass above the deepest threshold
        deepest = xs[-1]
        for _ in range(3):
            atoms.append((F(1) + deepest + F(rng.randint(0, 50), 100),
                         F(rng.randint(20, 50), 10)))
    # all points where Ybar is needed
    pts = {F(1), F(1) + s}
    for x in xs:
        pts.add(F(1) + min(s, x))
        pts.add(F(1) + x)
    for u, _ in atoms:
        pts.add(u)
    pts = sorted(pts)
    # nonincreasing positive rational Ybar on pts
    yvals = {}
    cur = F(rng.randint(50, 200), 10)            # Ybar(1) in [5,20]
    prev = None
    for p in pts:
        if prev is None:
            yvals[p] = cur
        else:
            # nonincreasing: multiply by a rational factor in (0,1]
            fac = F(rng.randint(80, 100), 100)
            cur = cur * fac
            yvals[p] = cur
        prev = p
    return {"atoms": atoms, "Y": yvals, "xs": xs, "s": s}


def K_of(inst, z, u):
    """Projected kernel with zero extension at u<=z (exact Fraction)."""
    if u <= z:
        return F(0)
    return F(1) - inst["Y"][u] / inst["Y"][z]


def Z_of(inst, z):
    return sum(K_of(inst, z, u) * m for u, m in inst["atoms"])


def survival(inst, x):
    """nu({u >= 1+x})."""
    return sum(m for u, m in inst["atoms"] if u >= F(1) + x)


def drop_factor(inst, a):
    """Exact per-buyer drop factor at comparison level 1+a: Y(1)/Y(1+a)-1."""
    return inst["Y"][F(1)] / inst["Y"][F(1) + a] - F(1)


# ------------------------------------------------------------------- tests
def test_invalid_full_mass(rng, trials=400):
    """Full-mass subtraction Z(s) <= B - c*(b_total-B)_+ is invalid."""
    print("=== Test 1: full-mass exponential subtraction is INVALID ===")
    # Deterministic counterexample: single atom at level u=1.
    # K(1,1)=K(1+s,1)=0 (zero extension), so Z(0)=Z(s)=0, B=0 is valid,
    # but the full-mass formula claims Z(s) <= -c*b < 0 for any c>0, b>0.
    for b in [F(1), F(6, 5), F(2)]:
        for c in [F(1, 100), F(1, 10)]:
            claimed = F(0) - c * b          # B=0, (b-B)_+ = b
            actual = F(0)                   # Z(s) = 0
            assert actual > claimed, "counterexample failed to violate"
    print("  deterministic atom-at-u=1 counterexample: VIOLATED for all")
    print("  (b,c) in {1,6/5,2} x {1/100,1/10}: claim Z(s)<=-c*b<0, actual 0.")

    violations = 0
    for _ in range(trials):
        inst = make_instance(rng, n_atoms=rng.randint(1, 6), n_thresholds=1)
        s = inst["s"]
        Z0 = Z_of(inst, F(1))
        Zs = Z_of(inst, F(1) + s)
        B = Z0 + F(rng.randint(0, 30), 10)          # valid upper bound
        b_tot = sum(m for _, m in inst["atoms"])     # TOTAL low mass
        c = drop_factor(inst, s)                     # exact factor at 1+s
        if c <= 0:
            continue
        claimed = B - c * max(F(0), b_tot - B)       # full-mass claim
        if Zs > claimed:
            violations += 1
    print(f"  random instances: full-mass claim violated in "
          f"{violations}/{trials} trials (expected >0: mass below 1+s")
    print(f"  contributes no decay but is subtracted).")
    assert violations > 0
    print("  RESULT: full-mass subtraction is unsound. QED\n")
    return violations


def test_valid_single_threshold(rng, trials=600):
    """Corrected deduction Z(s) <= B - c*(W-B)_+ holds exactly."""
    print("=== Test 2: valid single-threshold deduction (README last section) ===")
    checked = 0
    for _ in range(trials):
        inst = make_instance(rng, n_atoms=rng.randint(1, 6), n_thresholds=1)
        s = inst["s"]
        x0 = inst["xs"][0]
        a = min(s, x0)
        c = drop_factor(inst, a)                     # exact factor at 1+a
        if c <= 0:
            continue
        Z0 = Z_of(inst, F(1))
        Zs = Z_of(inst, F(1) + s)
        S_x0 = survival(inst, x0)
        W = S_x0 * F(rng.randint(50, 100), 100)      # certified: W <= S(x0)
        B = Z0 + F(rng.randint(0, 30), 10)           # certified: B >= Z(0)
        # per-atom check of the pointwise drop bound on the eligible set
        for u, m in inst["atoms"]:
            if u >= F(1) + a:
                d = K_of(inst, F(1), u) - K_of(inst, F(1) + s, u)
                assert d >= c * (F(1) - K_of(inst, F(1), u)), "pointwise fail"
            else:
                d = K_of(inst, F(1), u) - K_of(inst, F(1) + s, u)
                assert d >= 0, "nonneg drop fail"
        # the deduction, certified form
        bound = B - c * max(F(0), W - B)
        assert Zs <= bound, f"deduction violated: Zs={Zs} bound={bound}"
        # stronger per-instance form with actual Z(0)
        bound2 = Z0 - c * max(F(0), W - Z0)
        assert Zs <= bound2, "per-instance form violated"
        checked += 1
    print(f"  {checked} random instances: Z(s) <= B - c*(W-B)_+ held in all;")
    print(f"  pointwise drop bound on {{u>=1+a}} and nonneg drop off it held in all.")
    print("  RESULT: single-threshold deduction verified exactly. QED\n")


def test_multi_threshold_no_double_count(rng, trials=600):
    """Summation-by-parts nested form never overcounts; naive form does."""
    print("=== Test 3: multi-threshold nested deduction, no double count ===")
    naive_violations = 0
    sbp_checked = 0
    for t in range(trials):
        m = rng.randint(2, 4)
        inst = make_instance(rng, n_atoms=rng.randint(2, 6), n_thresholds=m,
                             with_deep_mass=(t % 3 == 0))
        s = inst["s"]
        xs = inst["xs"]
        Z0 = Z_of(inst, F(1))
        Zs = Z_of(inst, F(1) + s)
        D = Z0 - Zs                                   # true total drop
        B = Z0 + F(rng.randint(0, 30), 10)
        # certified masses, kept nonincreasing (nested sets)
        Ws = []
        prev = None
        for x in xs:
            Sx = survival(inst, x)
            w = Sx * F(rng.randint(50, 100), 100)
            if prev is not None:
                w = min(w, prev)
            Ws.append(w)
            prev = w
        cs = [drop_factor(inst, min(s, x)) for x in xs]
        if any(c <= 0 for c in cs):
            continue
        # per-band pointwise check + true J_i
        Js = []
        for i, x in enumerate(xs):
            a = min(s, x)
            lo = F(1) + x
            hi = F(1) + xs[i + 1] if i + 1 < len(xs) else None
            J = F(0)
            for u, mass in inst["atoms"]:
                in_band = (u >= lo) and (hi is None or u < hi)
                if in_band:
                    d = K_of(inst, F(1), u) - K_of(inst, F(1) + s, u)
                    assert d >= cs[i] * (F(1) - K_of(inst, F(1), u)), \
                        "band pointwise fail"
                    J += (F(1) - K_of(inst, F(1), u)) * mass
            Js.append(J)
        # (a) exact summation-by-parts identity bound with true J_i
        sbp_true = cs[0] * Js[0] + sum(
            (cs[i] - cs[i - 1]) * Js[i] for i in range(1, len(xs)))
        assert D >= sbp_true, "summation-by-parts (true J) exceeded drop"
        # (b) certified form with (W_i - B)_+
        sbp_cert = cs[0] * max(F(0), Ws[0] - B) + sum(
            (cs[i] - cs[i - 1]) * max(F(0), Ws[i] - B)
            for i in range(1, len(xs)))
        assert D >= sbp_cert, "certified summation-by-parts exceeded drop"
        assert Zs <= B - sbp_cert, "Z(s) bound violated"
        sbp_checked += 1
        # (c) naive nested sum: expected to overcount sometimes
        naive = sum(cs[i] * max(F(0), Ws[i] - B) for i in range(len(xs)))
        if naive > D:
            naive_violations += 1
    print(f"  summation-by-parts form (true J_i and certified (W_i-B)_+):")
    print(f"    held in all {sbp_checked} instances; Z(s) <= B - form held in all.")
    print(f"  naive nested sum sum_i c_i*(W_i-B)_+ EXCEEDED the true drop in")
    print(f"    {naive_violations}/{trials} instances -- double count demonstrated.")
    assert naive_violations > 0, "expected naive form to overcount somewhere"
    print("  RESULT: nested form is sound; naive nested sum double counts. QED\n")


def test_directed_rounding(rng, trials=300):
    """Fixed-point primitives round in the required directions; el <= Taylor."""
    print("=== Test 4: directed-rounding soundness of fixed-point primitives ===")
    for _ in range(trials):
        x = rng.randint(0, 10**12)
        y = rng.randint(1, 10**12)
        assert dd(x, y) <= F(x * U, y) < dd(x, y) + 1
        assert du(x, y) - 1 < F(x * U, y) <= du(x, y)
        assert md(x, y) <= F(x * y, U) < md(x, y) + 1
        assert mu(x, y) - 1 < F(x * y, U) <= mu(x, y)
    print(f"  dd/md floor and du/mu ceil directions verified on {trials} pairs.")
    worst = None
    for i in range(0, 2001):
        y = i * U // 1000          # y in [0, 2U]
        t = taylor16(F(y, U))
        e = el(y)
        assert F(e, U) <= t, f"el({y}) exceeds exact Taylor sum"
        # sanity (not proof): el-U <= exp(y)-1 <= y*phi(y)
        assert F(e, U) - 1 <= F(real_exp(y / U)) - 1 + F(1, 10**12)
        up = mu(y, phi(y))
        assert F(up, U) >= F(real_exp(y / U)) - 1 - F(1, 10**12), \
            f"phi upper bound below exp(y)-1 at y={y}"
        gap = t - F(e, U)
        if worst is None or gap > worst:
            worst = gap
    print("  el(y) <= exact degree-16 Taylor sum of exp(y) on 2001-point grid")
    print("  over [0,2]; el(y)-U <= exp(y)-1 <= mu(y,phi(y)) confirmed")
    print("  numerically against math.exp (sanity; Taylor<=exp is calculus).")
    print(f"  worst (Taylor - el) gap on grid: {float(worst):.3e} (rounding loss).")
    print("  RESULT: directed primitives sound. QED\n")


def main():
    rng = random.Random(20261219)
    test_invalid_full_mass(rng)
    test_valid_single_threshold(rng)
    test_multi_threshold_no_double_count(rng)
    test_directed_rounding(rng)
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
