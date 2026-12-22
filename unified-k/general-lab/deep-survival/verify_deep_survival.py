#!/usr/bin/env python3
"""Exact rational verification for the deep-survival note.

Question (startup-decay-valid README section 3, "Availability"): can
SECOND_LAYER's second-level score bound N be turned into an ADDITIONAL
survivor mass threshold (x1, W1) for the nested decay deduction at the
[30,32] seam, by dividing the score by a valid upper coefficient?

Verifies, in exact Fraction arithmetic:

1. LOCATION LEMMA on random discrete sellers.  With E(v)=sum_i f_i(v-c_i)_+
   (costs 0=c_0<c_1<...<c_m<1, masses f_i) and h in (0,c_1), the level map
   u(v)=E(v)/E(h) (activation level u(h)=1) satisfies
     u(v) >= v/h  for all v >= h,
   because E(v)/v = sum_i f_i max(0,1-c_i/v) is nondecreasing.  The bound is
   TIGHT: for v in [h,c_1] only the zero-cost group contributes, E(v)=f_0 v,
   so u(v)=v/h EXACTLY -- no positive level gap above 1 is possible for
   values in (h,c_1].  First-level occurrences (v>=c_1 by THREE_LIVE) get
   u >= c_1/h = 1+x, the existing certificate's location.

2. SCORE IS NOT MASS; the conversion is sound.  For second-level occurrence
   sets with weights w_i>0 and scores 0<=n_i<=B:
     N = sum w_i n_i <= B * W2   (W2 = sum w_i),
   so W2 >= N/B is a valid mass floor (directed: W2 >= floor(N_lo/B_hi)).
   But N itself is NOT a mass lower bound: a single occurrence with w=1,
   n=B>1 has N=B>W2=1 (deterministic counterexample), and random instances
   with scores above 1 violate "W2 >= N".

3. ZERO-LOCATION COLLAPSE.  On random discrete low measures with nested
   thresholds x1=0 < x0 and certified masses W2<=nu({u>=1}), W0<=nu({u>=1+x0}),
   the summation-by-parts form
     drop >= c(0)*(W2-B)_+ + (c(x0)-c(0))*(W0-B)_+
   with c(x)=Ybar(1)/Ybar(1+min(s,x))-1 equals the single-threshold form
   c(x0)*(W0-B)_+ EXACTLY (c(0)=0), never exceeds the true drop, and is
   independent of W2 (any W2, even invalid huge ones, changes nothing).

4. NAIVE DOUBLE COUNT when x1>0.  With 0<x1<x0 the naive nested sum
   sum_i c_i*(W_i-B)_+ exceeds the true drop on instances with deep mass,
   while the increment form never does (re-demonstration, extending
   startup-decay-valid verify_deduction.py Test 3 to the two-certificate
   setting this note considers).

Run: python3 -B verify_deep_survival.py
"""
from fractions import Fraction as F
import random

U = 10**9


# ------------------------------------------------------------ exact helpers
def make_seller(rng, m=None):
    """Random discrete seller: costs 0=c_0<...<c_m<1, masses f_i>0, sum=1."""
    if m is None:
        m = rng.randint(2, 6)
    cuts = sorted(F(rng.randint(1, 90), 100) for _ in range(m))
    cuts = [c for c in cuts if 0 < c < 1]
    # enforce strict increase
    strict = []
    for c in cuts:
        if not strict or c > strict[-1]:
            strict.append(c)
    cuts = [F(0)] + strict
    m = len(cuts) - 1
    raw = [F(rng.randint(1, 20), 10) for _ in range(m + 1)]
    tot = sum(raw)
    f = [r / tot for r in raw]
    return cuts, f


def E_of(cuts, f, v):
    """E(v) = sum_i f_i (v-c_i)_+ (exact)."""
    return sum(fi * max(F(0), v - ci) for ci, fi in zip(cuts, f))


def make_level_instance(rng, n_atoms, xs):
    """Random discrete low measure + nonincreasing rational Ybar surrogate.

    Same construction as startup-decay-valid verify_deduction.py.
    """
    s = F(rng.randint(1, 300), 100)              # s in (0,3]
    atoms = []
    for _ in range(n_atoms):
        u = F(1) + F(rng.randint(0, 300), 100)   # level in [1,4]
        m = F(rng.randint(1, 50), 10)            # mass in (0,5]
        atoms.append((u, m))
    pts = {F(1), F(1) + s}
    for x in xs:
        pts.add(F(1) + min(s, x))
        pts.add(F(1) + x)
    for u, _ in atoms:
        pts.add(u)
    pts = sorted(pts)
    yvals = {}
    cur = F(rng.randint(50, 200), 10)
    for p in pts:
        yvals[p] = cur
        cur = cur * F(rng.randint(80, 100), 100)  # nonincreasing
    return {"atoms": atoms, "Y": yvals, "s": s}


def K_of(inst, z, u):
    if u <= z:
        return F(0)
    return F(1) - inst["Y"][u] / inst["Y"][z]


def Z_of(inst, z):
    return sum(K_of(inst, z, u) * m for u, m in inst["atoms"])


def survival(inst, x):
    return sum(m for u, m in inst["atoms"] if u >= F(1) + x)


def drop_factor(inst, a):
    """Exact per-buyer drop factor at comparison level 1+a."""
    return inst["Y"][F(1)] / inst["Y"][F(1) + a] - F(1)


# ------------------------------------------------------------------- tests
def test_location_lemma(rng, trials=300):
    """u(v)=E(v)/E(h) >= v/h for v>=h; tight (equality) on [h,c_1]."""
    print("=== Test 1: location lemma u(v) >= v/h, tight below c_1 ===")
    checked = 0
    for _ in range(trials):
        cuts, f = make_seller(rng)
        c1 = cuts[1]
        h = c1 * F(rng.randint(5, 95), 100)       # h in (0,c_1)
        Eh = E_of(cuts, f, h)
        assert Eh > 0
        # grid of values in [h, 1]
        grid = sorted({h, c1, F(1)} |
                      {h + (F(1) - h) * F(i, 20) for i in range(21)} |
                      {c1 * F(i, 10) for i in range(1, 11) if c1 * F(i, 10) > h})
        grid = [v for v in grid if h <= v <= 1]
        prev_ratio = None
        for v in grid:
            Ev = E_of(cuts, f, v)
            u = Ev / Eh                            # level map
            # (b) u(v) >= v/h
            assert u >= v / h, f"location lemma failed at v={v}"
            # (a) E(v)/v nondecreasing
            ratio = Ev / v
            if prev_ratio is not None:
                assert ratio >= prev_ratio, "E(v)/v not nondecreasing"
            prev_ratio = ratio
            # (c) tightness on [h,c_1]: u(v) == v/h exactly
            if v <= c1:
                assert u == v / h, f"tightness failed at v={v}"
            # (e) u nondecreasing
            checked += 1
        # (d) first-level location: v >= c_1 => u >= c_1/h
        for v in grid:
            if v >= c1:
                assert E_of(cuts, f, v) / Eh >= c1 / h
    print(f"  {checked} grid points over {trials} random sellers:")
    print("  u(v) >= v/h held everywhere; E(v)/v nondecreasing;")
    print("  u(v) == v/h EXACTLY on [h,c_1] (tightness: no positive level")
    print("  gap above 1 for values in (h,c_1]); v>=c_1 => u >= c_1/h.")
    print("  RESULT: only x1=0 is locatable for values known only to exceed h. QED\n")


def test_score_not_mass(rng, trials=400):
    """N <= B*W2 (conversion sound); N itself is not a mass floor."""
    print("=== Test 2: score is not mass; W2 >= N/B is the valid conversion ===")
    B = F(5075, 1000)                              # 1+kappa, 98..109 cap
    # deterministic counterexample to "W2 >= N"
    w = [F(1)]
    n = [B]                                        # score at the ceiling
    N = sum(wi * ni for wi, ni in zip(w, n))
    W2 = sum(w)
    assert N > W2, "counterexample failed"
    print(f"  deterministic: one occurrence w=1, n=B={float(B)} => N={float(N)}")
    print(f"  > W2={float(W2)}: using N itself as a mass floor OVERCOUNTS.")
    violations = 0
    checked = 0
    for _ in range(trials):
        k = rng.randint(1, 6)
        ws = [F(rng.randint(1, 50), 10) for _ in range(k)]
        # scores in [0,B]; bias some above 1
        ns = [B * F(rng.randint(0, 100), 100) for _ in range(k)]
        N = sum(wi * ni for wi, ni in zip(ws, ns))
        W2 = sum(ws)
        # (a) conversion sound
        assert N <= B * W2, "conversion violated"
        # (b) directed floor: N_lo <= N, B_hi >= B => floor(N_lo/B_hi) <= W2
        N_lo = N * F(rng.randint(50, 100), 100)
        B_hi = B * F(rng.randint(100, 120), 100)
        fl = N_lo / B_hi                            # exact rational floor
        import math
        fl_floor = F(math.floor(fl))
        assert fl_floor <= W2, "directed conversion violated"
        # (c) "N is mass" claim W2 >= N:
        if N > W2:
            violations += 1
        checked += 1
    print(f"  {checked} random occurrence sets: N <= B*W2 held in all;")
    print(f"  directed floor(floor(N_lo/B_hi)) <= W2 held in all;")
    print(f"  the claim 'W2 >= N' was FALSE in {violations}/{checked} instances")
    print("  (scores above 1 make N exceed the mass).")
    assert violations > 0
    print("  RESULT: N is a score, not a mass; only N/B converts. QED\n")


def test_zero_location_collapse(rng, trials=600):
    """x1=0 certificate: nested form == single form exactly, W2-independent."""
    print("=== Test 3: zero-location certificate collapses the nested form ===")
    checked = 0
    for _ in range(trials):
        x0 = F(rng.randint(1, 300), 100)
        inst = make_level_instance(rng, n_atoms=rng.randint(2, 6), xs=[F(0), x0])
        s = inst["s"]
        Z0 = Z_of(inst, F(1))
        Zs = Z_of(inst, F(1) + s)
        D = Z0 - Zs                                 # true drop
        B = Z0 + F(rng.randint(0, 30), 10)          # certified B >= Z(0)
        W0 = survival(inst, x0) * F(rng.randint(50, 100), 100)
        c0 = drop_factor(inst, min(s, x0))
        c1 = drop_factor(inst, min(s, F(0)))       # = Y(1)/Y(1)-1 = 0 exactly
        assert c1 == 0
        if c0 <= 0:
            continue
        # single-threshold form (existing certificate only)
        single = c0 * max(F(0), W0 - B)
        # nested form with the zero-location certificate, any W2
        for W2 in [F(0), survival(inst, F(0)) * F(7, 10), F(10**6)]:
            nested = (c1 * max(F(0), W2 - B)
                      + (c0 - c1) * max(F(0), W0 - B))
            assert nested == single, "zero-location form != single form"
            assert D >= nested, "nested form exceeded true drop"
            assert Zs <= B - nested, "Z(s) bound violated"
        checked += 1
    print(f"  {checked} random instances: with x1=0 the nested form EQUALS the")
    print("  single-threshold form exactly (c(0)=0), for W2 in {0, 0.7*total,")
    print("  10^6}; never exceeded the true drop; Z(s) <= B - form held.")
    print("  RESULT: a zero-location certificate changes nothing, whatever its")
    print("  mass. QED\n")


def test_naive_double_count(rng, trials=600):
    """With 0<x1<x0 the naive nested sum overcounts; increments do not."""
    print("=== Test 4: naive nested sum double counts when x1>0 ===")
    naive_violations = 0
    sbp_checked = 0
    for t in range(trials):
        x1 = F(rng.randint(1, 150), 100)
        x0 = x1 + F(rng.randint(1, 150), 100)
        xs = [x1, x0]
        inst = make_level_instance(rng, n_atoms=rng.randint(2, 6), xs=xs)
        if t % 3 == 0:
            # force deep mass above x0
            inst["atoms"] += [(F(1) + x0 + F(rng.randint(0, 50), 100),
                               F(rng.randint(20, 50), 10)) for _ in range(3)]
            for u, _ in inst["atoms"]:
                if u not in inst["Y"]:
                    # extend Ybar nonincreasingly to the new point
                    pts = sorted(inst["Y"])
                    # find neighbors
                    lo = max((p for p in pts if p < u), default=None)
                    hi = min((p for p in pts if p > u), default=None)
                    if lo is not None and hi is not None:
                        inst["Y"][u] = inst["Y"][lo] * F(9, 10)
                    elif lo is not None:
                        inst["Y"][u] = inst["Y"][lo] * F(9, 10)
                    else:
                        inst["Y"][u] = inst["Y"][hi]
        s = inst["s"]
        Z0 = Z_of(inst, F(1))
        Zs = Z_of(inst, F(1) + s)
        D = Z0 - Zs
        B = Z0 + F(rng.randint(0, 30), 10)
        Ws = []
        prev = None
        for x in xs:
            w = survival(inst, x) * F(rng.randint(50, 100), 100)
            if prev is not None:
                w = min(w, prev)
            Ws.append(w)
            prev = w
        cs = [drop_factor(inst, min(s, x)) for x in xs]
        if any(c <= 0 for c in cs):
            continue
        # increment (summation-by-parts) certified form
        sbp = cs[0] * max(F(0), Ws[0] - B) + (cs[1] - cs[0]) * max(F(0), Ws[1] - B)
        assert D >= sbp, "increment form exceeded true drop"
        assert Zs <= B - sbp
        sbp_checked += 1
        naive = cs[0] * max(F(0), Ws[0] - B) + cs[1] * max(F(0), Ws[1] - B)
        if naive > D:
            naive_violations += 1
    print(f"  increment form held in all {sbp_checked} instances;")
    print(f"  naive sum c1*(W1-B)_+ + c0*(W0-B)_+ EXCEEDED the true drop in")
    print(f"  {naive_violations}/{trials} instances -- double count demonstrated")
    print("  when both locations are positive.")
    assert naive_violations > 0
    print("  RESULT: only the increment form is sound for two positive")
    print("  locations; at x1=0 it collapses to the single form (Test 3). QED\n")


def main():
    rng = random.Random(20261221)
    test_location_lemma(rng)
    test_score_not_mass(rng)
    test_zero_location_collapse(rng)
    test_naive_double_count(rng)
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
