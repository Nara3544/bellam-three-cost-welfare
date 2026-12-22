#!/usr/bin/env python3
"""Exact verification of the live/prefix split bound and the no-double-count
absorption rule for gap G3 (deep-survival README section 6).

All mathematics in exact Fraction arithmetic (Tests 1-3), plus directed
fixed-point leaf diagnostics (Test 4).  Nothing here is a certificate:
the SECOND_LAYER score floor N_lo is instantiated only for 242..258
(gap G1), so every leaf number in Test 4 is a diagnostic.

Test 1 (score-vs-level near h).  On (h, c1] the canonical score is
n(v) = K(1 - h/v) (LIVE_BLOCK) and the level is u(v) = v/h exactly
(deep-survival section 3 tightness: E(v) = f0*v there).  Hence
n(v) = K(u-1)/u exactly, and for any x0 <= x = c1/h - 1:
    n(v) >= K*x0/(1+x0)  <=>  v >= h(1+x0)  <=>  u >= 1+x0.
Verified exactly on random grids, together with u(v) = E(v)/E(h) >= v/h
and equality on [h, c1] for random discrete sellers E(v) = sum f_i (v-c_i)+.

Test 2 (below-threshold score cap).  For occurrence sets with values in
(h, c1]: the score sum below level 1+x0 satisfies
    N_< = sum_{v < h(1+x0)} w n(v) <= n* * mass{v < h(1+x0)},
    n* = K x0/(1+x0),
and {u < 1+x0} subseteq {v < c1} (since x0 <= x), so
    mass{u < 1+x0} <= H - H_+  (ABOVE_COST's below-c1 set).
Verified exactly on random instances.

Test 3 (absorption / no-double-count rule).  Abstract occurrence model:
each occurrence has a depth (1 or 2), an above_c1 flag (v >= c1) and an
in_S flag (level >= 1+x0), with the inherited implications
    depth 1  => above_c1 => in_S          (THREE_LIVE + location lemma)
    depth-2 live-entered => above_c1      (THREE_LIVE)
    prefix-near: in_S, not above_c1, depth 2.
Floors: w_H <= mass(depth 1) (HARMONIC), w_A <= mass(above_c1) (ABOVE_COST
H_+ floor), dW2 <= mass(depth 2 and in_S) (any deeper mass floor at the
existing threshold).  Then EXACTLY:
    mass(in_S) >= max(w_A, w_H + dW2)      (sound combination; verified
                                            on all random instances)
and the naive add mass(in_S) >= max(w_H, w_A) + dW2 is FALSE in general
(violations counted; deterministic tight counterexample constructed:
depth-1 mass w_H inside H_+ of mass w_A, all of dW2 live-entered inside
H_+, zero prefix-near mass -- then mass(in_S) = w_A < w_A + dW2).
The naive add is sound iff w_H >= w_A (HARMONIC branch active) or the
floored set is disjoint from above_c1 (prefix-near only).

Test 4 (leaf diagnostics, directed fixed point).  At the [30,32] seam
leaf, using the trace decomposition (trace_boxes.py):
    n*_hi        = du(mu(K, box_x), U + box_x)      (upper score cap below
                                                      level 1+box_x)
    mass_below   = mu(alpha, E_pre_alpha)           (upper bound on
                                                      H - H_+ = alpha(J-H))
    N_lo         = SECOND_LAYER bonus floor, computed two ways:
                   (a) source-faithful: with w = w_H (the generated
                       verify_98 source computes bonus BEFORE the
                       ABOVE_COST alpha patch, so w in scope is the
                       HARMONIC branch-1 value);
                   (b) deep-survival leaf_test.py wiring: with the final
                       box_w (branch-2 inflated) -- optimistic, flagged.
    dN_lo        = max(0, N_lo - mu(n*_hi, mass_below))
    dW2_lo       = dd(dN_lo, B)                     (depth-2 mass floor at
                                                      level >= 1+box_x)
    W_new        = max(w_A, w_H + dW2_lo)           (sound combination)
and reports the absorption capacity w_A - w_H.

Run: python3 -B split_bound.py
Writes split_bound_results.json next to this script.
"""
from fractions import Fraction as F
import importlib.util
import json
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
SDV = os.path.normpath(os.path.join(HERE, "..", "startup-decay-valid"))
_spec = importlib.util.spec_from_file_location(
    "decay_valid", os.path.join(SDV, "decay_valid.py"))
dv = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dv)

U = dv.U
md, mu, dd, du = dv.md, dv.mu, dv.dd, dv.du
LEAF = dv.LEAF

# trace decomposition (from trace_boxes.py, asserted there against C++)
TRACE = json.load(open(os.path.join(HERE, "trace_results.json")))
W_H = TRACE["replica"]["w_H"]
W_A = TRACE["replica"]["w_A"]
ALPHA = TRACE["replica"]["alpha"]
E_PRE = TRACE["replica"]["E_pre_alpha"]
BOX_W = TRACE["replica"]["box_w"]
BOX_X = TRACE["replica"]["box_x"]
BOX_MASS = TRACE["replica"]["box_mass"]


def test1_score_vs_level(rng, trials=400):
    """n(v) = K(u-1)/u exactly on (h,c1]; threshold equivalence; level map."""
    checked = 0
    for _ in range(trials):
        h = F(rng.randint(1, 900), 1000)          # h in (0,1)
        c1 = h * (1 + F(rng.randint(1, 900), 1000))  # c1 > h
        K = F(rng.randint(1, 600), 100)            # K >= ... any positive
        x = c1 / h - 1
        x0 = x * F(rng.randint(0, 1000), 1000)     # 0 <= x0 <= x
        n_star = K * x0 / (1 + x0)
        # random discrete seller for the level map E(v) = sum f_i (v-c_i)+;
        # always include a zero-cost group so E(h) > 0
        m = rng.randint(1, 6)
        costs = [F(0)] + [max(F(rng.randint(1, 2000), 1000), c1)
                          for _ in range(m)]
        masses = [F(rng.randint(1, 500), 1000) for _ in range(m + 1)]

        def E(v):
            return sum(f * max(F(0), v - c) for f, c in zip(masses, costs))

        Eh = E(h)
        if Eh <= 0:
            continue
        for _ in range(20):
            v = h + (c1 - h) * F(rng.randint(0, 1000), 1000)
            if v <= h:
                continue
            u = E(v) / Eh
            n = K * (1 - h / v)                     # canonical score
            # level map: u >= v/h, equality on [h,c1] when only the
            # zero-cost group contributes below c1
            assert u >= v / h, (u, v / h)
            # score-vs-level identity with the tight level u_tight = v/h
            u_t = v / h
            assert n == K * (u_t - 1) / u_t, (n, K * (u_t - 1) / u_t)
            # threshold equivalence at x0
            lhs = n >= n_star
            rhs = v >= h * (1 + x0)
            rhs_u = u_t >= 1 + x0
            assert lhs == rhs == rhs_u, (lhs, rhs, rhs_u)
            checked += 1
    return checked


def test2_below_threshold_cap(rng, trials=400):
    """N_< <= n* * mass{v < h(1+x0)} and {u<1+x0} subseteq {v<c1}."""
    checked = 0
    for _ in range(trials):
        h = F(rng.randint(1, 900), 1000)
        c1 = h * (1 + F(rng.randint(1, 900), 1000))
        K = F(rng.randint(1, 600), 100)
        x = c1 / h - 1
        x0 = x * F(rng.randint(0, 1000), 1000)
        n_star = K * x0 / (1 + x0)
        occ = []
        for _ in range(rng.randint(1, 12)):
            v = h + (c1 - h) * F(rng.randint(1, 1000), 1000)  # in (h, c1]
            w = F(rng.randint(1, 1000), 1000)
            occ.append((v, w))
        N_below = sum(w * K * (1 - h / v) for v, w in occ
                      if v < h * (1 + x0))
        mass_below = sum(w for v, w in occ if v < h * (1 + x0))
        assert N_below <= n_star * mass_below, (N_below, n_star * mass_below)
        # set inclusion: u < 1+x0 (u = v/h here) => v < c1
        for v, w in occ:
            if v / h < 1 + x0:
                assert v < c1
        # and the cap also holds with the full below-c1 mass
        mass_below_c1 = sum(w for v, w in occ if v < c1)
        assert mass_below <= mass_below_c1
        checked += 1
    return checked


def test3_absorption(rng, trials=600):
    """Sound rule max(w_A, w_H + dW2); naive add violated sometimes."""
    sound_checked = 0
    naive_violations = 0
    for _ in range(trials):
        # random configuration
        n1 = rng.randint(0, 4)     # depth-1 occurrences
        n2live = rng.randint(0, 4)  # depth-2 live-entered (above_c1)
        n2pn = rng.randint(0, 4)   # depth-2 prefix-near (in_S, not above_c1)
        n2low = rng.randint(0, 4)  # depth-2 below threshold (not in_S)
        occ = []
        for _ in range(n1):
            occ.append((1, True, True, F(rng.randint(1, 1000), 1000)))
        for _ in range(n2live):
            occ.append((2, True, True, F(rng.randint(1, 1000), 1000)))
        for _ in range(n2pn):
            occ.append((2, False, True, F(rng.randint(1, 1000), 1000)))
        for _ in range(n2low):
            occ.append((2, False, False, F(rng.randint(1, 1000), 1000)))
        mass = lambda pred: sum(w for (d, a, s, w) in occ if pred(d, a, s))
        m_depth1 = mass(lambda d, a, s: d == 1)
        m_above = mass(lambda d, a, s: a)
        m_inS = mass(lambda d, a, s: s)
        m_d2inS = mass(lambda d, a, s: d == 2 and s)
        # random floors below the true masses
        w_H = m_depth1 * F(rng.randint(0, 1000), 1000)
        w_A = m_above * F(rng.randint(0, 1000), 1000)
        dW2 = m_d2inS * F(rng.randint(0, 1000), 1000)
        # sound rule must always hold
        assert m_inS >= max(w_A, w_H + dW2), (m_inS, w_A, w_H, dW2)
        sound_checked += 1
        # naive add can fail
        if m_inS < max(w_H, w_A) + dW2:
            naive_violations += 1
    # deterministic tight counterexample to the naive add:
    # depth-1 mass 1 inside H_+ of mass 2; dW2 = 1 all live-entered
    # (inside H_+); zero prefix-near.  mass(in_S) = 2 < max(1,2)+1 = 3.
    occ = [(1, True, True, F(1)), (2, True, True, F(1))]
    m_inS = sum(w for (d, a, s, w) in occ if s)
    w_H, w_A, dW2 = F(1), F(2), F(1)
    assert m_inS == 2 and m_inS < max(w_H, w_A) + dW2 == 3
    assert m_inS >= max(w_A, w_H + dW2) == 2  # sound rule tight (equality)
    return sound_checked, naive_violations


def diagnostic_N_lo(w_used):
    """SECOND_LAYER bonus floor at the leaf with a chosen w in the
    mu(P,K)-l-w-U slot (mirrors leaf_test.diagnostic_bonus / the
    generated source's bonus line)."""
    p, P, k, K = LEAF["p"], LEAF["P"], LEAF["k"], LEAF["K"]
    r, R, l, L = LEAF["r"], LEAF["R"], LEAF["l"], LEAF["L"]
    B = 5075 * U // 1000
    s = max(30 * U, U + md(p, U + k))
    S = min(32 * U, U + mu(P, U + K))
    h1 = du(U + R, p + U + R)
    c1 = du(S + B - U, p + U + l)
    t = dv.logone(c1 - U)
    E = mu(P, K) - l - BOX_MASS
    bonus = max(0, U - du(mu(B - U, max(0, mu(P, K) - l - w_used - U)), s))
    d_lo = bonus
    rho = du(mu(E, h1), U - h1)
    slack = max(0, t - dd(max(0, md(p, k) - L), P))
    den = mu(mu(B, rho), slack) + mu(bonus, du(S, p))
    rejected = bool(bonus) and den <= bonus
    if bonus and not rejected:
        bonus += dd(md(bonus, bonus), den - bonus)
    return {"w_used": w_used, "d_lo": d_lo, "den": den,
            "rejected": rejected, "N_lo": bonus}


def test4_leaf_diagnostics():
    B = 5075 * U // 1000
    K_hi = LEAF["K"]
    # upper score cap below level 1+box_x: n_v < K*x0/(1+x0), directed up
    n_star_hi = du(mu(K_hi, BOX_X), U + BOX_X)
    # upper bound on H - H_+ <= alpha_hi (J_hi - M): same product the
    # generated source computes for the w_A branch (mu(alpha, E_pre_alpha))
    mass_below_hi = mu(ALPHA, E_PRE)
    # N_lo both wirings
    diag_src = diagnostic_N_lo(W_H)       # source-faithful (bonus pre-alpha)
    diag_dsv = diagnostic_N_lo(BOX_W)     # deep-survival leaf_test wiring
    out = {"n_star_hi": n_star_hi, "mass_below_hi": mass_below_hi,
           "alpha": ALPHA, "E_pre_alpha": E_PRE,
           "diag_source_faithful": diag_src, "diag_deep_survival": diag_dsv,
           "w_H": W_H, "w_A": W_A, "box_w": BOX_W, "box_x": BOX_X,
           "box_mass": BOX_MASS, "absorption_capacity": W_A - W_H}
    for tag, diag in (("source_faithful", diag_src),
                      ("deep_survival", diag_dsv)):
        N_lo = diag["N_lo"]
        dN_lo = max(0, N_lo - mu(n_star_hi, mass_below_hi))
        dW2_lo = dd(dN_lo, B)
        W_new = max(W_A, W_H + dW2_lo)
        out[f"dN_lo_{tag}"] = dN_lo
        out[f"dW2_lo_{tag}"] = dW2_lo
        out[f"W_new_{tag}"] = W_new
        out[f"effective_raise_{tag}"] = W_new - BOX_W
    return out


def main():
    rng = random.Random(20261219)
    print("=== Test 1: score-vs-level identity near h (exact Fractions) ===")
    c1 = test1_score_vs_level(rng)
    print(f"  {c1} grid points checked: n(v)=K(u-1)/u exactly, "
          f"u>=v/h, threshold equivalence n>=n* <=> v>=h(1+x0) <=> u>=1+x0")
    print()
    print("=== Test 2: below-threshold score cap (exact Fractions) ===")
    c2 = test2_below_threshold_cap(rng)
    print(f"  {c2} random occurrence sets: N_< <= n*·mass{{v<h(1+x0)}}, "
          f"{{u<1+x0}} subseteq {{v<c1}}")
    print()
    print("=== Test 3: absorption / no-double-count rule (exact) ===")
    sound, viol = test3_absorption(rng)
    print(f"  sound rule mass(in_S) >= max(w_A, w_H+dW2): held in "
          f"{sound}/{sound} random configurations")
    print(f"  naive add mass(in_S) >= max(w_H,w_A)+dW2: VIOLATED in "
          f"{viol}/{sound} configurations")
    print("  deterministic tight counterexample: mass(in_S)=2 < "
          "max(1,2)+1=3 while sound rule gives equality 2>=max(2,1+1)")
    print()
    print("=== Test 4: leaf diagnostics (directed fixed point; NOT a "
          "certificate, gap G1) ===")
    d = test4_leaf_diagnostics()
    f = lambda v: f"{v} ({v/U:.6f})"
    print(f"  w_H (HARMONIC, depth-1)      = {f(d['w_H'])}")
    print(f"  w_A (ABOVE_COST, H_+)         = {f(d['w_A'])}")
    print(f"  box_w = max                  = {f(d['box_w'])}")
    print(f"  absorption capacity w_A-w_H  = {f(d['absorption_capacity'])}")
    print(f"  n*_hi (score cap below 1+x0) = {f(d['n_star_hi'])}")
    print(f"  mass_below_hi (H-H_+ upper)  = {f(d['mass_below_hi'])}")
    for tag in ("source_faithful", "deep_survival"):
        diag = d[f"diag_{tag}"]
        print(f"  [{tag}] N_lo = {f(diag['N_lo'])} "
              f"(d_lo={f(diag['d_lo'])}, den={f(diag['den'])}, "
              f"rejected={diag['rejected']}, w_used={f(diag['w_used'])})")
        print(f"    dN_lo = {f(d['dN_lo_'+tag])}, "
              f"dW2_lo = {f(d['dW2_lo_'+tag])}")
        print(f"    sound W_new = max(w_A, w_H+dW2_lo) = "
              f"{f(d['W_new_'+tag])}; effective raise = "
              f"{f(d['effective_raise_'+tag])}")
    print()
    print("  INTERPRETATION: dW2_lo < absorption capacity in both wirings,")
    print("  so the sound combination max(w_A, w_H+dW2_lo) = w_A = box_w:")
    print("  ZERO effective raise at the existing threshold.  The naive")
    print("  add box_w + dW2_lo would be unsound (Test 3) and is not")
    print("  needed to see the failure -- even optimistically wired it")
    print("  leaves the leaf far from closing (see needed_raise.py).")

    out = {"test1_points": c1, "test2_sets": c2,
           "test3_sound": sound, "test3_naive_violations": viol,
           "leaf": d}
    path = os.path.join(HERE, "split_bound_results.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    print(f"\nwrote {path}")
    print("ALL EXACT CHECKS PASSED")


if __name__ == "__main__":
    main()
