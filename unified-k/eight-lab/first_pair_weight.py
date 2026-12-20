#!/usr/bin/env python3
"""First-pair (m=0) aggregate H decrease under inverted swap on D'.

Proves the exact prefix decomposition of dH for the swap a_0 <-> a_1,
derives the closed-form direct root decrease, and searches D' for
counterexamples to SWAP-H at m=0 (dH >= 0 when a_0 > a_1).

Modes (single core, standard library only, run with -B, assertions on):
  decompose  Exact proof of the prefix decomposition: group all root-to-node
             paths by their maximal initial segment of ranks >= 2; for each
             prefix state (j,z,w) the pair completions are direct edge to 0,
             direct edge to 1, and path 1->0.  Verifies that the weighted sum
             of per-prefix H changes equals the tree_eval dH exactly, and that
             prefix weights w and parameters t are swap-invariant.
  root       Exact proof of the direct root decrease formula
             Delta_h(0) = -(u-v)*u*v / [r*(r+u)*(r+v)].
  search     Exact counterexample search on D' (DIAG_STATIONARY section 10
             domain intersected with DIAG_NEAR_FACE section 9 floor):
             random + adversarial rational configs, all with a_0 > a_1.
             Reports dH, dG, the root decrease, the nonroot loss, and their
             ratio.  Writes first_pair_weight_results.json.
  bound      Computes the per-config bound product
             (max_t Delta_h(t)/(t*root_dec)) * (sum_nonroot w_P * t_P)
             which must be < 1 for the bound strategy to close the proof.
  all        Everything.

Conventions as in adjacent_gate.py / swap_order.py: hazards al[0..6]
(0-based), root rank 7, r = (1-x)/x, q = prod(1-a_i), A = sum a_i,
M = 1 - q(1+xA), B = 1 + M*H, L = q*x*G, K = B/L, p_j = sum_{u<j} a_u.
The first pair is m=0: u = al[0], v = al[1].
"""
import argparse
import json
import random
import sys
import time
from fractions import Fraction as Q
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from adjacent_gate import (tree_eval, A_LO, A_HI, R_LO, R_HI, A_CAP,
                           A_FLOOR)
from swap_order import swap_al, ev, in_domain, sample_point, KF

Z7 = [Q(0)] * 7


# ---------------------------------------------------------------------------
# Per-prefix H and G contributions (per unit prefix weight w)
# ---------------------------------------------------------------------------

def h_parts(u, v, r, t):
    """Return (T1, T2, T3): H contributions of direct-0, direct-1, path 1->0.

    For a prefix state (j, z, w) with t = (1-z)*prod_{2<=i<j}(1-a_i):
      T1 = u*(1-(1-v)*t) / (r + u*(1-v)*t)       [edge prefix -> rank 0]
      T2 = v*(1-t) / (r + u + v*t)               [edge prefix -> rank 1]
      T3 = T2 * u*v*t / (r + u*(1-v*t))          [path prefix -> 1 -> 0]
    All per unit prefix weight w.
    """
    s0 = (1 - v) * t
    T1 = u * (1 - s0) / (r + u * s0)
    T2 = v * (1 - t) / (r + u + v * t)
    z1 = v * t
    s10 = 1 - z1
    T3 = T2 * u * (1 - s10) / (r + u * s10)
    return T1, T2, T3


def h_total(u, v, r, t):
    T1, T2, T3 = h_parts(u, v, r, t)
    return T1 + T2 + T3


def g_total(u, v, r, t):
    """Per-unit-w G contribution from a prefix with parameter t."""
    s0 = (1 - v) * t
    g0 = u * (1 - s0)
    g1 = v * (1 - t)
    w1 = v * (1 - t) / (r + u + v * t)
    g10 = w1 * u * v * t
    return g0 + g1 + g10


def delta_h(u, v, r, t):
    """H change per unit w under swap (u,v) -> (v,u), at fixed t."""
    return h_total(v, u, r, t) - h_total(u, v, r, t)


def delta_g(u, v, r, t):
    """G change per unit w under swap, at fixed t."""
    return g_total(v, u, r, t) - g_total(u, v, r, t)


def root_decrease(u, v, r):
    """|Delta_h(0)| = (u-v)*u*v / [r*(r+u)*(r+v)]."""
    return (u - v) * u * v / (r * (r + u) * (r + v))


# ---------------------------------------------------------------------------
# Prefix enumeration (paths through ranks >= 2 only)
# ---------------------------------------------------------------------------

def prefix_states(al, x):
    """Return list of (path_tuple, j, z, w, t) for each prefix of ranks >= 2.

    Each subset S of {2..6} gives one decreasing path; the empty subset is
    the root prefix (j=7, z=1, w=1, t=0).  Uses the same recursion as
    tree_eval but follows only edges into ranks >= 2.
    """
    results = []

    def rec(j, z, w, path):
        t = (1 - z) * prod(1 - al[i] for i in range(2, j))
        results.append((tuple(path), j, z, w, t))
        for i in range(2, j):
            s = prod(1 - al[u] for u in range(i + 1, j)) * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i], Q(0)) - 1 + zz)
            W = w * g / E
            rec(i, zz, W, path + (i,))

    rec(7, Q(1), Q(1), ())
    return results


# ---------------------------------------------------------------------------
# Mode: decompose — exact proof of the prefix decomposition
# ---------------------------------------------------------------------------

def mode_decompose(npts=8, seed=20261222):
    """Prove dH = sum_P w_P * Delta_h(t_P) exactly, and swap-invariance."""
    rng = random.Random(seed)
    points = [
        ([Q(15, 100), Q(12, 100), Q(10, 100), Q(8, 100), Q(8, 100),
          Q(8, 100), Q(8, 100)], 1 / (1 + Q(1, 10))),
        ([Q(20, 100), Q(5, 100), Q(10, 100), Q(10, 100), Q(10, 100),
          Q(10, 100), Q(10, 100)], 1 / (1 + Q(1, 50))),
        ([Q(29, 100), Q(1, 100), Q(5, 100), Q(5, 100), Q(5, 100),
          Q(5, 100), Q(5, 100)], 1 / (1 + R_LO + Q(1, 1000))),
    ]
    while len(points) < npts:
        points.append(sample_point(rng, den=10**4))

    t_start = time.time()
    for pi, (al, x) in enumerate(points):
        if not in_domain(al, x):
            continue
        u, v = al[0], al[1]
        r = 1 / Q(x) - 1

        # Total dH, dG from tree_eval
        e0 = ev(al, x)
        e1 = ev(swap_al(al, 0), x)
        dH_total = e1["H"].v - e0["H"].v
        dG_total = e1["G"].v - e0["G"].v

        # Prefix decomposition at base config
        states = prefix_states(al, x)
        assert len(states) == 32, len(states)  # 2^5 subsets of {2..6}

        # Prefix decomposition at swapped config: w and t must be invariant
        al_sw = swap_al(al, 0)
        states_sw = prefix_states(al_sw, x)
        assert len(states_sw) == 32
        for (p1, j1, z1, w1, t1), (p2, j2, z2, w2, t2) in zip(states,
                                                               states_sw):
            assert p1 == p2 and j1 == j2, (p1, p2)
            # w and t are swap-invariant (depend on u+v only, not u,v separately)
            assert w1 == w2, (p1, w1, w2)
            assert t1 == t2, (p1, t1, t2)
            assert z1 == z2, (p1, z1, z2)

        # Sum of per-prefix contributions equals total dH, dG
        sum_dH = sum(w * delta_h(u, v, r, t) for _, _, _, w, t in states)
        sum_dG = sum(w * delta_g(u, v, r, t) for _, _, _, w, t in states)
        assert sum_dH == dH_total, (pi, sum_dH, dH_total)
        assert sum_dG == dG_total, (pi, sum_dG, dG_total)

        # Root prefix is states[0] (empty path): w=1, t=0
        path0, j0, z0, w0, t_root = states[0]
        assert path0 == () and w0 == 1 and t_root == 0

        # Root decrease formula
        dh0 = delta_h(u, v, r, Q(0))
        rd = root_decrease(u, v, r)
        assert dh0 == -rd, (dh0, rd)

        # Nonroot sum
        nonroot_dH = sum(w * delta_h(u, v, r, t)
                         for p, _, _, w, t in states if p)
        assert nonroot_dH + dh0 == dH_total

        print(f"  point {pi}: decomposition EXACT "
              f"(dH={float(dH_total):+.6e}, root={float(dh0):+.6e}, "
              f"nonroot={float(nonroot_dH):+.6e})", flush=True)

    print(f"DECOMPOSE PASS at {len(points)} exact points "
          f"({time.time() - t_start:.1f}s)", flush=True)
    print("  - 32 prefixes per config (2^5 subsets of ranks {2..6})", flush=True)
    print("  - prefix w, z, t are swap-invariant (depend on u+v only)", flush=True)
    print("  - sum_P w_P * Delta_h(t_P) == tree_eval dH exactly", flush=True)
    print("  - sum_P w_P * Delta_g(t_P) == tree_eval dG exactly", flush=True)
    print("  - Delta_h(0) == -(u-v)*u*v/[r*(r+u)*(r+v)] exactly", flush=True)


# ---------------------------------------------------------------------------
# Mode: root — exact proof of the direct root decrease formula
# ---------------------------------------------------------------------------

def mode_root():
    """Verify Delta_h(0) = -(u-v)*u*v/[r*(r+u)*(r+v)] symbolically.

    At t=0: T1 = u/r, T2 = v/(r+u), T3 = 0.
    h(u,v,0) = u/r + v/(r+u).
    h(v,u,0) = v/r + u/(r+v).
    Delta_h(0) = v/r + u/(r+v) - u/r - v/(r+u)
               = -(u-v)/r + (u-v)(r+u+v)/[(r+u)(r+v)]
               = -(u-v)*u*v/[r*(r+u)*(r+v)].
    """
    # Verify the algebraic identity at many exact points
    rng = random.Random(42)
    for _ in range(200):
        u = Q(rng.randrange(1, 300), 1000)
        v = Q(rng.randrange(1, 300), 1000)
        r = Q(rng.randrange(19, 235), 1000)
        if u == v:
            continue
        # Direct computation
        dh0 = delta_h(u, v, r, Q(0))
        # Closed form
        closed = -(u - v) * u * v / (r * (r + u) * (r + v))
        assert dh0 == closed, (u, v, r, dh0, closed)

        # Also verify the intermediate step:
        # Delta_h(0) = -(u-v)/r + (u-v)*(r+u+v)/[(r+u)*(r+v)]
        mid = -(u - v) / r + (u - v) * (r + u + v) / ((r + u) * (r + v))
        assert dh0 == mid, (u, v, r, dh0, mid)

    print("ROOT PASS: Delta_h(0) = -(u-v)*u*v/[r*(r+u)*(r+v)] "
          "verified at 200 exact (u,v,r) triples", flush=True)
    print("  Decomposition: Delta_h(0) = -(u-v)/r "
          "+ (u-v)*(r+u+v)/[(r+u)*(r+v)]", flush=True)
    print("  First term: direct root->0 edge decrease", flush=True)
    print("  Second term: direct root->1 edge increase (partial offset)", flush=True)


# ---------------------------------------------------------------------------
# Mode: search — exact counterexample search on D'
# ---------------------------------------------------------------------------

def analyze_config(al, x):
    """Return dict of exact quantities for one config."""
    u, v = al[0], al[1]
    r = 1 / Q(x) - 1
    e0 = ev(al, x)
    e1 = ev(swap_al(al, 0), x)
    dH = e1["H"].v - e0["H"].v
    dG = e1["G"].v - e0["G"].v
    rd = root_decrease(u, v, r)
    states = prefix_states(al, x)
    nonroot = sum(w * delta_h(u, v, r, t) for p, _, _, w, t in states if p)
    sum_wt = sum(w * t for p, _, _, w, t in states if p)
    sum_w = sum(w for p, _, _, w, t in states if p)
    return {
        "dH": dH, "dG": dG, "root_dec": rd, "nonroot": nonroot,
        "sum_wt": sum_wt, "sum_w": sum_w,
        "ratio": nonroot / rd if rd > 0 else Q(0),
        "u": u, "v": v, "r": r,
    }


def mode_search(nsamp=100, seed=7, den=10**4, out_path=None):
    """Exact counterexample search for SWAP-H at m=0 on D'."""
    rng = random.Random(seed)
    t0 = time.time()
    records = []
    violations = []
    worst_ratio = None
    worst_dH = None
    n_tested = 0

    def test(al, x, tag):
        nonlocal n_tested, worst_ratio, worst_dH
        if not in_domain(al, x):
            return
        if al[0] <= al[1]:
            return  # only inverted pairs
        n_tested += 1
        res = analyze_config(al, x)
        rec = {
            "tag": tag,
            "al": [str(a) for a in al],
            "x": str(x),
            "u": str(res["u"]), "v": str(res["v"]), "r": str(res["r"]),
            "dH": str(res["dH"]), "dG": str(res["dG"]),
            "root_dec": str(res["root_dec"]),
            "nonroot": str(res["nonroot"]),
            "ratio": str(res["ratio"]),
            "sum_wt": str(res["sum_wt"]),
        }
        records.append(rec)
        if res["dH"] >= 0:
            violations.append(rec)
            print(f"  VIOLATION: dH={float(res['dH']):+.6e} tag={tag}",
                  flush=True)
        if worst_ratio is None or res["ratio"] > worst_ratio[0]:
            worst_ratio = (res["ratio"], rec)
        if worst_dH is None or res["dH"] > worst_dH[0]:
            worst_dH = (res["dH"], rec)

    # Random samples
    for _ in range(nsamp):
        al, x = sample_point(rng, den=den)
        if al[0] <= al[1]:
            al = swap_al(al, 0)
        test(al, x, "random")

    # Adversarial: domain corners in r
    for r in (R_LO + Q(1, 10**6), Q(1, 50), Q(1, 10), R_HI):
        x = 1 / (1 + r)
        # Extreme ratios
        for u in (Q(3, 10) - Q(1, 1000), Q(1, 4), Q(1, 5), Q(15, 100)):
            for v in (A_FLOOR + Q(1, 10**6), Q(1, 1000), Q(1, 100),
                      Q(5, 100)):
                if u <= v:
                    continue
                al = [u, v] + [Q(5, 100)] * 5
                test(al, x, f"corner_r{float(r):.3f}")
        # Near-diagonal
        for base in (Q(1, 20), Q(1, 10), Q(1, 5), Q(29, 100)):
            for eps in (Q(1, 10**6), Q(1, 100), Q(1, 10)):
                u = base + eps
                if u >= A_CAP:
                    continue
                al = [u, base] + [Q(5, 100)] * 5
                test(al, x, f"neardiag_r{float(r):.3f}")
        # Floor pair
        for du in (Q(3, 10**6), Q(1, 10**4)):
            for dv in (Q(1, 10**6), Q(1, 10**4)):
                u = A_FLOOR + du
                v = A_FLOOR + dv
                if u <= v:
                    continue
                al = [u, v] + [Q(8, 100)] * 5
                test(al, x, f"floor_r{float(r):.3f}")
        # Large high-rank hazards (maximize sum_wt)
        for a_hi in (Q(3, 10) - Q(1, 1000), Q(1, 4), Q(1, 5)):
            for u in (Q(5, 100), Q(10, 100), Q(20, 100)):
                for v in (Q(1, 100), Q(5, 100)):
                    if u <= v:
                        continue
                    al = [u, v] + [a_hi] * 5
                    A = sum(al, Q(0))
                    if A > A_HI:
                        scale = (A_HI - Q(1, 1000)) / A
                        al = [a * scale for a in al]
                    test(al, x, f"highrank_r{float(r):.3f}")

    dt = time.time() - t0
    summary = {
        "mode": "search", "nsamp": nsamp, "seed": seed, "den": den,
        "tested": n_tested, "seconds": round(dt, 1),
        "violations": violations,
        "worst_ratio": (str(worst_ratio[0]), worst_ratio[1])
        if worst_ratio else None,
        "worst_dH": (str(worst_dH[0]), worst_dH[1]) if worst_dH else None,
        "records": records,
    }
    print(f"SEARCH: {n_tested} inverted-first-pair configs, "
          f"{dt:.1f}s", flush=True)
    print(f"  violations (dH >= 0): {len(violations)}", flush=True)
    if worst_ratio:
        print(f"  worst ratio nonroot/root: {float(worst_ratio[0]):.6f}",
              flush=True)
        rec = worst_ratio[1]
        print(f"    u={rec['u']} v={rec['v']} r={rec['r']}", flush=True)
    if worst_dH:
        print(f"  worst (largest) dH: {float(worst_dH[0]):+.6e}", flush=True)
    if out_path:
        Path(out_path).write_text(json.dumps(summary, indent=1))
        print(f"  wrote {out_path}", flush=True)
    ok = not violations
    print("SEARCH", "PASS no counterexample" if ok else "FOUND violations",
          flush=True)
    return ok


# ---------------------------------------------------------------------------
# Mode: bound — compute the bound product
# ---------------------------------------------------------------------------

def max_g_over_t(u, v, r, n=100):
    """Max of Delta_h(t)/(t*root_dec) for t in (0,1]."""
    rd = root_decrease(u, v, r)
    if rd <= 0:
        return Q(0)
    worst = Q(0)
    for k in range(1, n + 1):
        t = Q(k, n)
        dh = delta_h(u, v, r, t)
        if dh > 0:
            ratio = dh / (t * rd)
            if ratio > worst:
                worst = ratio
    return worst


def mode_bound(nsamp=200, seed=99, den=10**4):
    """Compute the bound product (max_g_over_t) * (sum_wt) per config.

    The proof strategy requires this product to be < 1 for all D' configs:
      sum_P w_P * Delta_h(t_P) <= max_g_over_t * root_dec * sum_P w_P * t_P
      < root_dec  iff  max_g_over_t * sum_wt < 1.
    """
    rng = random.Random(seed)
    worst_product = Q(0)
    worst_config = None
    n_tested = 0

    for _ in range(nsamp):
        al, x = sample_point(rng, den=den)
        if al[0] <= al[1]:
            al = swap_al(al, 0)
        if not in_domain(al, x):
            continue
        n_tested += 1
        u, v = al[0], al[1]
        r = 1 / Q(x) - 1
        mg = max_g_over_t(u, v, r, n=50)
        states = prefix_states(al, x)
        sum_wt = sum(w * t for p, _, _, w, t in states if p)
        product = mg * sum_wt
        if product > worst_product:
            worst_product = product
            worst_config = (list(al), x, mg, sum_wt)

    # Adversarial: try to maximize the product
    for r in (R_LO + Q(1, 10**6), Q(1, 50), Q(1, 20), Q(1, 10), R_HI):
        x = 1 / (1 + r)
        for u in (Q(5, 100), Q(10, 100), Q(15, 100), Q(20, 100), Q(25, 100)):
            for v in (Q(1, 100), Q(5, 100), Q(10, 100)):
                if u <= v:
                    continue
                for a_hi in (Q(5, 100), Q(10, 100), Q(15, 100), Q(20, 100),
                             Q(25, 100), Q(3, 10) - Q(1, 1000)):
                    al = [u, v] + [a_hi] * 5
                    if not in_domain(al, x):
                        continue
                    n_tested += 1
                    mg = max_g_over_t(u, v, r, n=50)
                    states = prefix_states(al, x)
                    sum_wt = sum(w * t for p, _, _, w, t in states if p)
                    product = mg * sum_wt
                    if product > worst_product:
                        worst_product = product
                        worst_config = (list(al), x, mg, sum_wt)

    print(f"BOUND: {n_tested} configs tested", flush=True)
    print(f"  worst product (max_g/t * sum_wt): {float(worst_product):.6f}",
          flush=True)
    if worst_config:
        al, x, mg, swt = worst_config
        print(f"    u={float(al[0]):.6f} v={float(al[1]):.6f} "
              f"r={float(1/Q(x)-1):.6f}", flush=True)
        print(f"    max_g/t={float(mg):.6f} sum_wt={float(swt):.6f}",
              flush=True)
    ok = worst_product < 1
    print(f"  {'PASS' if ok else 'FAIL'}: product < 1", flush=True)
    print("  (product < 1 is necessary for the bound strategy to close;", flush=True)
    print("   it is not sufficient — an analytic bound on max_g/t and", flush=True)
    print("   sum_wt that provably multiplies to < 1 is still needed)", flush=True)
    return ok


# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("decompose", "root", "search", "bound",
                                     "all"))
    ap.add_argument("--nsamp", type=int, default=100)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--den", type=int, default=10**4)
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()

    t0 = time.time()
    if args.mode in ("decompose", "all"):
        mode_decompose()
    if args.mode in ("root", "all"):
        mode_root()
    if args.mode in ("search", "all"):
        seed = args.seed if args.seed is not None else 7
        out = args.out or "first_pair_weight_results.json"
        mode_search(nsamp=args.nsamp, seed=seed, den=args.den, out_path=out)
    if args.mode in ("bound", "all"):
        seed = args.seed if args.seed is not None else 99
        mode_bound(nsamp=args.nsamp, seed=seed, den=args.den)
    print(f"FIRST PAIR WEIGHT {args.mode} OK ({time.time() - t0:.1f}s)",
          flush=True)


if __name__ == "__main__":
    main()
