#!/usr/bin/env python3
"""Finite adjacent-swap attack on ADJACENT_GATE C1 (eight-lab).

Instead of the infinitesimal gate residual Theta_m (derivatives), this
script tests the FINITE swap sigma_m: exchange a_m <-> a_{m+1}.  The swap
keeps q = prod(1-a_i) and A = sum a_i (hence M = 1-q(1+xA) and x) exactly
fixed; with the other five hazards frozen, {q, A fixed} is a two-point
level set in the (a_m, a_{m+1}) plane, so the swap is the unique
nontrivial finite move of the pair.  Claims under test on D' (the
DIAG_STATIONARY section-10 domain intersected with the DIAG_NEAR_FACE
section-9 floor), all in exact Fraction arithmetic:

  SWAP   a_m > a_{m+1}  ==>  K(sigma_m C) < K(C)   with K = B/L (own odds),
         i.e. B/L (equivalently F = B/(B+L) = K/(1+K)) strictly decreases
         when an inverted neighboring pair is swapped into order.
  SWAP-G a_m > a_{m+1}  ==>  G(sigma_m C) > G(C).
  SWAP-H a_m > a_{m+1}  ==>  H(sigma_m C) < H(C).

Exact reduction (proved in SWAP_ORDER.md, verified here): with q, x, M
fixed by the swap and dG = G'-G, dH = H'-H,

  dK = K' - K = (M*G*dH - B*dG) / (q*x*G*G'),

so given M, B, q, x, G, G' > 0 (M > 0 on D' by an exact AM-GM bound,
checked in `structure`), SWAP follows from SWAP-G + SWAP-H.  If SWAP holds
on D', any minimizer of F over D' has no inverted adjacent pair (one swap
would strictly decrease F), and bubble-sort induction on the inversion
count makes the weakly increasing ordering the unique minimizer over each
permutation orbit -- the ordering consequence of C1 by finite moves.

Modes (single core, standard library only, run with -B, assertions on):
  structure  Exact finite-swap structure theorem: q/A/M invariance, prefix
             sums (only p_{m+1} moves, by a_{m+1}-a_m), node classification
             (the 31 nodes with S ∩ {m,m+1} = {} are exactly fixed; only
             the 96 local nodes can move -- jump nodes included, unlike the
             infinitesimal case), the exact dK identity, the M > 0 AM-GM
             bound, sign assertions, per-node dW/dWcal sign tallies, and a
             cross-check against diag_stationary_pilot.components.
  search     Exact counterexample search for SWAP / SWAP-G / SWAP-H over
             adversarial rational samples of D' (domain corners, floor and
             cap pairs, extreme and near-diagonal ratios, all six pairs).
             Writes swap_order_results.json.
  sort       Bubble-sort induction check (leftmost inverted pair, exact K
             at every step, strict decrease required) and optional full
             permutation-orbit check (--orbit N): exact K at all 7!
             permutations, argmin must be the sorted order.
  diagonal   Challenge of the equal-adjacent case (no EQUAL_ADJACENT
             conjecture exists anywhere in the repo; the diagonal
             a_m = a_{m+1} is the case C1/C1a' cover): exact dK = 0 on the
             diagonal (swap is the identity), near-diagonal swap margins
             dK/eps, and finite triple moves (repositioning a third hazard
             among (a_m, a_{m+1}, a_{m+2})) that keep q, A fixed and are
             nontrivial on the diagonal.  Writes swap_order_diagonal.json.
  all        structure + search + sort + diagonal.

Conventions as in adjacent_gate.py: hazards al[0..6] (0-based), root rank
7, r = (1-x)/x, q = prod(1-a_i), A = sum a_i, M = 1 - q(1+xA),
B = 1 + M*H, L = q*x*G, K = B/L, F = B/(B+L), p_j = sum_{u<j} a_u.
"""
import argparse
import itertools
import json
import random
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from adjacent_gate import (tree_eval, A_LO, A_HI, R_LO, R_HI, A_CAP,
                           A_FLOOR)

Z7 = [Q(0)] * 7
X_MAX = 1 / (1 + R_LO)          # largest x in D' (r > R_LO)
DEN = 10 ** 6                   # sampling denominator bound (--den)


def ev(al, x, want_nodes=False):
    return tree_eval([Q(a) for a in al], Q(x), list(Z7),
                     want_nodes=want_nodes)


def KF(al, x):
    """Exact (K, F, eval dict) at (al, x)."""
    e = ev(al, x)
    B, L = e["B"].v, e["L"].v
    return B / L, B / (B + L), e


def K_of(al, x):
    return KF(al, x)[0]


def swap_al(al, m):
    al2 = list(al)
    al2[m], al2[m + 1] = al2[m + 1], al2[m]
    return al2


def in_domain(al, x):
    r = 1 / Q(x) - 1
    return (all(A_FLOOR < a < A_CAP for a in al)
            and A_LO < sum(al, Q(0)) < A_HI
            and R_LO < r <= R_HI)


def sample_point(rng, den=None):
    den = den or DEN
    while True:
        us = [rng.random() for _ in range(7)]
        tot = sum(us)
        At = rng.uniform(float(A_LO) + 0.005, float(A_HI) - 0.005)
        al = [Q(u / tot * At).limit_denominator(den) for u in us]
        r = Q(rng.uniform(float(R_LO) + 0.001,
                          float(R_HI) - 0.001)).limit_denominator(den)
        x = 1 / (1 + r)
        if in_domain(al, x):
            return al, x


def check_signs(e, tag):
    """Exact sign assertions on one tree evaluation (Lemma 0 factors)."""
    q, M, B, L = e["q"].v, e["M"].v, e["B"].v, e["L"].v
    G, H = e["G"].v, e["H"].v
    assert q > 0 and M > 0 and B > 0 and L > 0 and G > 0 and H >= 0, tag


def m_positive_bound():
    """Exact AM-GM proof that M = 1 - q(1+xA) > 0 on D'.

    AM-GM on the seven positive factors (1-a_i) with fixed sum 7-A gives
    q <= (1-A/7)^7.  With x <= X_MAX and A > 0,
        q(1+xA) <= g(A) := (1-A/7)^7 * (1 + X_MAX*A).
    g'(A) = (1-A/7)^6 * [(X_MAX-1) - (8/7)*X_MAX*A] < 0 because X_MAX < 1
    and A > 0, so g is strictly decreasing on [A_LO, A_HI] and
    q(1+xA) <= g(A_LO).  Returns g(A_LO); the caller asserts it is < 1.
    """
    assert 0 < X_MAX < 1
    g_lo = (1 - A_LO / 7) ** 7 * (1 + X_MAX * A_LO)
    # g' < 0 on the whole interval: both bracket terms are negative.
    assert (X_MAX - 1) - Q(8, 7) * X_MAX * A_HI < 0
    return g_lo


# --------------------------------------------------------------------------
# structure mode
# --------------------------------------------------------------------------

def mode_structure(npts=6, seed=20261221):
    from diag_stationary_pilot import components
    rng = random.Random(seed)
    g_lo = m_positive_bound()
    assert g_lo < 1, float(g_lo)
    print(f"M>0 AM-GM bound: g(A_LO) = {float(g_lo):.12f} < 1 exactly: "
          f"{g_lo < 1}  (M >= 1 - g(A_LO) > 0 on D')", flush=True)
    points = [
        ([Q(1, 10)] * 7, Q(4, 5)),
        ([Q(1, 20), Q(1, 15), Q(1, 12), Q(1, 10), Q(1, 9), Q(1, 8),
          Q(1, 7)], Q(9, 10)),
        ([A_FLOOR + Q(1, 10 ** 6)] * 7, 1 / (1 + R_LO + Q(1, 1000))),
    ]
    while len(points) < npts:
        points.append(sample_point(rng))
    t0 = time.time()
    neval = 0
    tally = {}
    for pi, (al, x) in enumerate(points):
        base = ev(al, x, want_nodes=True)
        neval += 1
        check_signs(base, ("base", pi))
        B, L = base["B"].v, base["L"].v
        K, F = B / L, B / (B + L)
        G, H, M, q = base["G"].v, base["H"].v, base["M"].v, base["q"].v
        assert F == K / (1 + K)
        assert components(list(al), x) == (B, L)
        for m in range(6):
            al2 = swap_al(al, m)
            e2 = ev(al2, x, want_nodes=True)
            neval += 1
            check_signs(e2, ("swap", pi, m))
            assert components(list(al2), x) == (e2["B"].v, e2["L"].v)
            # (i) q, A, M exactly invariant under the swap
            assert e2["q"].v == q and e2["A"].v == base["A"].v
            assert e2["M"].v == M
            # (ii) prefix sums: only p_{m+1} moves, by exactly a_{m+1}-a_m
            for j in range(8):
                pj = sum(al[:j], Q(0))
                pj2 = sum(al2[:j], Q(0))
                if j == m + 1:
                    assert pj2 - pj == al[m + 1] - al[m]
                else:
                    assert pj2 == pj
            # (iii) node classification: S ∩ {m,m+1} = {}  => exactly fixed
            nfixed = nmoved = nchanged = 0
            for r1, r2 in zip(base["nodes"], e2["nodes"]):
                S1, Wc1, D1, w1, g1 = r1
                S2, Wc2, D2, w2, g2 = r2
                assert S1 == S2
                s = set(S1)
                if s & {m, m + 1}:
                    nmoved += 1
                    if (Wc1.v, D1.v, w1.v, g1.v) != (Wc2.v, D2.v, w2.v,
                                                     g2.v):
                        nchanged += 1
                    if al[m] > al[m + 1]:
                        cls = (m in s, (m + 1) in s)
                        t = tally.setdefault(cls, {"n": 0, "dW<0": 0,
                                                   "dW>0": 0, "dW=0": 0,
                                                   "dWc<0": 0, "dWc>0": 0,
                                                   "dWc=0": 0})
                        t["n"] += 1
                        dW = w2.v - w1.v
                        dWc = Wc2.v - Wc1.v
                        t["dW<0" if dW < 0 else "dW>0" if dW > 0
                          else "dW=0"] += 1
                        t["dWc<0" if dWc < 0 else "dWc>0" if dWc > 0
                          else "dWc=0"] += 1
                else:
                    nfixed += 1
                    assert (Wc1.v == Wc2.v and D1.v == D2.v
                            and w1.v == w2.v and g1.v == g2.v), (m, S1)
            assert nfixed == 31 and nmoved == 96, (nfixed, nmoved)
            # (iv) exact dK identity: dK = (M*G*dH - B*dG)/(q*x*G*G')
            G2, H2 = e2["G"].v, e2["H"].v
            K2 = e2["B"].v / e2["L"].v
            dG, dH = G2 - G, H2 - H
            dK = K2 - K
            rhs = (M * G * dH - B * dG) / (q * x * G * G2)
            assert dK == rhs, (m, dK, rhs)
            F2 = e2["B"].v / (e2["B"].v + e2["L"].v)
            assert (F2 == F) == (dK == 0) and (F2 - F) * dK >= 0
            # (v) SWAP-GH signs on inverted pairs (exact, per point)
            if al[m] > al[m + 1]:
                assert dK < 0 and dG > 0 and dH < 0, (pi, m, dK, dG, dH)
            elif al[m] < al[m + 1]:
                assert dK > 0 and dG < 0 and dH > 0, (pi, m, dK, dG, dH)
            else:
                assert dK == 0 and dG == 0 and dH == 0
        print(f"  point {pi}: structure OK "
              f"(al={[str(a) for a in al]}, x={x})", flush=True)
    print("PER-NODE SIGN TALLY over moved nodes, inverted-pair swaps "
          "(class = (m in S, m+1 in S)):", flush=True)
    for cls in sorted(tally):
        print(f"  class {cls}: {tally[cls]}", flush=True)
    print(f"STRUCTURE PASS at {len(points)} exact points x 6 pairs "
          f"({neval} exact tree evals in {time.time() - t0:.1f}s)",
          flush=True)


# --------------------------------------------------------------------------
# search mode
# --------------------------------------------------------------------------

def variants(al, x, m):
    """Adversarial exact configs modifying pair m of (al, x)."""
    out = []
    am1 = al[m + 1]

    def add(al2, tag):
        if in_domain(al2, x):
            out.append((al2, tag))

    for ratio in (Q(1000001, 1000000), Q(6, 5), Q(2), Q(8)):
        al2 = list(al)
        al2[m] = am1 * ratio
        add(al2, f"inv_x{float(ratio):g}")
    for ratio in (Q(999999, 1000000), Q(4, 5), Q(1, 2), Q(1, 8)):
        al2 = list(al)
        al2[m] = am1 * ratio
        add(al2, f"ord_x{float(ratio):g}")
    for k in (2, 6):
        eps = Q(1, 10 ** k)
        al2 = list(al)
        al2[m] = am1 + eps
        add(al2, f"inv_eps1e{k}")
        al2 = list(al)
        al2[m] = am1 - eps
        if al2[m] > A_FLOOR:
            add(al2, f"ord_eps1e{k}")
    fl = A_FLOOR
    for du, dv, tag in ((Q(3, 10 ** 6), Q(1, 10 ** 6), "floor_inv"),
                        (Q(1, 10 ** 6), Q(3, 10 ** 6), "floor_ord"),
                        (Q(2, 10 ** 6), Q(2, 10 ** 6), "floor_eq")):
        al2 = list(al)
        al2[m] = fl + du
        al2[m + 1] = fl + dv
        add(al2, tag)
    cap = A_CAP - Q(1, 1000)
    for du, dv, tag in ((Q(0), Q(1, 1000), "cap_inv"),
                        (Q(1, 1000), Q(0), "cap_ord")):
        al2 = list(al)
        al2[m] = cap - du
        al2[m + 1] = cap - dv
        add(al2, tag)
    return out


def mode_search(nsamp=40, seed=7, den=None, out_path=None):
    global DEN
    if den:
        DEN = den
    rng = random.Random(seed)
    t0 = time.time()
    neval = 0
    records = []
    violations = []
    worst = {"max_dK_inv": None, "min_dK_ord": None, "min_dG_inv": None,
             "max_dH_inv": None}
    counts = {"configs": 0, "inv": 0, "ord": 0, "eq": 0,
              "swap_ok": 0, "swapG_ok": 0, "swapH_ok": 0}

    def test(al2, x, m, tag):
        nonlocal neval
        K0, F0, e0 = KF(al2, x)
        neval += 1
        check_signs(e0, ("search", tag, m))
        al3 = swap_al(al2, m)
        K1, F1, e1 = KF(al3, x)
        neval += 1
        check_signs(e1, ("search-swap", tag, m))
        # q, A, M invariance at every tested config
        assert e1["q"].v == e0["q"].v and e1["A"].v == e0["A"].v
        assert e1["M"].v == e0["M"].v
        G0, H0, B0, M0, q0 = (e0["G"].v, e0["H"].v, e0["B"].v,
                              e0["M"].v, e0["q"].v)
        G1, H1 = e1["G"].v, e1["H"].v
        dK, dG, dH = K1 - K0, G1 - G0, H1 - H0
        # exact identity re-verified at every tested config
        assert dK == (M0 * G0 * dH - B0 * dG) / (q0 * x * G0 * G1)
        u, v = al2[m], al2[m + 1]
        counts["configs"] += 1
        if u > v:
            kind = "inv"
            ok_swap, ok_g, ok_h = dK < 0, dG > 0, dH < 0
        elif u < v:
            kind = "ord"
            ok_swap, ok_g, ok_h = dK > 0, dG < 0, dH > 0
        else:
            kind = "eq"
            ok_swap = ok_g = ok_h = (dK == 0 and dG == 0 and dH == 0)
        counts[kind] += 1
        counts["swap_ok"] += bool(ok_swap)
        counts["swapG_ok"] += bool(ok_g)
        counts["swapH_ok"] += bool(ok_h)
        rec = {"m": m, "tag": tag, "kind": kind, "u": str(u), "v": str(v),
               "dK": str(dK), "dG": str(dG), "dH": str(dH),
               "dF": str(F1 - F0), "ok": bool(ok_swap and ok_g and ok_h),
               "al": [str(a) for a in al2], "x": str(x)}
        records.append({k: rec[k] for k in ("m", "tag", "kind", "u", "v",
                                            "dK", "dG", "dH", "ok")})
        if not rec["ok"]:
            violations.append(rec)
        if kind == "inv":
            if worst["max_dK_inv"] is None or dK > worst["max_dK_inv"][0]:
                worst["max_dK_inv"] = (dK, rec)
            if worst["min_dG_inv"] is None or dG < worst["min_dG_inv"][0]:
                worst["min_dG_inv"] = (dG, rec)
            if worst["max_dH_inv"] is None or dH > worst["max_dH_inv"][0]:
                worst["max_dH_inv"] = (dH, rec)
        elif kind == "ord":
            if worst["min_dK_ord"] is None or dK < worst["min_dK_ord"][0]:
                worst["min_dK_ord"] = (dK, rec)

    bases = [sample_point(rng, den) for _ in range(nsamp)]
    # adversarial base corners (exact): floor row, cap row, extreme A/r
    for r in (R_LO + Q(1, 10 ** 6), R_HI, (R_LO + R_HI) / 2):
        x = 1 / (1 + r)
        bases.append(([A_FLOOR + Q(1, 10 ** 6)] * 7, x))
        bases.append(([A_CAP - Q(1, 1000)] * 7, x))
        al = [A_FLOOR + Q(1, 10 ** 6)] * 6 + [A_CAP - Q(1, 1000)]
        if in_domain(al, x):
            bases.append((al, x))
    for (al, x) in bases:
        if not in_domain(al, x):
            continue
        # natural orderings at the base point, all six pairs
        for m in range(6):
            test(al, x, m, "base")
        # adversarial variants targeted at each pair
        for m in range(6):
            for (al2, tag) in variants(al, x, m):
                test(al2, x, m, tag)
    dt = time.time() - t0
    summary = {
        "mode": "search", "nsamp": nsamp, "seed": seed, "den": DEN,
        "base_points": len(bases), "evals": neval, "seconds": round(dt, 1),
        "evals_per_sec": round(neval / dt, 1) if dt > 0 else None,
        "counts": counts,
        "violations": violations,
        "worst": {k: (str(v[0]), v[1]) if v else None
                  for k, v in worst.items()},
        "records": records,
    }
    print(f"SEARCH: {counts['configs']} configs "
          f"(inv={counts['inv']}, ord={counts['ord']}, eq={counts['eq']}), "
          f"{neval} exact evals in {dt:.1f}s "
          f"({neval / dt:.1f}/s)", flush=True)
    print(f"  SWAP   ok: {counts['swap_ok']}/{counts['configs']}", flush=True)
    print(f"  SWAP-G ok: {counts['swapG_ok']}/{counts['configs']}",
          flush=True)
    print(f"  SWAP-H ok: {counts['swapH_ok']}/{counts['configs']}",
          flush=True)
    print(f"  violations: {len(violations)}", flush=True)
    for k, v in worst.items():
        if v:
            print(f"  worst {k}: {float(v[0]):+.3e} (m={v[1]['m']}, "
                  f"tag={v[1]['tag']})", flush=True)
    for rec in violations[:20]:
        print(f"  VIOLATION m={rec['m']} tag={rec['tag']} kind={rec['kind']}"
              f" dK={rec['dK']} dG={rec['dG']} dH={rec['dH']}", flush=True)
    if out_path:
        Path(out_path).write_text(json.dumps(summary, indent=1))
        print(f"  wrote {out_path}", flush=True)
    print("SEARCH", "PASS no counterexample" if not violations
          else "FOUND counterexamples", flush=True)
    return not violations


# --------------------------------------------------------------------------
# sort mode
# --------------------------------------------------------------------------

def mode_sort(npoints=8, seed=11, orbit=0, out_path=None):
    rng = random.Random(seed)
    out = {"points": [], "orbits": []}
    for t in range(npoints):
        al, x = sample_point(rng)
        cur = list(al)
        K = K_of(cur, x)
        steps = []
        while True:
            inv = [m for m in range(6) if cur[m] > cur[m + 1]]
            if not inv:
                break
            m = inv[0]
            nxt = swap_al(cur, m)
            K2 = K_of(nxt, x)
            steps.append({"m": m, "dK": str(K2 - K),
                          "strict": bool(K2 < K)})
            cur, K = nxt, K2
        ok = all(s["strict"] for s in steps)
        srt = all(cur[i] <= cur[i + 1] for i in range(6))
        out["points"].append({
            "al0": [str(a) for a in al], "x": str(x),
            "nsteps": len(steps), "steps": steps,
            "all_strict_decrease": ok, "sorted": srt,
            "K_final": str(K)})
        print(f"  sort point {t}: {len(steps)} swaps, all strict decrease: "
              f"{ok}, sorted: {srt}", flush=True)
    for t in range(orbit):
        al, x = sample_point(rng)
        if len(set(al)) < 7:
            print(f"  orbit point {t}: skipped (duplicate hazards)",
                  flush=True)
            continue
        t0 = time.time()
        perms = set(itertools.permutations(al))
        vals = {}
        best = bestp = worst = None
        for p in perms:
            k = K_of(list(p), x)
            vals[p] = k
            if best is None or k < best:
                best, bestp = k, p
            if worst is None or k > worst:
                worst = k
        srt = tuple(sorted(al))
        nmin = sum(1 for k in vals.values() if k == best)
        rng2 = random.Random(seed + 1000 + t)
        sample = rng2.sample(sorted(perms), min(250, len(perms)))
        sign_ok = sign_tot = 0
        sign_bad = []
        for p in sample:
            p = list(p)
            K0 = vals[tuple(p)]
            for m in range(6):
                p2 = tuple(swap_al(p, m))
                dK = vals[p2] - K0
                sign_tot += 1
                want = (dK < 0) if p[m] > p[m + 1] else (
                    (dK > 0) if p[m] < p[m + 1] else (dK == 0))
                if want:
                    sign_ok += 1
                else:
                    sign_bad.append({"p": [str(a) for a in p], "m": m,
                                     "dK": str(dK)})
        rec = {"al": [str(a) for a in al], "x": str(x),
               "orbit_size": len(perms),
               "argmin_is_sorted": bestp == srt, "n_argmin": nmin,
               "K_min": str(best), "K_max": str(worst),
               "K_sorted": str(vals[srt]),
               "adjacent_swap_signs": f"{sign_ok}/{sign_tot}",
               "sign_bad": sign_bad,
               "seconds": round(time.time() - t0, 1)}
        out["orbits"].append(rec)
        print(f"  orbit point {t}: |orbit|={len(perms)}, argmin==sorted: "
              f"{bestp == srt} (unique: {nmin == 1}), adjacent-swap signs "
              f"{sign_ok}/{sign_tot}, {rec['seconds']}s", flush=True)
    if out_path:
        Path(out_path).write_text(json.dumps(out, indent=1))
        print(f"  wrote {out_path}", flush=True)
    ok = all(p["all_strict_decrease"] and p["sorted"]
             for p in out["points"]) and all(
                 o["argmin_is_sorted"] and o["n_argmin"] == 1
                 and not o["sign_bad"] for o in out["orbits"])
    print("SORT", "PASS" if ok else "FOUND violations", flush=True)
    return ok


# --------------------------------------------------------------------------
# diagonal mode (equal-adjacent challenge)
# --------------------------------------------------------------------------

def mode_diagonal(nsamp=30, seed=23, out_path=None):
    rng = random.Random(seed)
    out = {"identity": {"ok": 0, "bad": []}, "near": [],
           "triple": {"cases": 0, "decrease": 0, "increase": 0,
                      "zero": 0, "records": []}}
    for t in range(nsamp):
        al, x = sample_point(rng)
        for m in range(6):
            v = (al[m] + al[m + 1]) / 2
            ald = list(al)
            ald[m] = v
            ald[m + 1] = v
            if not in_domain(ald, x):
                continue
            K0 = K_of(ald, x)
            # 1. swap on the exact diagonal is the identity: dK = 0 exactly
            K1 = K_of(swap_al(ald, m), x)
            if K1 == K0:
                out["identity"]["ok"] += 1
            else:
                out["identity"]["bad"].append(
                    {"m": m, "al": [str(a) for a in ald], "x": str(x),
                     "dK": str(K1 - K0)})
            # 2. near-diagonal swap margins (both sides)
            for k in (2, 3, 4, 6, 8):
                eps = Q(1, 10 ** k)
                for sgn, side in ((1, "inv"), (-1, "ord")):
                    aln = list(ald)
                    aln[m] = v + sgn * eps
                    if not (A_FLOOR < aln[m] < A_CAP) or not in_domain(aln, x):
                        continue
                    Ka = K_of(aln, x)
                    Kb = K_of(swap_al(aln, m), x)
                    dK = Kb - Ka
                    want = (dK < 0) if sgn > 0 else (dK > 0)
                    out["near"].append({
                        "m": m, "eps": str(eps), "side": side,
                        "dK": str(dK), "psi": str(dK / eps),
                        "ok": bool(want)})
            # 3. finite triple moves keeping q, A fixed, nontrivial on the
            #    diagonal: move the third hazard w into the pair slot.
            for t3 in ((m + 2) if m + 2 <= 6 else None,
                       (m - 1) if m - 1 >= 0 else None):
                if t3 is None:
                    continue
                w = ald[t3]
                if w == v:
                    continue
                for pos in (m, m + 1):
                    img = list(ald)
                    img[pos] = w
                    img[t3] = v
                    if not in_domain(img, x):
                        continue
                    Ki = K_of(img, x)
                    dK = Ki - K0
                    out["triple"]["cases"] += 1
                    key = ("decrease" if dK < 0 else
                           "increase" if dK > 0 else "zero")
                    out["triple"][key] += 1
                    out["triple"]["records"].append({
                        "m": m, "t3": t3, "pos": pos, "v": str(v),
                        "w": str(w), "dK": str(dK), "sign": key,
                        "al": [str(a) for a in ald], "x": str(x)})
    near_ok = sum(1 for r in out["near"] if r["ok"])
    print(f"DIAGONAL: identity dK=0 exact: {out['identity']['ok']} ok, "
          f"{len(out['identity']['bad'])} bad", flush=True)
    print(f"  near-diagonal swaps: {near_ok}/{len(out['near'])} with "
          f"expected sign", flush=True)
    psis = {}
    for r in out["near"]:
        if r["side"] == "inv":
            psis.setdefault(r["eps"], []).append(Q(r["psi"]))
    for eps in sorted(psis, key=lambda s: Q(s)):
        vals = psis[eps]
        print(f"  inv side eps={eps}: n={len(vals)} psi=dK/eps in "
              f"[{float(min(vals)):+.6e}, {float(max(vals)):+.6e}]",
              flush=True)
    tr = out["triple"]
    print(f"  triple moves from the diagonal: {tr['cases']} cases, "
          f"decrease={tr['decrease']}, increase={tr['increase']}, "
          f"zero={tr['zero']}", flush=True)
    if out_path:
        Path(out_path).write_text(json.dumps(out, indent=1))
        print(f"  wrote {out_path}", flush=True)
    ok = (not out["identity"]["bad"] and near_ok == len(out["near"]))
    print("DIAGONAL", "PASS" if ok else "FOUND violations", flush=True)
    return ok


# --------------------------------------------------------------------------

def main():
    global DEN
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("structure", "search", "sort",
                                     "diagonal", "all"))
    ap.add_argument("--nsamp", type=int, default=40)
    ap.add_argument("--npoints", type=int, default=8)
    ap.add_argument("--orbit", type=int, default=0)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--den", type=int, default=None,
                    help="sampling denominator bound (default 10^6)")
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()
    if args.den:
        DEN = args.den
    t0 = time.time()
    if args.mode in ("structure", "all"):
        mode_structure()
    if args.mode in ("search", "all"):
        seed = args.seed if args.seed is not None else 7
        out = args.out or "swap_order_results.json"
        mode_search(nsamp=args.nsamp, seed=seed, out_path=out)
    if args.mode in ("sort", "all"):
        seed = args.seed if args.seed is not None else 11
        out = args.out or "swap_order_sort.json"
        mode_sort(npoints=args.npoints, seed=seed, orbit=args.orbit,
                  out_path=out)
    if args.mode in ("diagonal", "all"):
        seed = args.seed if args.seed is not None else 23
        out = args.out or "swap_order_diagonal.json"
        mode_diagonal(nsamp=args.nsamp, seed=seed, out_path=out)
    print(f"SWAP ORDER {args.mode} OK ({time.time() - t0:.1f}s)",
          flush=True)


if __name__ == "__main__":
    main()
