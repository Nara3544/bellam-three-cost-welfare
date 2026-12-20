#!/usr/bin/env python3
"""Exact refutation of the proposed first-pair envelope of FIRST_PAIR_WEIGHT §6.

The proposal under test (tasking note) is

    Delta_h(t)/root_dec <= r*t*(r+u)*(r+v) / ((r+u-uv)*(r+v-uv))   (PROP)

for u > v > 0, r > 0, t in (0,1].  Since (proved exactly in
lambda_pair_poly.py verify mode)

    Delta_h(1) = (u-v)uv/((r+u-uv)(r+v-uv)),
    root_dec  = (u-v)uv/(r(r+u)(r+v)),

the right-hand side of (PROP) equals t*Delta_h(1) exactly, so (PROP) is
equivalent to

    Delta_h(t) <= t * Delta_h(1)   for all t in (0,1].               (PROP')

This script refutes (PROP') with exact Fraction arithmetic: it exhibits
rational (u,v,r,t) inside the D' parameter ranges with Delta_h(t) > t*Delta_h(1)
strictly, and verifies the cleared polynomial of (PROP) is negative there.

Modes (single core, standard library only, run with -B, assertions on):
  refute    Find and verify exact counterexamples; write
            lambda_pair_refute.json.
"""
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from first_pair_weight import delta_h, root_decrease
from adjacent_gate import A_FLOOR, A_CAP, R_LO, R_HI
from swap_order import in_domain

def proposed_rhs(u, v, r, t):
    """RHS of (PROP): root_dec * r*t*(r+u)*(r+v)/((r+u-uv)*(r+v-uv))."""
    rd = root_decrease(u, v, r)
    A, B, w = r + u, r + v, u * v
    return rd * r * t * A * B / ((A - w) * (B - w))

def cleared_prop(u, v, r, t):
    """Cleared polynomial of (PROP): t*w*D1*D2*r*A*B/((A-w)(B-w)) - r*A*B*M.

    (PROP) <=> cleared_prop >= 0 (all clearing factors positive for u,v,r>0,
    t in (0,1], u,v<1).  Built from the exact parts of lambda_pair_poly.
    """
    from lambda_pair_poly import build_parts, peval, T, U, V, R
    parts = build_parts()
    pt = (t, u, v, r)
    A, B, w = r + u, r + v, u * v
    D1 = peval(parts["D1"], pt)
    D2 = peval(parts["D2"], pt)
    M = peval(parts["M"], pt)
    return t * w * D1 * D2 * r * A * B / ((A - w) * (B - w)) - r * A * B * M

def mode_refute(out_path):
    # 1) identity: proposed RHS == t*Delta_h(1), exactly, at random triples
    import random
    rng = random.Random(7)
    for _ in range(300):
        u = Q(rng.randrange(1, 300), 1000)
        v = Q(rng.randrange(1, 300), 1000)
        r = Q(rng.randrange(19, 235), 1000)
        t = Q(rng.randrange(1, 1001), 1000)
        if u == v:
            continue
        assert proposed_rhs(u, v, r, t) == t * delta_h(u, v, r, Q(1))
    print("IDENTITY PASS: proposed RHS == t*Delta_h(1) at 300 exact points")

    # 2) search nice rational counterexamples inside D' parameter ranges
    cands = []
    us = [Q(1, 20), Q(1, 10), Q(3, 20), Q(1, 5), Q(1, 4), Q(29, 100),
          Q(1001, 10000), Q(101, 1000)]
    vs = [Q(3, 125000) + Q(1, 10**6), Q(1, 1000), Q(1, 100), Q(1, 20),
          Q(1, 10), Q(1, 5), Q(1, 4)]
    rs = [R_LO + Q(1, 10**6), Q(1, 50), Q(1, 20), Q(1, 10), Q(1, 5), R_HI]
    ts = [Q(k, 20) for k in range(1, 21)] + [Q(k, 100) for k in range(5, 100, 5)]
    for u in us:
        for v in vs:
            if not (u > v):
                continue
            if not (A_FLOOR < v < A_CAP and A_FLOOR < u < A_CAP):
                continue
            for r in rs:
                if not (R_LO < r <= R_HI):
                    continue
                dh1 = delta_h(u, v, r, Q(1))
                for t in ts:
                    dh = delta_h(u, v, r, t)
                    if dh > t * dh1:
                        cands.append((u, v, r, t, dh, t * dh1))
    assert cands, "no counterexample found (unexpected)"
    # pick the counterexample with the largest relative violation
    def relviol(c):
        u, v, r, t, dh, tdh1 = c
        return (dh - tdh1) / abs(tdh1)
    cands.sort(key=relviol, reverse=True)
    print(f"found {len(cands)} exact counterexamples to (PROP'); worst relative "
          f"violation {float(relviol(cands[0])):.4f}")

    records = []
    for (u, v, r, t, dh, tdh1) in cands[:12]:
        dh1 = delta_h(u, v, r, Q(1))
        assert tdh1 == t * dh1
        rd = root_decrease(u, v, r)
        Rratio = dh / (t * rd)
        Lam_prop = r * (r + u) * (r + v) / ((r + u - u * v) * (r + v - u * v))
        cp = cleared_prop(u, v, r, t)
        assert cp < 0
        assert dh > t * dh1
        assert proposed_rhs(u, v, r, t) == t * dh1
        # D' parameter-range membership
        assert A_FLOOR < v < u < A_CAP and R_LO < r <= R_HI and 0 < t <= 1
        rec = {
            "u": str(u), "v": str(v), "r": str(r), "t": str(t),
            "delta_h": str(dh), "t_delta_h_1": str(tdh1),
            "violation_delta_h_minus_t_dh1": str(dh - tdh1),
            "root_dec": str(rd),
            "R_ratio_delta_h_over_t_root_dec": str(Rratio),
            "proposed_lambda": str(Lam_prop),
            "cleared_prop_poly_value": str(cp),
            "rel_violation": str((dh - tdh1) / abs(tdh1)),
        }
        records.append(rec)
        print(f"  u={u} v={v} r={r} t={t}: Delta_h={float(dh):.6e} > "
              f"t*Delta_h(1)={float(tdh1):.6e}; R={float(Rratio):.4f} > "
              f"proposed Lambda={float(Lam_prop):.4f}; cleared={float(cp):.3e}")

    # 3) realize the worst counterexample's (u,v,r) inside a full D' config
    u, v, r, t = (Q(records[0][k]) for k in ("u", "v", "r", "t"))
    realized = None
    for a_hi in (Q(1, 25), Q(1, 50), Q(1, 100), Q(3, 100), Q(1, 20), Q(1, 10)):
        al = [u, v] + [a_hi] * 5
        x = 1 / (1 + r)
        if in_domain(al, x):
            realized = {"al": [str(a) for a in al], "x": str(x), "a_hi": str(a_hi)}
            break
    print(f"worst counterexample (u,v,r) realized in a full in_domain D' config: "
          f"{realized is not None}")
    if realized:
        print(f"  al={realized['al']} x={realized['x']}")

    out = {
        "identity": "proposed RHS == t*Delta_h(1) exactly (300 exact points)",
        "n_counterexamples": len(cands),
        "records": records,
        "realized_in_domain_config": realized,
        "note": ("Each record is an exact Fraction counterexample to the "
                 "universal claim Delta_h(t) <= t*Delta_h(1) on (0,1] with "
                 "u,v,r inside the D' parameter ranges; the cleared "
                 "polynomial of the proposal is strictly negative there."),
    }
    if out_path:
        Path(out_path).write_text(json.dumps(out, indent=1))
        print(f"wrote {out_path}")
    print("REFUTE PASS: proposed envelope is false", flush=True)

def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "refute"
    out = sys.argv[2] if len(sys.argv) > 2 else "lambda_pair_refute.json"
    assert mode == "refute"
    mode_refute(out)

if __name__ == "__main__":
    main()
