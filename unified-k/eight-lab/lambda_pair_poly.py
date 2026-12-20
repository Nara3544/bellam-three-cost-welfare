#!/usr/bin/env python3
"""Exact polynomial clearing and multivariate Bernstein certification for the
first-pair (m=0) Lambda bound of FIRST_PAIR_WEIGHT section 6.

Derives, in exact Fraction arithmetic, the cleared form of

    Delta_h(t) = h(v,u,r,t) - h(u,v,r,t)

with h from first_pair_weight.py, namely

    Delta_h(t) = (u-v) * M(t) / (D1(t) * D2(t))

    D1(t) = (r + v(1-u)t)(r + u(1-v)t)
    D2(t) = (r+v+ut)(r+v-uvt)(r+u+vt)(r+u-uvt)
    N2(t) = (r+u)(r+v)(r+u+v) - (r+u)(r+v)uv t + (uv)^2 t^2
    M(t)  = (t(r+uv) - r) D2(t) + (1-t) N2(t) D1(t)

and root_dec = (u-v)uv / (r(r+u)(r+v)), so for u > v and t in (0,1]

    Delta_h(t) <= Lambda * t * root_dec
    <=>  r(r+u)(r+v) M(t) <= Lambda * t * u * v * D1(t) D2(t)   (CLEARED)

all clearing factors being strictly positive on the D' box.  The cleared
polynomial

    P_Lambda(t,u,v,r) = Lambda*t*u*v*D1*D2 - r(r+u)(r+v)*M

is certified >= 0 on the closed D' box

    t in [0,1],  u,v in [3/125000, 3/10],  r in [19/1000, 15/64]

by exact multivariate Bernstein conversion (axis-wise power->Bernstein with
weights binom(k,j)/binom(d,j), then de Casteljau subdivision at midpoints),
the same convention as BERNSTEIN_AXIS.md.  All arithmetic is exact Fraction;
no floats appear in any proof path.

Modes (single core, standard library only, run with -B, assertions on):
  verify    Exact verification of the factored/cleared forms against
            first_pair_weight.delta_h and root_decrease at random exact
            points, and of the Bernstein engine against direct evaluation.
  certify   Exact Bernstein certification of P_Lambda >= 0 on the D' box
            for one or more Lambda values; writes lambda_pair_certify.json.
  all       Both.
"""
import argparse
import json
import random
import sys
import time
from fractions import Fraction as Q
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

from first_pair_weight import delta_h, root_decrease
from adjacent_gate import A_FLOOR, A_CAP, R_LO, R_HI

# ---------------------------------------------------------------------------
# Exact multivariate polynomial arithmetic over Fraction.
# A polynomial is a dict {(et,eu,ev,er): Fraction}; variables are
# (t, u, v, r) in that order.
# ---------------------------------------------------------------------------

def padd(p, q):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, Q(0)) + v
    return {k: v for k, v in r.items() if v != 0}

def psub(p, q):
    return padd(p, {k: -v for k, v in q.items()})

def pmul(p, q):
    r = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2], k1[3] + k2[3])
            r[k] = r.get(k, Q(0)) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}

def pscale(p, c):
    return {k: v * c for k, v in p.items() if v * c != 0}

def pconst(c):
    return {(0, 0, 0, 0): Q(c)} if c != 0 else {}

def pvar(i):
    k = [0, 0, 0, 0]
    k[i] = 1
    return {tuple(k): Q(1)}

T, U, V, R = (pvar(i) for i in range(4))
ONE = pconst(1)

def peval(p, pt):
    """Exact evaluation at an exact 4-tuple."""
    s = Q(0)
    for k, c in p.items():
        m = c
        for i in range(4):
            if k[i]:
                m *= pt[i] ** k[i]
        s += m
    return s

def degrees(p):
    d = [0, 0, 0, 0]
    for k in p:
        for i in range(4):
            if k[i] > d[i]:
                d[i] = k[i]
    return d

# ---------------------------------------------------------------------------
# Build the cleared polynomial P_Lambda in raw variables (t,u,v,r).
# ---------------------------------------------------------------------------

def build_parts():
    """Return dict of exact polys: A, B, w, D1, D2, N2, M (raw t,u,v,r)."""
    t, u, v, r = T, U, V, R
    A = padd(r, u)
    B = padd(r, v)
    w = pmul(u, v)
    f1 = padd(r, pmul(psub(v, w), t))          # r + (v-uv)t = r + v(1-u)t
    f2 = padd(r, pmul(psub(u, w), t))          # r + u(1-v)t
    D1 = pmul(f1, f2)
    D2 = pmul(pmul(padd(B, pmul(u, t)), psub(B, pmul(w, t))),
              pmul(padd(A, pmul(v, t)), psub(A, pmul(w, t))))
    AB = pmul(A, B)
    N2 = psub(pmul(AB, padd(r, padd(u, v))), pmul(pmul(AB, w), t))
    N2 = padd(N2, pmul(pmul(w, w), pmul(t, t)))
    trw = psub(pmul(t, padd(r, w)), r)          # t(r+uv) - r
    M = padd(pmul(trw, D2), pmul(psub(ONE, t), pmul(N2, D1)))
    return {"A": A, "B": B, "w": w, "D1": D1, "D2": D2, "N2": N2, "M": M}

def build_P(Lam, parts=None):
    """P_Lambda = Lam*t*w*D1*D2 - r*A*B*M  (raw variables)."""
    if parts is None:
        parts = build_parts()
    t, r = T, R
    lhs = pscale(pmul(pmul(pmul(t, parts["w"]), parts["D1"]), parts["D2"]), Q(Lam))
    rhs = pmul(pmul(pmul(r, parts["A"]), parts["B"]), parts["M"])
    return psub(lhs, rhs)

# ---------------------------------------------------------------------------
# Box substitution: raw (t,u,v,r) -> box coordinates (T,U,V,R) in [0,1]^4
#   t = T
#   u = A_FLOOR + (A_CAP - A_FLOOR) * U
#   v = A_FLOOR + (A_CAP - A_FLOOR) * V
#   r = R_LO   + (R_HI  - R_LO)   * R
# ---------------------------------------------------------------------------

U_LO, U_HI = A_FLOOR, A_CAP
R_LO_BOX, R_HI_BOX = R_LO, R_HI

def substitute_box(P):
    du = U_HI - U_LO
    dr = R_HI_BOX - R_LO_BOX
    out = {}
    for (et, eu, ev, er), c in P.items():
        cu = du ** eu
        cv = du ** ev
        base_u = U_LO ** eu
        base_v = U_LO ** ev
        for i in range(er + 1):
            cr = Q(comb(er, i)) * (R_LO_BOX ** (er - i)) * (dr ** i)
            # u^e = (U_LO + du*U)^e : expand
            for ju in range(eu + 1):
                au = Q(comb(eu, ju)) * (U_LO ** (eu - ju)) * (du ** ju)
                for jv in range(ev + 1):
                    av = Q(comb(ev, jv)) * (U_LO ** (ev - jv)) * (du ** jv)
                    key = (et, ju, jv, i)
                    out[key] = out.get(key, Q(0)) + c * au * av * cr
    return {k: v for k, v in out.items() if v != 0}

# ---------------------------------------------------------------------------
# Exact Bernstein engine (axis-wise conversion + de Casteljau subdivision)
# ---------------------------------------------------------------------------

def power_to_bernstein_axis(tensor, degs, axis):
    """Convert one axis of a power-basis tensor to Bernstein basis.

    Identity: x^j = sum_{k>=j} binom(k,j)/binom(d,j) * B_k^d(x) for degree <= d.
    """
    d = degs[axis]
    lines = {}
    for k, v in tensor.items():
        others = list(k)
        others.pop(axis)
        lines.setdefault(tuple(others), {})[k[axis]] = v
    out = {}
    for others, line in lines.items():
        C = [line.get(j, Q(0)) for j in range(d + 1)]
        for k in range(d + 1):
            s = Q(0)
            for j in range(k + 1):
                if C[j] != 0:
                    s += C[j] * Q(comb(k, j), comb(d, j))
            if s != 0:
                key = list(others)
                key.insert(axis, k)
                out[tuple(key)] = s
    return out

def to_bernstein(P):
    degs = degrees(P)
    tensor = dict(P)
    for axis in range(4):
        tensor = power_to_bernstein_axis(tensor, degs, axis)
    return tensor, degs

def decasteljau_split_line(coeffs):
    """Split a Bernstein coefficient line at parameter 1/2 (exact)."""
    d = len(coeffs) - 1
    left = [coeffs[0]]
    right = [coeffs[-1]]
    cur = list(coeffs)
    for _ in range(d):
        nxt = [(cur[i] + cur[i + 1]) / 2 for i in range(len(cur) - 1)]
        left.append(nxt[0])
        right.append(nxt[-1])
        cur = nxt
    right.reverse()
    return left, right

def split_tensor_axis(tensor, degs, axis):
    d = degs[axis]
    lines = {}
    for k, v in tensor.items():
        others = list(k)
        others.pop(axis)
        lines.setdefault(tuple(others), {})[k[axis]] = v
    left_t, right_t = {}, {}
    for others, line in lines.items():
        coeffs = [line.get(j, Q(0)) for j in range(d + 1)]
        L, Rt = decasteljau_split_line(coeffs)
        for j in range(d + 1):
            if L[j] != 0:
                key = list(others)
                key.insert(axis, j)
                left_t[tuple(key)] = L[j]
            if Rt[j] != 0:
                key = list(others)
                key.insert(axis, j)
                right_t[tuple(key)] = Rt[j]
    return left_t, right_t

def bern_eval(tensor, degs, x):
    """Exact evaluation of a Bernstein-basis tensor at x in [0,1]^4."""
    s = Q(0)
    for k, c in tensor.items():
        m = c
        for i in range(4):
            d = degs[i]
            m *= Q(comb(d, k[i])) * x[i] ** k[i] * (1 - x[i]) ** (d - k[i])
        s += m
    return s

def certify_box(P_box, max_depth=60, max_nodes=2000000):
    """Certify P_box >= 0 on [0,1]^4 by exact Bernstein subdivision.

    Returns (ok, leaves, max_depth_used, min_leaf_coef, leaf_records).
    leaf_records: list of (box_lo_hi tuple of Fractions, min_coef, depth).
    """
    tensor, degs = to_bernstein(P_box)
    root_box = (Q(0), Q(1)) * 4
    stack = [(tensor, 0, root_box)]
    leaves = []
    nodes = 0
    min_leaf = None
    while stack:
        ten, depth, box = stack.pop()
        nodes += 1
        if nodes > max_nodes:
            return False, len(leaves), depth, None, leaves
        mn = min(ten.values()) if ten else Q(0)
        if mn >= 0:
            leaves.append((box, mn, depth))
            if min_leaf is None or mn < min_leaf:
                min_leaf = mn
            continue
        if depth >= max_depth:
            return False, len(leaves), depth, mn, leaves
        axis = depth % 4
        L, Rt = split_tensor_axis(ten, degs, axis)
        b = list(box)
        mid = (b[2 * axis] + b[2 * axis + 1]) / 2
        bL = list(b)
        bL[2 * axis + 1] = mid
        bR = list(b)
        bR[2 * axis] = mid
        stack.append((L, depth + 1, tuple(bL)))
        stack.append((Rt, depth + 1, tuple(bR)))
    # tiling check: leaf boxes must tile [0,1]^4 exactly
    vol = Q(1)
    for box, _, _ in leaves:
        v = Q(1)
        for i in range(4):
            v *= box[2 * i + 1] - box[2 * i]
        vol -= v
    assert vol == 0, f"leaf boxes do not tile: residual volume {vol}"
    maxd = max(d for _, _, d in leaves) if leaves else 0
    return True, len(leaves), maxd, min_leaf, leaves

# ---------------------------------------------------------------------------
# Modes
# ---------------------------------------------------------------------------

def mode_verify(npts=400, seed=20261219):
    rng = random.Random(seed)
    parts = build_parts()
    Lam = Q(3, 5)
    P = build_P(Lam, parts)
    print(f"P degrees (t,u,v,r) = {degrees(P)}, terms = {len(P)}")
    for name in ("D1", "D2", "N2", "M"):
        print(f"  {name} degrees = {degrees(parts[name])}, terms = {len(parts[name])}")

    # 1) factored Delta_h == direct delta_h, exactly
    for _ in range(npts):
        u = Q(rng.randrange(1, 300), 1000)
        v = Q(rng.randrange(1, 300), 1000)
        r = Q(rng.randrange(19, 235), 1000)
        t = Q(rng.randrange(0, 1001), 1000)
        pt = (t, u, v, r)
        A, B, w = r + u, r + v, u * v
        D1 = peval(parts["D1"], pt)
        D2 = peval(parts["D2"], pt)
        M = peval(parts["M"], pt)
        assert D1 == (r + v * (1 - u) * t) * (r + u * (1 - v) * t)
        assert D2 == (B + u * t) * (B - w * t) * (A + v * t) * (A - w * t)
        dh_fact = (u - v) * M / (D1 * D2)
        dhdirect = delta_h(u, v, r, t)
        assert dh_fact == dhdirect, (u, v, r, t, dh_fact, dhdirect)
        # cleared identity: P = w*t*D1*D2*(Lam - R) when u != v, t > 0, w > 0
        Pv = peval(P, pt)
        Pdirect = Lam * t * w * D1 * D2 - r * A * B * M
        assert Pv == Pdirect
        if u != v and t > 0 and w > 0:
            rd = root_decrease(u, v, r)
            Rratio = dhdirect / (t * rd)
            assert Pv == w * t * D1 * D2 * (Lam - Rratio)
    print(f"VERIFY PASS: factored Delta_h == delta_h and cleared P identities "
          f"at {npts} exact points")

    # 2) Bernstein engine vs direct evaluation, exactly
    P_box = substitute_box(P)
    tensor, degs = to_bernstein(P_box)
    print(f"P_box degrees = {degs}, terms = {len(P_box)}")
    for _ in range(200):
        x = tuple(Q(rng.randrange(0, 1001), 1000) for _ in range(4))
        a = peval(P_box, x)
        b = bern_eval(tensor, degs, x)
        assert a == b, (x, a, b)
        # raw-coordinate cross-check
        t = x[0]
        u = U_LO + (U_HI - U_LO) * x[1]
        v = U_LO + (U_HI - U_LO) * x[2]
        r = R_LO_BOX + (R_HI_BOX - R_LO_BOX) * x[3]
        pt = (t, u, v, r)
        assert peval(P, pt) == a
    print("VERIFY PASS: Bernstein engine agrees with power basis and raw "
          "evaluation at 200 exact box points")

    # 3) root_dec formula and the t=1 identity used by the refutation note
    for _ in range(200):
        u = Q(rng.randrange(1, 300), 1000)
        v = Q(rng.randrange(1, 300), 1000)
        r = Q(rng.randrange(19, 235), 1000)
        if u == v:
            continue
        rd = root_decrease(u, v, r)
        assert rd == (u - v) * u * v / (r * (r + u) * (r + v))
        dh1 = delta_h(u, v, r, Q(1))
        A, B, w = r + u, r + v, u * v
        # Delta_h(1) = (u-v)uv/((r+u-uv)(r+v-uv)) and
        # Delta_h(1)/root_dec = r(r+u)(r+v)/((r+u-uv)(r+v-uv))
        assert dh1 == (u - v) * w / ((A - w) * (B - w))
        assert dh1 / rd == r * A * B / ((A - w) * (B - w))
    print("VERIFY PASS: root_dec and Delta_h(1) identities at 200 exact triples")

def mode_certify(lams, out_path, max_depth=60):
    parts = build_parts()
    results = []
    for Lam in lams:
        Lam = Q(Lam)
        t0 = time.time()
        P = build_P(Lam, parts)
        P_box = substitute_box(P)
        ok, nleaves, maxd, min_leaf, leaves = certify_box(P_box, max_depth=max_depth)
        dt = time.time() - t0
        rec = {
            "lambda": str(Lam),
            "ok": bool(ok),
            "leaves": nleaves,
            "max_depth": maxd,
            "min_leaf_bernstein_coef": str(min_leaf) if min_leaf is not None else None,
            "seconds": round(dt, 2),
            "box": {
                "t": ["0", "1"],
                "u": [str(U_LO), str(U_HI)],
                "v": [str(U_LO), str(U_HI)],
                "r": [str(R_LO_BOX), str(R_HI_BOX)],
            },
            "degrees_box": degrees(P_box),
            "leaf_records": [
                {
                    "box": [str(b) for b in box],
                    "min_coef": str(mn),
                    "depth": d,
                }
                for box, mn, d in leaves
            ],
        }
        results.append(rec)
        print(f"CERTIFY Lambda={Lam}: ok={ok} leaves={nleaves} max_depth={maxd} "
              f"min_leaf_coef={float(min_leaf) if min_leaf is not None else None:.3e} "
              f"({dt:.1f}s)", flush=True)
        if not ok:
            print("  FAILED to certify within depth cap", flush=True)
    if out_path:
        Path(out_path).write_text(json.dumps({"results": results}, indent=1))
        print(f"wrote {out_path}", flush=True)
    return all(r["ok"] for r in results)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("verify", "certify", "all"))
    ap.add_argument("--lam", type=str, default="3/5",
                    help="comma-separated Lambda values, e.g. '3/5,2/3'")
    ap.add_argument("--out", type=str, default="lambda_pair_certify.json")
    ap.add_argument("--max-depth", type=int, default=60)
    args = ap.parse_args()
    t0 = time.time()
    if args.mode in ("verify", "all"):
        mode_verify()
    if args.mode in ("certify", "all"):
        lams = [s.strip() for s in args.lam.split(",") if s.strip()]
        ok = mode_certify(lams, args.out, max_depth=args.max_depth)
        print("CERTIFY", "PASS" if ok else "FAIL", flush=True)
    print(f"LAMBDA PAIR POLY {args.mode} OK ({time.time() - t0:.1f}s)", flush=True)

if __name__ == "__main__":
    main()
