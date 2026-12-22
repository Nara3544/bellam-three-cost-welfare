#!/usr/bin/env python3
"""Standalone pure-stdlib zero-float exact rational replay for
general-lab/drop/README.md (count-independent scope of the first strict
profit drop exclusion; exact k=9 tests).

Strict constraints (same convention as unified-k/verify_unified.py):
- ONLY Python 3 standard library (json, pathlib, sys, fractions).
- ZERO imports from prover, breaker, wave3, or any repo module.
- ZERO floats (no float literals, no float() calls).
- Assertions always enabled (refuses to run under -O).

The exact seller/tree/adjoint machinery (Seller, diagonal_tree_eval,
eval_raw_ordered, dual_verify_J, Dual) is adapted verbatim from
unified-k/verify_unified.py, which is itself a standalone zero-float
auditor; it is re-derived here so this replay has no repo imports.

Parts:
  1. Exact odds-cap transfer chain (k=8 and k=9 constants, witness tree
     values, audited difference identities).
  2. CE-1/CE-3: the cover's inv7 water-level bound is unsound at m=8
     positive hazards and strictly load-bearing.
  3. Exact k=9 tests: raw telescoping at the nine-cost witness diagonal
     (m=8), and an exact first-strict-drop profile inside the eight-cost
     cover box and ORDER_SPLIT chamber, with exact score and adjoint
     signs (CE-2), plus the exact dual-number adjoint identity at m=8.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("replay.py MUST run with assertions enabled (never -O)")

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(200000)

REPO_ROOT = Path(__file__).resolve().parents[3]
WITNESS_JSON = REPO_ROOT / "unified-k" / "breaker" / "witnesses_k8_9_10.json"


def fmt_q(x: Q, digits: int = 12) -> str:
    """Pure-integer decimal formatting of Fraction x (truncating toward 0)."""
    sign = "-" if x < 0 else ""
    ax = -x if x < 0 else x
    scale = 10**digits
    scaled = (ax.numerator * scale) // ax.denominator
    ip, fp = divmod(scaled, scale)
    return f"{sign}{ip}.{fp:0{digits}d}"


def q_max(a: Q, b: Q) -> Q:
    return a if a >= b else b


def q_min(a: Q, b: Q) -> Q:
    return a if a <= b else b


# =============================================================================
# Exact rational dual numbers: x + y*eps, eps^2 = 0 (adapted from verify_unified.py)
# =============================================================================
class Dual:
    __slots__ = ("v", "dv")

    def __init__(self, v, dv=0) -> None:
        self.v = v if isinstance(v, Q) else Q(v)
        self.dv = dv if isinstance(dv, Q) else Q(dv)

    def __add__(self, o):
        oo = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v + oo.v, self.dv + oo.dv)

    def __radd__(self, o):
        return self + o

    def __sub__(self, o):
        oo = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v - oo.v, self.dv - oo.dv)

    def __rsub__(self, o):
        return Dual(o) - self

    def __mul__(self, o):
        oo = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v * oo.v, self.v * oo.dv + self.dv * oo.v)

    def __rmul__(self, o):
        return self * o

    def __truediv__(self, o):
        oo = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v / oo.v, (self.dv * oo.v - self.v * oo.dv) / (oo.v * oo.v))

    def __rtruediv__(self, o):
        return Dual(o) / self


# =============================================================================
# Exact finite k-cost seller in hazard-profit coordinates (adapted verbatim)
# =============================================================================
class Seller:
    def __init__(self, a, Y) -> None:
        assert len(a) == len(Y) and len(a) >= 1
        self.m = len(a)
        self.k = self.m + 1
        self.a = list(a)
        self.Y = list(Y)
        assert all(Q(0) < ai < Q(1) for ai in self.a)
        assert all(yi > Q(0) for yi in self.Y)

        self.P = [Q(1)]
        self.p = [Q(0)]
        for ai in self.a:
            self.P.append(self.P[-1] * (Q(1) - ai))
            self.p.append(self.p[-1] + ai)
        self.q = self.P[self.m]
        self.A = self.p[self.m]
        self.rho = [ai / (Q(1) - ai) for ai in self.a]

        self.c = [Q(0)] + [Q(1) - self.P[i] * self.Y[i - 1] for i in range(1, self.k)]
        for i in range(self.m):
            assert self.c[i] < self.c[i + 1], f"costs not strictly increasing: {self.c}"
        assert self.c[-1] < Q(1)

        self.F = [self.q / self.P[i] for i in range(self.k)]
        self.f = [self.q] + [self.q * self.a[i - 1] / self.P[i] for i in range(1, self.k)]
        assert sum(self.f) == Q(1)
        assert all(fi > Q(0) for fi in self.f)
        for i in range(1, self.k):
            assert self.F[i] == self.F[i - 1] + self.f[i]

        self.M = sum(self.f[i] * self.c[i] for i in range(self.k))
        self.d = self.M / self.q
        assert self.d == Q(1) / self.q - Q(1) - sum(ai * yi for ai, yi in zip(self.a, self.Y))

        self.fc_pref = [Q(0)]
        for i in range(self.k):
            self.fc_pref.append(self.fc_pref[-1] + self.f[i] * self.c[i])

    def is_ordered_Y(self) -> bool:
        return all(self.Y[i] >= self.Y[i + 1] for i in range(self.m - 1))


# =============================================================================
# Exact diagonal threshold tree T_k (adapted verbatim from verify_unified.py)
# =============================================================================
def build_tree_words(k: int):
    assert k >= 2
    words = [(), (1,)]

    def dfs(prefix, max_next):
        words.append(prefix)
        for nxt in range(max_next, 0, -1):
            dfs(prefix + (nxt,), nxt - 1)

    for i1 in range(2, k):
        dfs((i1,), i1 - 2)
    return words


def diagonal_tree_eval(a, s: Q):
    """Closed-form threshold-tree quantities on diagonal Y_1=...=Y_m=x=1-s."""
    m = len(a)
    k = m + 1
    x = Q(1) - s
    assert Q(0) < s < Q(1) and all(Q(0) < ai < Q(1) for ai in a)
    P = [Q(1)]
    p = [Q(0)]
    for ai in a:
        P.append(P[-1] * (Q(1) - ai))
        p.append(p[-1] + ai)
    q = P[m]
    A = p[m]
    rho = [ai / (Q(1) - ai) for ai in a]
    d = Q(1) / q - Q(1) - A * x
    assert d > Q(0)

    words = build_tree_words(k)
    assert len(words) == 1 + (1 << (k - 2))

    h_map = {}
    v_map = {}
    b_map = {}
    w_map = {}
    for w in words:
        if len(w) == 0:
            h_map[w] = Q(0)
            v_map[w] = Q(1)
            w_map[w] = Q(1)
            continue
        r = len(w)
        hw = Q(0)
        for t in range(r):
            prod_rho = Q(1)
            for u in range(t + 1, r):
                prod_rho *= rho[w[u] - 1]
            sign = Q(1) if (r - 1 - t) % 2 == 0 else Q(-1)
            hw += sign * P[w[t] - 1] * prod_rho
        vw = Q(1) - hw * x
        ell = w[-1]
        bw = Q(1) + p[ell - 1] - hw / P[ell - 1]
        h_map[w] = hw
        v_map[w] = vw
        b_map[w] = bw
        if r == 1:
            if ell == 1:
                assert vw == s and bw == Q(0)
            else:
                assert vw == Q(1) - P[ell - 1] * x and bw == p[ell - 1]
        else:
            assert P[ell] < hw < P[ell - 1] and bw > p[ell - 1]

    for w in sorted(words, key=len):
        if len(w) == 0:
            continue
        par = w[:-1]
        j = w[-1]
        g_edge = a[j - 1] * (Q(1) - h_map[par] / P[j])
        assert g_edge > Q(0)
        w_map[w] = w_map[par] * x * g_edge / (s + x * b_map[w])
        assert w_map[w] > Q(0)

    vals = [v_map[w] for w in words]
    assert len(set(vals)) == len(words), "Tree buyer values not strictly distinct!"

    word_set = set(words)
    c = [Q(0)] + [Q(1) - P[i] * x for i in range(1, k)]
    for w in words:
        vw = v_map[w]
        for j in range(1, k):
            is_valid = (c[j] < vw)
            child = w + (j,)
            assert is_valid == (child in word_set)
            if is_valid:
                tj = c[j] - rho[j - 1] * (vw - c[j])
                assert v_map[child] == tj

    sum_w_nr = sum(w_map[w] for w in words if len(w) > 0)
    L_k = q * sum(w_map[w] * (s + x * b_map[w]) for w in words if len(w) > 0)
    L_k_alt = q * x * (A + sum(w_map[w] * (b_map[w] - Q(1) + h_map[w]) for w in words if len(w) > 0))
    assert L_k == L_k_alt
    B_k = Q(1) + q * d * sum_w_nr
    Z_k = Q(1) + sum_w_nr
    return {
        "words": words, "h": h_map, "v": v_map, "b": b_map, "w": w_map,
        "q": q, "d": d, "L_k": L_k, "B_k": B_k, "Z_k": Z_k,
        "tau": B_k / (B_k + L_k), "K": B_k / L_k,
    }


# =============================================================================
# Exact raw ordered score and adjoint J^(k) (adapted verbatim)
# =============================================================================
def eval_raw_ordered(s: Seller, K: Q):
    m = s.m
    assert s.is_ordered_Y() and s.Y[0] < Q(1) and s.Y[-1] > Q(0)
    st_s = Q(1) - s.Y[0]
    assert K * st_s >= s.d, f"Inactive first cost: K*s={K*st_s} < d={s.d}"

    mono_ok = True
    for i in range(2, m + 1):
        xi = Q(0) if i == m else s.a[i - 1] * s.Y[i - 1]
        Di = Q(1) - s.Y[i - 1] + sum(s.a[j - 1] * s.Y[j - 1] for j in range(1, i))
        D_end = Di + xi
        sub = Q(0)
        for j in range(1, i):
            Hij = s.P[i - 1] / s.P[j]
            Gij = s.Y[j - 1] - Hij * (s.Y[i - 1] - xi)
            Dj = Q(1) - s.Y[j - 1] + sum(s.a[l - 1] * s.Y[l - 1] for l in range(1, j))
            sub += Hij * s.a[j - 1] * s.a[j - 1] * Gij / Dj
        if s.d - K * D_end * sub < Q(0):
            mono_ok = False
            break

    nodes = []
    root_n = [Q(0)] * (m + 1)
    root_np = [Q(0)] * (m + 1)
    sum_w = Q(0)

    def rec(v: Q, last_rank: int, w_node: Q):
        nonlocal sum_w
        Ev = v * s.F[last_rank - 1] - s.fc_pref[last_rank]
        assert Ev > Q(0)
        Fv = s.F[last_rank - 1]
        sh = Q(0)
        sh_d = Q(0)
        cn = [Q(0)] * last_rank
        cnp = [Q(0)] * last_rank
        for l in range(1, last_rank):
            tl = s.c[l] - s.rho[l - 1] * (v - s.c[l])
            assert tl > Q(0)
            El = tl * s.F[l - 1] - s.fc_pref[l]
            assert El > Q(0)
            wc = w_node * s.f[l] * (v - s.c[l]) / El
            sum_w += wc
            nc, npc = rec(tl, l, wc)
            cn[l] = nc
            cnp[l] = npc
            sh += s.f[l] * (v - s.c[l]) * nc
            sh_d += s.f[l] * nc - s.f[l] * (v - s.c[l]) * s.rho[l - 1] * npc
        nv = K + (sh - s.M) / Ev
        npv = ((K - nv) * Fv + sh_d) / Ev
        nodes.append((v, w_node, last_rank, nv, npv, cn, cnp))
        return nv, npv

    S_raw = Q(0)
    for i in range(1, m + 1):
        Ui = Q(1) - s.P[i - 1] * s.Y[i - 1]
        Ei = Ui * s.F[i - 1] - s.fc_pref[i]
        assert Ei > Q(0)
        wi = s.f[i] * (Q(1) - s.c[i]) / Ei
        sum_w += wi
        ni, npi = rec(Ui, i, wi)
        root_n[i] = ni
        root_np[i] = npi
        S_raw += s.f[i] * (Q(1) - s.c[i]) * ni

    J_list = []
    W_list = []
    for j in range(1, m + 1):
        t1 = root_n[j]
        t2 = sum_w
        t3 = ((Q(1) - s.c[j]) / (Q(1) - s.a[j - 1])) * root_np[j]
        for (vw, ww, lr, nw, _npw, cn, cnp) in nodes:
            if lr > j:
                t1 += ww * cn[j]
                t2 += ww * (K - nw)
                t3 += ww * ((vw - s.c[j]) / (Q(1) - s.a[j - 1])) * cnp[j]
        J_list.append(t1 + t2 - t3)
        W_list.append(s.a[j - 1] * s.Y[j - 1])

    sum_WJ = sum(w * j for w, j in zip(W_list, J_list))
    dS_ds = -(s.q / (Q(1) - st_s)) * sum_WJ
    dS_dR = [
        (s.q / (s.Y[r] / s.Y[r - 1])) * sum(W_list[i] * J_list[i] for i in range(r, m))
        for r in range(1, m)
    ]
    return S_raw, J_list, sum_WJ, dS_dR, dS_ds, mono_ok


def dual_verify_J(s: Seller, K: Q, J_list) -> None:
    """Independently verify dS_raw/dY_j == q * a_j * J_j^(k) via exact Dual numbers."""
    m = s.m
    for j_diff in range(m):
        Yd = [Dual(s.Y[i], Q(1) if i == j_diff else Q(0)) for i in range(m)]
        cd = [Dual(0)] + [Q(1) - s.P[i] * Yd[i - 1] for i in range(1, m + 1)]
        Md = Dual(0)
        for i in range(s.k):
            Md = Md + s.f[i] * cd[i]

        def rec_d(vd, max_rank):
            Ev = Dual(0)
            for l in range(max_rank + 1):
                Ev = Ev + s.f[l] * (vd - cd[l])
            sh = Dual(0)
            for l in range(1, max_rank + 1):
                tl = cd[l] - s.rho[l - 1] * (vd - cd[l])
                sh = sh + s.f[l] * (vd - cd[l]) * rec_d(tl, l - 1)
            return Dual(K) + (sh - Md) / Ev

        Sd = Dual(0)
        for i in range(1, m + 1):
            Ui = Q(1) - s.P[i - 1] * Yd[i - 1]
            Sd = Sd + s.f[i] * (Q(1) - cd[i]) * rec_d(Ui, i - 1)
        assert Sd.dv == s.q * s.a[j_diff] * J_list[j_diff], (j_diff, Sd.dv, s.q * s.a[j_diff] * J_list[j_diff])


# =============================================================================
# Part 1: exact odds-cap transfer chain
# =============================================================================
def part1_odds_chain(wit) -> dict:
    print("=== Part 1: exact odds-cap transfer chain ===")
    K0 = Q(204903, 45097)
    Kw = Q(45436146362329342, 10**16)
    Kp = Q(454362, 100000)
    U8 = Q(wit["8"]["tau_upper_hi_str"])
    U9old = Q(wit["9"]["tau_upper_hi_str"])
    U10 = Q(wit["10"]["tau_upper_hi_str"])
    # Improved nine-cost feasible upper witness (nine-lab/local-sharp/NINE_LOCAL.md)
    U9new = Q(
        8175668239069014854613409629559547932914478684938624341724290736013255,
        10**70,
    )
    Kw9 = Q(44814591370690667, 10**16)
    # 55-decimal eight-cost enclosure (eight-lab/order-split-witness-cap/README.md §5)
    g8lo = Q(8196122808638203740766950262248028729147701039549613172, 10**55)
    g8hi = Q(8196122808638203740766950262248028729147701039549613173, 10**55)

    # (a) audited eight-cost chain and difference identities
    assert K0 < U8 / (1 - U8) < Kw < Kp < Q(568, 125) < Q(91, 20)
    assert Kw - U8 / (1 - U8) == Q(164884423310297, 28185581115028035000000000000000)
    assert Kp - Kw == Q(26818835329, 5000000000000000)
    assert Q(82224, 100000) - Kp / (1 + Kp) == Q(4551909, 1732381250)
    print("  PASS (a) K0 < U8/(1-U8) < Kw < K+ < 568/125 < 91/20; audited differences exact")
    print(f"       K0={fmt_q(K0,15)}  U8/(1-U8)={fmt_q(U8/(1-U8),15)}  Kw={fmt_q(Kw,15)}  K+={fmt_q(Kp,15)}")

    # (b) the milestone cap K0 does NOT cover the actual eight-cost odds
    assert K0 < g8lo / (1 - g8lo) < g8hi / (1 - g8hi) < Kw
    print(f"  PASS (b) K0 < kappa_8 < Kw strictly (55-decimal enclosure; exact gap")
    print(f"       g8hi/(1-g8hi)-g8lo/(1-g8lo) > 0 asserted, ~10^-55, invisible at 25 digits):")
    print(f"       milestone cap K0={fmt_q(K0,15)} is insufficient at k=8 actual odds")

    # (c) exact witness tree values (feasible instances => gamma_k <= tree value)
    rec8, rec9 = wit["8"], wit["9"]
    a8 = [Q(x) for x in rec8["a_str"]]
    info8 = diagonal_tree_eval(a8, Q(rec8["s_str"]))
    assert info8["tau"] < U8 and info8["K"] < Kw
    a9 = [Q(x) for x in rec9["a_str"]]
    x9 = Q(rec9["x_str"])
    s9 = Q(rec9["s_str"])
    info9 = diagonal_tree_eval(a9, s9)
    K9w = info9["K"]
    assert info9["tau"] < U9old and K9w < Kw9
    print(f"  PASS (c) k=8 witness tree: tau={fmt_q(info8['tau'],18)} < U8, K={fmt_q(info8['K'],15)} < Kw")
    print(f"       k=9 witness tree (m=8, {len(info9['words'])} words): tau={fmt_q(info9['tau'],18)} < U9old,")
    print(f"       K9w={fmt_q(K9w,15)} < Kw9={fmt_q(Kw9,15)} (gap {fmt_q(Kw9-K9w,20)})")

    # (d) nine-cost caps: improved witness beats the old one; all below Kw9 < Kw < K+
    assert U9new < U9old
    assert U9new / (1 - U9new) < Kw9
    assert U9old / (1 - U9old) < Kw9
    assert U10 / (1 - U10) < Kw9
    assert Kw9 < Kw < Kp < Q(91, 20)
    print(f"  PASS (d) U9new < U9old; U9new/(1-U9new)={fmt_q(U9new/(1-U9new),15)} < Kw9;")
    print(f"       U10/(1-U10)={fmt_q(U10/(1-U10),15)} < Kw9 < Kw < K+ < 91/20")

    # (e) nine-cost diagonal candidate chamber lies strictly inside the cover box
    assert Q(9, 25) > Q(1, 8) and Q(79, 100) < Q(9, 5)
    assert Q(1, 50) > 0 and Q(113, 500) < 4
    assert Q(3, 10) < 1 and Kw9 < Q(91, 20)
    print("  PASS (e) k=9 candidate chamber A in [9/25,79/100], r in [1/50,113/500], a_i<3/10")
    print("       lies strictly inside cover box A in (1/8,9/5), r in (0,4), u in [0,1); Kw9 < 91/20")

    print("  CONCLUSION: for every k >= 9, gamma_k < U9new (k=9 improved feasible witness;")
    print("  k >= 10 by strict decrease of gamma_k, continuous/ADJACENT.md, inherited), hence")
    print(f"  kappa_k < U9new/(1-U9new) = {fmt_q(U9new/(1-U9new),15)} < Kw9 < Kw < K+ < 91/20.")
    print("  The witness-cap odds initializer K+ = 454362/100000 therefore transfers")
    print("  count-independently to every k >= 9 (given the inherited strict decrease).")
    return {"a9": a9, "x9": x9, "s9": s9, "info9": info9, "K9w": K9w, "Kw9": Kw9,
            "Kp": Kp, "Kw": Kw, "U9new": U9new, "g8lo": g8lo}


# =============================================================================
# Part 2: CE-1 / CE-3 -- inv7 unsound and load-bearing at m = 8
# =============================================================================
def inv_count_cpp(m: int, A0: Q, u: Q, b: Q = Q(0)) -> Q:
    """Exact rational mirror of the cover's inv7 (verify_order_split_witness_cap.cpp:58).

    C++ (m=7): t0=A.l/7; if u>t0.h { t1=pos(A.l-u)/6; if b>t1.h {
    t2=pos(A.l-u-b)/5; return 1/((1-u)(1-b)(1-t2)^5) }
    return 1/((1-u)(1-t1)^6) } return 1/(1-t0)^7.
    Generalized to m coordinates: divisors m, m-1, m-2; powers m, m-1, m-2.
    With exact rationals all comparisons are exact (no interval ambiguity).
    """
    if b > u:
        u, b = b, u
    t0 = A0 / m
    if u > t0:
        t1 = q_max(Q(0), A0 - u) / (m - 1)
        if b > t1:
            t2 = q_max(Q(0), A0 - u - b) / (m - 2)
            return Q(1) / ((1 - u) * (1 - b) * (1 - t2) ** (m - 2))
        return Q(1) / ((1 - u) * (1 - t1) ** (m - 1))
    return Q(1) / (1 - t0) ** m


def exp_taylor_lower(x: Q, deg: int) -> Q:
    """Degree-deg Taylor partial sum of exp(x); a lower bound for x >= 0."""
    assert x >= 0
    s = Q(1)
    term = Q(1)
    for i in range(1, deg + 1):
        term *= x / i
        s += term
    return s


def part2_inv7() -> None:
    print("=== Part 2: CE-1/CE-3 -- the cover's inv7 bound at m=8 positive hazards ===")
    # CE-1a: no floors. inv7(A0=4/5) vs the true m=8 minimum (8 equal hazards).
    A0 = Q(4, 5)
    inv7 = inv_count_cpp(7, A0, Q(0))
    inv8 = inv_count_cpp(8, A0, Q(0))
    true8 = Q(1) / (1 - A0 / 8) ** 8  # explicit 8-vector a_i = 1/10, sum = 4/5 >= A0
    assert inv8 == true8
    assert true8 < inv7, "inv7 is NOT a lower bound on 1/q at m=8"
    # integer cross-check: (10/9)^8 < (35/31)^7  <=>  10^8*31^7 < 9^8*35^7
    assert 10**8 * 31**7 < 9**8 * 35**7
    assert inv7 == Q(35, 31) ** 7 and true8 == Q(10, 9) ** 8
    print(f"  CE-1a PASS: inv7(4/5) = (35/31)^7 = {fmt_q(inv7,15)}")
    print(f"       true m=8 vector (a_i=1/10): 1/q = (10/9)^8 = {fmt_q(true8,15)} < inv7")
    print(f"       integer check 10^8*31^7 = {10**8*31**7} < 9^8*35^7 = {9**8*35**7}")
    print("       => inv7 is UNSOUND as a lower bound on 1/q when m=8 positive hazards exist")

    # CE-1b: with floors, mirroring cover call sites inv7(A, u, b).
    A0f, uf, bf = Q(1), Q(1, 2), Q(1, 4)
    inv7f = inv_count_cpp(7, A0f, uf, bf)
    inv8f = inv_count_cpp(8, A0f, uf, bf)
    t = (A0f - uf - bf) / 6
    vec = [uf, bf] + [t] * 6  # explicit m=8 vector, sum = 1 >= A0f, floors respected
    assert sum(vec) == A0f
    true1q = Q(1)
    for ai in vec:
        true1q /= (1 - ai)
    assert true1q < inv7f, "floored inv7 also unsound at m=8"
    assert inv8f == true1q
    print(f"  CE-1b PASS: inv7(1, 1/2, 1/4) = {fmt_q(inv7f,15)}")
    print(f"       true m=8 vector [1/2,1/4,1/24 x6]: 1/q = {fmt_q(true1q,15)} < inv7 (unsound)")

    # CE-3a: inv8 is strictly weaker than inv7 at the same inputs.
    assert inv8 < inv7 and inv8f < inv7f
    print(f"  CE-3a PASS: inv8 < inv7 strictly: {fmt_q(inv8,15)} < {fmt_q(inv7,15)} (A0=4/5);")
    print(f"       floored: {fmt_q(inv8f,15)} < {fmt_q(inv7f,15)}")

    # CE-3b: inv7 exceeds the count-free exp bound used in the same max() -- load-bearing.
    # Cover line 100: t = max(exp1(A.l-u.l)/(1-u.l), inv7(A,u.l)).
    expb = exp_taylor_lower(A0, 10) / (1 - Q(0))  # exp1 is the degree-10 Taylor sum
    assert inv7 > expb
    print(f"  CE-3b PASS: inv7(4/5) = {fmt_q(inv7,15)} > degree-10 Taylor lower bound of")
    print(f"       exp(A-u)/(1-u) = {fmt_q(expb,15)} => the count-specific refinement is")
    print("       load-bearing in the cover's max(), not cosmetic")
    print("  CONCLUSION: at k=9 (m <= 8 positive ranks) every cover test using inv7 as a")
    print("  lower bound on 1/q is unsound; inv8 is strictly weaker, so the k=8 cover")
    print("  cannot be reused at k=9 without a rerun. (Open computation, not asserted here.)")


# =============================================================================
# Part 3: exact k=9 tests of the drop machinery
# =============================================================================
def part3_k9(d: dict) -> None:
    print("=== Part 3: exact k=9 (m=8) tests of the first-drop machinery ===")
    a9, x9, s9, info9, K9w = d["a9"], d["x9"], d["s9"], d["info9"], d["K9w"]
    Kw9, Kp, g8lo = d["Kw9"], d["Kp"], d["g8lo"]
    B9, L9 = info9["B_k"], info9["L_k"]

    # 3a: raw telescoping identity at the nine-cost witness diagonal (m=8).
    # verify_unified.py check (b) stops at k=8; this extends it to k=9 exactly.
    sel9 = Seller(a9, [x9] * 8)
    for K in (K9w, K9w + Q(1, 10**6), Q(9, 2)):
        S_raw, J, swj, dR, ds, mono = eval_raw_ordered(sel9, K)
        assert mono
        assert (Q(1) - S_raw) == (B9 - K * L9), "telescoping identity failed at k=9"
        if K == K9w:
            assert S_raw == Q(1)
        print(f"  3a PASS K={fmt_q(K,12)}: S_raw={fmt_q(S_raw,12)} mono=True "
              f"1-S_raw == B9-K*L9 exactly" + (" (S_raw == 1 at own odds)" if K == K9w else ""))

    # 3b: CE-2 -- exact k=9 first-strict-drop profile inside the k=8 cover box
    # and the ORDER_SPLIT chamber, with exact score and adjoint signs.
    j = 3
    drop = Q(1, 1000)
    Y = [x9, x9] + [x9 - drop] * 6  # Y_1=Y_2=x > Y_3=...=Y_8: first strict drop at j=3
    sel = Seller(a9, Y)
    assert sel.is_ordered_Y()
    assert sel.Y[0] == sel.Y[1] == x9 and sel.Y[2] == x9 - drop < x9
    K_ce = K9w + Q(1, 100)
    # in-gap odds: above the k=9 witness own odds (>= K_D^(9)), below the actual
    # k=8 odds enclosure and below the cover cap K+.
    assert K9w < K_ce < g8lo / (1 - g8lo)
    assert K_ce < Kp
    S_raw, J, swj, dR, ds, mono = eval_raw_ordered(sel, K_ce)
    assert mono
    assert S_raw > Q(1), "CE-2 profile should violate S>1 at K_ce"
    Jj = J[j - 1]
    sumpre = sum(a9[i] * J[i] for i in range(j - 1))
    print(f"  CE-2 profile: m=8, first strict drop at j={j}, drop={fmt_q(drop,6)}, "
          f"K = K9w + 1/100 = {fmt_q(K_ce,15)}")
    print(f"       S_raw = {fmt_q(S_raw,12)} > 1 exactly (numerator {S_raw.numerator.bit_length()} bits)")
    print(f"       K in (K9w, kappa_8 enclosure) and K < K+ = {fmt_q(Kp,8)}: in-gap, below cover cap")
    print(f"       pointwise adjoints: J_{j} = {fmt_q(Jj,8)} (>0: {Jj>0}), "
          f"sum_{{i<{j}}} a_i J_i = {fmt_q(sumpre,8)} (<0: {sumpre<0})")
    # chamber membership (ORDER_SPLIT inputs), all exact
    A = sum(a9)
    r = Q(1) / x9 - 1
    P = sum(a9[: j - 1])
    h = drop / x9
    b = a9[j - 1]
    assert Q(1, 8) < A < Q(9, 5) and 0 < r < 4
    assert Q(3, 100) * (1 + r) < P < Q(17, 100) * (1 + r)
    assert h <= Q(3, 20)
    print(f"       chamber: A={fmt_q(A,8)} in (1/8,9/5), r={fmt_q(r,8)} in (0,4),")
    print(f"       P={fmt_q(P,8)} in (.03(1+r)={fmt_q(Q(3,100)*(1+r),8)}, "
          f".17(1+r)={fmt_q(Q(17,100)*(1+r),8)}), h={fmt_q(h,8)} <= 3/20, b={fmt_q(b,8)}")
    print("       => k=9 first-drop configurations populate the k=8 certified box and chamber;")
    print("       the k=8 rejection of that box does not transfer (it used m<=7 arithmetic, CE-1).")

    # 3c: same profile at the witness own odds: the drop lowers the score below 1.
    S0, J0, swj0, dR0, ds0, mono0 = eval_raw_ordered(sel, K9w)
    assert mono0 and S0 < Q(1)
    print(f"  3c PASS at K=K9w: S_raw={fmt_q(S0,12)} < 1 (drop hurts at own odds), mono=True")

    # 3d: exact dual-number adjoint identity at m=8 with a strict drop
    # (the algebraic core of ORDER_ROWS: dS_raw/dY_j == q*a_j*J_j).
    dual_verify_J(sel, K_ce, J)
    print("  3d PASS: dual-number adjoint identity dS/dY_j == q*a_j*J_j exact at m=8")
    print("       with a first strict drop (ORDER_ROWS algebraic core is count-independent)")


# =============================================================================
def main() -> None:
    wit = json.loads(WITNESS_JSON.read_text())["exact_verified_witnesses"]
    d = part1_odds_chain(wit)
    part2_inv7()
    part3_k9(d)
    print("=== ALL PARTS PASS ===")
    print("Scope: exact rational point checks only. No interval cover was run; no claim")
    print("that the k=8 order-split cover passes or fails at k=9 is made here.")


if __name__ == "__main__":
    main()
