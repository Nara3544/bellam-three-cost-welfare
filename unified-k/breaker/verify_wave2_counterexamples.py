#!/usr/bin/env python3
"""Standalone pure-stdlib exact rational verifier for unified-k/breaker/wave2_counterexamples.json.

Uses ONLY Python standard library (fractions.Fraction, json, pathlib, sys).
NO numpy, NO scipy, NO floating-point comparisons in assertions. Run without -O.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction as Q
from pathlib import Path
from typing import List, Tuple

if not __debug__:
    raise RuntimeError("Run with assertions enabled (never -O)")

sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import canonical_k as ck  # noqa: E402
import verify_counterexamples as vc  # noqa: E402


class Dual:
    """Exact rational dual number a + b * eps, eps^2 = 0."""

    __slots__ = ("v", "dv")

    def __init__(self, v: Q, dv: Q = Q(0)):
        self.v = v if isinstance(v, Q) else Q(v)
        self.dv = dv if isinstance(dv, Q) else Q(dv)

    def __add__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v + o.v, self.dv + o.dv)

    def __radd__(self, o):
        return self + o

    def __sub__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v - o.v, self.dv - o.dv)

    def __rsub__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return o - self

    def __mul__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v * o.v, self.v * o.dv + self.dv * o.v)

    def __rmul__(self, o):
        return self * o

    def __truediv__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v / o.v, (self.dv * o.v - self.v * o.dv) / (o.v * o.v))

    def __rtruediv__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return o / self


def exact_raw_and_J(s: ck.ExactSeller, K: Q) -> Tuple[Q, List[Q], Q, List[Q], Q]:
    """Exact Fraction Theorem 2 eq. (5) evaluation on the ordered contact cone C_k.

    Returns (S_raw, J_list, sum_WJ, dS_dR_list, dS_ds).
    Asserts strict positivity of all node denominators E(v_w) and active first cost K*s > d.
    """
    m = s.m
    assert s.is_ordered_Y() and s.Y[0] < 1 and s.Y[-1] > 0
    st_s = 1 - s.Y[0]
    assert K * st_s > s.d, f"First cost not strictly active: K*s={K*st_s} <= d={s.d}"
    rho = [ai / (1 - ai) for ai in s.a]

    nodes = []
    root_n = [Q(0)] * (m + 1)
    root_np = [Q(0)] * (m + 1)
    sum_w = Q(0)

    def rec(v: Q, last_rank: int, w_node: Q) -> Tuple[Q, Q]:
        nonlocal sum_w
        assert v > 0
        Ev = v * s.F[last_rank - 1] - s._fc_pref[last_rank]
        assert Ev > 0
        Fv = s.F[last_rank - 1]
        sh = Q(0)
        sh_d = Q(0)
        cn = [Q(0)] * last_rank
        cnp = [Q(0)] * last_rank
        for l in range(1, last_rank):
            tl = s.c[l] - rho[l - 1] * (v - s.c[l])
            assert tl > 0
            El = tl * s.F[l - 1] - s._fc_pref[l]
            assert El > 0
            wc = w_node * s.f[l] * (v - s.c[l]) / El
            sum_w += wc
            nc, npc = rec(tl, l, wc)
            cn[l] = nc
            cnp[l] = npc
            sh += s.f[l] * (v - s.c[l]) * nc
            sh_d += s.f[l] * nc - s.f[l] * (v - s.c[l]) * rho[l - 1] * npc
        nv = K + (sh - s.M) / Ev
        npv = ((K - nv) * Fv + sh_d) / Ev
        nodes.append((v, w_node, last_rank, nv, npv, cn, cnp))
        return nv, npv

    S_raw = Q(0)
    for i in range(1, m + 1):
        Ui = 1 - s.P[i - 1] * s.Y[i - 1]
        assert Ui > 0
        Ei = Ui * s.F[i - 1] - s._fc_pref[i]
        assert Ei > 0
        wi = s.f[i] * (1 - s.c[i]) / Ei
        sum_w += wi
        ni, npi = rec(Ui, i, wi)
        root_n[i] = ni
        root_np[i] = npi
        S_raw += s.f[i] * (1 - s.c[i]) * ni

    J_list: List[Q] = []
    W_list: List[Q] = []
    for j in range(1, m + 1):
        t1 = root_n[j]
        t2 = sum_w
        t3 = ((1 - s.c[j]) / (1 - s.a[j - 1])) * root_np[j]
        for (vw, ww, lr, nw, _npw, cn, cnp) in nodes:
            if lr > j:
                t1 += ww * cn[j]
                t2 += ww * (K - nw)
                t3 += ww * ((vw - s.c[j]) / (1 - s.a[j - 1])) * cnp[j]
        J_list.append(t1 + t2 - t3)
        W_list.append(s.a[j - 1] * s.Y[j - 1])

    sum_WJ = sum(w * j for w, j in zip(W_list, J_list))
    dS_ds = -s.q / (1 - st_s) * sum_WJ
    dS_dR = [
        s.q / (s.Y[r] / s.Y[r - 1]) * sum(W_list[i] * J_list[i] for i in range(r, m))
        for r in range(1, m)
    ]
    return S_raw, J_list, sum_WJ, dS_dR, dS_ds


def exact_dual_J_check(s: ck.ExactSeller, K: Q, J_list: List[Q]) -> None:
    """Cross-check dS_raw / dY_j == q * a_j * J_j^(k) using exact Fraction dual numbers."""
    m = s.m
    for j_diff in range(m):
        Yd = [Dual(s.Y[i], Q(1) if i == j_diff else Q(0)) for i in range(m)]
        cd = [Dual(0)] + [1 - s.P[i] * Yd[i - 1] for i in range(1, m + 1)]
        Md = sum(s.f[i] * cd[i] for i in range(s.k))

        def rec_d(vd: Dual, max_rank: int) -> Dual:
            Ev = sum(s.f[l] * (vd - cd[l]) for l in range(max_rank + 1))
            sh = Dual(0)
            for l in range(1, max_rank + 1):
                rho = s.a[l - 1] / (1 - s.a[l - 1])
                tl = cd[l] - rho * (vd - cd[l])
                sh = sh + s.f[l] * (vd - cd[l]) * rec_d(tl, l - 1)
            return K + (sh - Md) / Ev

        Sd = Dual(0)
        for i in range(1, m + 1):
            Ui = 1 - s.P[i - 1] * Yd[i - 1]
            Sd = Sd + s.f[i] * (1 - cd[i]) * rec_d(Ui, i - 1)
        assert Sd.dv == s.q * s.a[j_diff] * J_list[j_diff], (j_diff, Sd.dv, s.q * s.a[j_diff] * J_list[j_diff])


def verify_thm4_3_fails(J_list: List[Q], sum_WJ: Q) -> Tuple[bool, bool, bool]:
    m = len(J_list)
    last_pos = J_list[-1] > 0
    no_drop = all(
        not (J_list[i1] > 0 and J_list[i2] <= 0)
        for i1 in range(m)
        for i2 in range(i1 + 1, m)
    )
    sum_clause = True
    if sum_WJ >= 0 and any(J_list[r] <= 0 for r in range(1, m)):
        sum_clause = J_list[0] < 0
    assert not (last_pos and no_drop and sum_clause), f"Theorem 4(3) unexpectedly passed: J={J_list}, sum_WJ={sum_WJ}"
    return last_pos, no_drop, sum_clause


def exact_diag_mono_tree_ub(a_q: List[Q], K_q: Q, yL: Q, yR: Q) -> Q | None:
    """Exact pure-Fraction upper bound on S(a, (y,...,y); K) for ALL y in [yL, yR] subset (0, 1).

    First proves raw monotonicity n_K == n_raw on [0, c_m(y)] simultaneously for all y in [yL, yR]
    via the universal rational derivative bound (0 <= n_K'(t) <= K F(t) / E(t)).
    Then bounds the exact diagonal threshold-tree recursion n_w(y) over [yL, yR] by interval arithmetic.
    """
    m = len(a_q)
    assert 0 < yL <= yR < 1
    P = [Q(1)]
    p = [Q(0)]
    for ai in a_q:
        P.append(P[-1] * (1 - ai))
        p.append(p[-1] + ai)
    q = P[m]
    A = p[m]
    Fbar = [Q(1) / Pi for Pi in P]
    w_wt = [Q(1)] + [ai / Pi for ai, Pi in zip(a_q, P[1:])]
    # Note c_i(y) = 1 - P_i * y in [c_L[i], c_R[i]] with c_L[i] = 1 - P_i*yR, c_R[i] = 1 - P_i*yL.
    c_L = [Q(0)] + [1 - P[i] * yR for i in range(1, m + 1)]
    c_R = [Q(0)] + [1 - P[i] * yL for i in range(1, m + 1)]
    assert all(c_L[i] > 0 for i in range(1, m + 1))
    d_L = Q(1) / q - 1 - A * yR
    d_R = Q(1) / q - 1 - A * yL
    assert d_L > 0
    # Require first cost strictly active for ALL y in [yL, yR]: s(y) >= 1 - yR > d_R / K_q.
    if 1 - yR <= d_R / K_q:
        return None
    wc_R_pref = [Q(0)]
    wc_L_pref = [Q(0)]
    for i in range(m + 1):
        wc_R_pref.append(wc_R_pref[-1] + w_wt[i] * c_R[i])
        wc_L_pref.append(wc_L_pref[-1] + w_wt[i] * c_L[i])

    def e_lower(t: Q) -> Q:
        best = Q(0)
        for r in range(m + 1):
            val = t * Fbar[r] - wc_R_pref[r + 1]
            if val > best:
                best = val
        return best

    # Verify universal monotonicity bound on every segment j = 2..m for all y in [yL, yR]
    # Note: on the diagonal, (u - c_i) F_i is strictly decreasing in i for u > c_{j-1}?
    # Wait: check! On segment j (c_{j-1} < u <= c_j), for i < j:
    #   (u - c_i) F_i - (u - c_{i+1}) F_{i+1} = F_{i+1} (c_{i+1} - 1) - F_i (c_i - 1) - (F_{i+1} - F_i) u
    #   = (q * y - q * y) - f_{i+1} u = -f_{i+1} u < 0?
    #   WAIT: check sign! (u - c_i) F_i = u F_i - F_i + q y. So (u - c_{i+1}) F_{i+1} - (u - c_i) F_i = (u - 1) f_{i+1} < 0!
    #   Yes! Because u <= c_j < 1, (u - c_i) F_i is STRICTLY decreasing in i, so NO bypasses exist anywhere on (0, 1)!
    for j in range(2, m + 1):
        eR = Fbar[j - 1] * c_R[j] - wc_L_pref[j]
        pen = Q(0)
        for i in range(1, j):
            rho_i = a_q[i - 1] / (1 - a_q[i - 1])
            t_hi = (1 + rho_i) * c_R[i] - rho_i * c_L[j - 1]
            if t_hi <= d_L / K_q:
                continue
            t_lo = (1 + rho_i) * c_L[i] - rho_i * c_R[j]
            if t_lo <= 0:
                return None
            et = e_lower(t_lo)
            if et <= 0:
                return None
            pen += w_wt[i] * (c_R[j] - c_L[i]) * (Fbar[i] - Fbar[i - 1]) * K_q / et
        if Fbar[j - 1] * d_L - eR * pen < 0:
            return None

    # Exact diagonal tree interval recursion (valid since n_K == n_raw everywhere on [0, c_m(y)]!)
    def node_ub(h_u: Q, max_rank: int, is_root: bool) -> Q:
        # We compute n_w_hi for child w with h_w, using exact formula:
        #   n_w(y) = K + (sum_l g_{w,l} n_{(w,l)}(y) - d(y)/y) / (1/y - 1 + b_w).
        raise NotImplementedError

    def rec_bounds(h_c: Q, l_idx: int, is_root: bool) -> Tuple[Q, Q]:
        # Returns (n_lo, n_hi) for node with h_c, last rank l_idx.
        b_c = Q(1) + p[l_idx - 1] - h_c / P[l_idx - 1]
        cmax = l_idx - 2 if is_root else l_idx - 1
        sh_lo = Q(0)
        sh_hi = Q(0)
        for l_ch in range(1, cmax + 1):
            al = a_q[l_ch - 1]
            rhol = al / (1 - al)
            h_ch = P[l_ch - 1] - rhol * h_c
            g_edge = al * (Q(1) - h_c / P[l_ch])
            assert g_edge > 0
            cl, ch = rec_bounds(h_ch, l_ch, False)
            sh_lo += g_edge * cl
            sh_hi += g_edge * ch
        # d(y) / y = (1/q - 1) / y - A is strictly decreasing in y
        d_over_y_lo = (Q(1) / q - 1) / yR - A
        d_over_y_hi = (Q(1) / q - 1) / yL - A
        num_lo = sh_lo - d_over_y_hi
        num_hi = sh_hi - d_over_y_lo
        den_lo = Q(1) / yR - 1 + b_c
        den_hi = Q(1) / yL - 1 + b_c
        assert den_lo > 0 and den_hi >= den_lo
        n_lo = K_q + (num_lo / den_hi if num_lo >= 0 else num_lo / den_lo)
        n_hi = K_q + (num_hi / den_lo if num_hi >= 0 else num_hi / den_hi)
        return n_lo, n_hi

    S_hi = Q(0)
    S_lo = Q(0)
    for i in range(1, m + 1):
        n_lo_i, n_hi_i = rec_bounds(P[i - 1], i, True)
        S_lo += q * a_q[i - 1] * yL * n_lo_i
        S_hi += q * a_q[i - 1] * yR * n_hi_i
    assert S_lo <= S_hi
    return S_hi


def exact_sup_diag_ub_fast(
    a_q: List[Q], K_q: Q, upper_target: Q, allow_above_1: bool = True, max_iters: int = 800
) -> Tuple[bool, Q, Q, int]:
    """Hybrid pure-Fraction branch-and-bound: uses exact_diag_mono_tree_ub on narrow monotone intervals
    in (0, 1) and falls back to vc.exact_diag_ub_on_interval everywhere else (incl. >= 1).
    """
    import heapq
    m = len(a_q)
    P = [Q(1)]
    for ai in a_q:
        P.append(P[-1] * (1 - ai))
    sum_a = sum(a_q)
    hi_end = Q(1) / P[1] if allow_above_1 else Q(1)
    y_eps = min(Q(1, 1000), upper_target / (2 * sum_a * K_q))
    if m >= 3:
        # Guard: on (0, y_eps], ensure n_K(c_{m-1}) <= K holds unconditionally via a_1*y_eps*K <= d(y_eps)
        d_eps = (Q(1) / P[-1] - 1) - sum_a * y_eps
        assert a_q[0] * y_eps * K_q <= d_eps, f"small-y_eps tail guard failed for m={m}: {a_q[0]*y_eps*K_q} > {d_eps}"
    max_done_ub = sum_a * K_q * y_eps

    best_lo = Q(0)
    for fr in (Q(1, 2), Q(4, 5), Q(86, 100), Q(875, 1000), Q(877, 1000), Q(90, 100), Q(95, 100)):
        if fr >= hi_end:
            continue
        sp = ck.ExactSeller.from_aY(a_q, [fr] * m)
        lo_p = ck.ExactCanonicalEnv(sp, K_q).score_interval(tol=Q(1, 10**6), max_splits=80)[0]
        if lo_p > best_lo:
            best_lo = lo_p

    def bound_seg(yL: Q, yR: Q, n_pts: int) -> Q | None:
        ub1 = vc.exact_diag_ub_on_interval(a_q, K_q, yL, yR, n_pts=n_pts)
        if ub1 is not None and ub1 < upper_target:
            return ub1
        if yR < 1 and (yR - yL) <= Q(1, 50):
            ub2 = exact_diag_mono_tree_ub(a_q, K_q, yL, yR)
            if ub2 is not None and (ub1 is None or ub2 < ub1):
                return ub2
        return ub1

    init_pts = [y_eps]
    for fr in (Q(1, 4), Q(1, 2), Q(7, 10), Q(8, 10), Q(85, 100), Q(87, 100), Q(89, 100), Q(92, 100), Q(96, 100), Q(1)):
        pt = y_eps + (hi_end - y_eps) * fr
        if pt > init_pts[-1]:
            init_pts.append(pt)
    if allow_above_1 and Q(1) > y_eps and Q(1) < hi_end and Q(1) not in init_pts:
        init_pts.append(Q(1))
        init_pts.sort()

    heap = []
    for yL, yR in zip(init_pts, init_pts[1:]):
        ub = bound_seg(yL, yR, 14)
        heapq.heappush(heap, (-(Q(10**6) if ub is None else ub), yL, yR, 1 if ub is None else 0))

    splits = 0
    while heap and splits < max_iters:
        neg_ub, yL, yR, is_none = heapq.heappop(heap)
        ub = -neg_ub
        if not is_none and ub < upper_target:
            final_ub = max(max_done_ub, ub)
            assert best_lo <= final_ub
            return (True, final_ub, best_lo, splits)
        if not is_none and ub < best_lo + Q(1, 10**6):
            final_ub = max(max_done_ub, ub)
            assert best_lo <= final_ub
            return (False, final_ub, best_lo, splits)
        mid = (yL + yR) / 2
        for sa, sb in ((yL, mid), (mid, yR)):
            sub_ub = bound_seg(sa, sb, 14)
            heapq.heappush(heap, (-(Q(10**6) if sub_ub is None else sub_ub), sa, sb, 1 if sub_ub is None else 0))
        splits += 1

    final_ub = max(max_done_ub, -heap[0][0] if heap else max_done_ub)
    assert best_lo <= final_ub
    return (final_ub < upper_target, final_ub, best_lo, splits)


def main() -> None:
    data = json.loads((HERE / "wave2_counterexamples.json").read_text())
    n_pass = 0
    for key, rec in data.items():
        if rec.get("kind") == "peak_check":
            K_q = Q(rec["K"])
            a_q = [Q(x) for x in rec["a"]]
            Y0 = [Q(x) for x in rec["Y_orig"]]
            Yp = [Q(x) for x in rec["Y_peak_approx"]]
            for tag, Y_q in (("orig", Y0), ("peak", Yp)):
                s = ck.ExactSeller.from_aY(a_q, Y_q)
                lo, hi, terms = ck.ExactCanonicalEnv(s, K_q).score_interval(tol=Q(0), max_splits=60)
                assert lo == hi > 1 and terms[0][1] > 0
                S_raw, J_list, sum_WJ, dS_dR, dS_ds = exact_raw_and_J(s, K_q)
                assert S_raw == lo == hi
                exact_dual_J_check(s, K_q, J_list)
                if tag == "peak":
                    assert all(abs(jj) < Q(1, 10**7) for jj in J_list), J_list
                    assert abs(dS_ds) < Q(1, 10**8) and abs(dS_dR[0]) < Q(1, 10**8)
                print(
                    f"[PASS PEAK {tag}] {key}: S_zw={float(lo):.15f} "
                    f"J={[float(x) for x in J_list]} dS/ds={float(dS_ds):+.3e} dS/dR1={float(dS_dR[0]):+.3e}"
                )
            n_pass += 1
            continue

        k = rec["k"]
        K_q = Q(rec["K"])
        a_q = [Q(x) for x in rec["a"]]
        Y_q = [Q(x) for x in rec["Y"]]
        assert len(a_q) == len(Y_q) == k - 1
        s = ck.ExactSeller.from_aY(a_q, Y_q)
        assert s.is_ordered_Y() and s.Y[0] < 1 and s.Y[-1] > 0

        # Exact zero-width canonical check (proves n_raw == n_K rigorously!)
        env = ck.ExactCanonicalEnv(s, K_q)
        lo, hi, terms = env.score_interval(tol=Q(0), max_splits=60)
        assert lo == hi, f"{key}: expected exact zero-width canonical proof, got [{lo}, {hi}]"
        assert lo > 1, f"{key}: expected S > 1, got {lo}"
        assert terms[0][0] > s.d / K_q and terms[0][1] > 0, f"{key}: first cost not strictly active!"

        S_raw, J_list, sum_WJ, dS_dR, dS_ds = exact_raw_and_J(s, K_q)
        assert S_raw == lo == hi, f"{key}: S_raw={S_raw} != S_canon={lo}"

        # Independent exact dual-number check of J_j^(k) for k <= 5
        dual_ok = False
        if k <= 5:
            exact_dual_J_check(s, K_q, J_list)
            dual_ok = True

        if rec.get("expect_J_signs") is not None:
            got_signs = ["+" if jj > 0 else "-" for jj in J_list]
            assert got_signs == rec["expect_J_signs"], f"{key}: got {got_signs} != {rec['expect_J_signs']}"
        if rec.get("expect_sum_WJ_ge0") is not None:
            assert (sum_WJ >= 0) == rec["expect_sum_WJ_ge0"], f"{key}: sum_WJ={sum_WJ}"

        extra = ""
        if rec.get("expect_h2d_broken"):
            # Check H2a, H2b, H2c individually < 1
            for hname, yb in (
                ("H2a", Y_q[0]),
                ("H2b", Y_q[-1]),
                ("H2c", sum(ai * yi for ai, yi in zip(a_q, Y_q)) / sum(a_q)),
            ):
                sd = ck.ExactSeller.from_aY(a_q, [yb] * (k - 1))
                dl, dh, _ = ck.ExactCanonicalEnv(sd, K_q).score_interval(tol=Q(1, 10**8), max_splits=100)
                assert dh < 1, f"{key} {hname}: dh={dh} >= 1"
                extra += f" {hname}<={float(dh):.6f}"
            # Exhaustive pure-Fraction branch-and-bound proof over ALL diag in (0, 1) and (0, 1/P_1)!
            ok1, ub1, blo1, sp1 = exact_sup_diag_ub_fast(a_q, K_q, Q(1), allow_above_1=False, max_iters=800)
            assert ok1 and ub1 < 1 and blo1 <= ub1, f"{key}: (0,1) ub={float(ub1):.8f}, splits={sp1}"
            okP, ubP, bloP, spP = exact_sup_diag_ub_fast(a_q, K_q, Q(1), allow_above_1=True, max_iters=800)
            assert okP and ubP < 1 and bloP <= ubP, f"{key}: (0,1/P1) ub={float(ubP):.8f}, splits={spP}"
            extra += f" | sup_diag(0,1)<={float(ub1):.8f}(sp={sp1}) sup_diag(0,1/P1)<={float(ubP):.8f}(sp={spP})"
            # Also verify Thm 4(3) fails when expected
            if not (J_list[-1] > 0 and all(not (J_list[i1] > 0 and J_list[i2] <= 0) for i1 in range(len(J_list)) for i2 in range(i1 + 1, len(J_list)))):
                lp, nd, sc = verify_thm4_3_fails(J_list, sum_WJ)
                extra += f" | Thm4(3)_fail(last={lp},nodrop={nd},sum={sc})"
        else:
            lp, nd, sc = verify_thm4_3_fails(J_list, sum_WJ)
            extra = f" | Thm4(3)_fail(last={lp},nodrop={nd},sum={sc})"

        print(
            f"[PASS] {key}: k={k} K={K_q} ({float(K_q):.5f}) S_zw={float(lo):.10f} "
            f"J={[round(float(x), 4) for x in J_list]} sumWJ={float(sum_WJ):+.4e} "
            f"dual={dual_ok}{extra}"
        )
        n_pass += 1

    print(f"\nALL {n_pass}/{len(data)} WAVE 2 EXACT FRACTION VERIFICATIONS PASSED (zero floats in assertions).")


if __name__ == "__main__":
    main()
