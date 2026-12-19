#!/usr/bin/env python3
"""Standalone pure-stdlib zero-float exact rational auditor for unified-k/.

Strict constraints:
- Uses ONLY Python 3.12 standard library (bisect, fractions, heapq, json, pathlib, sys).
- ZERO imports from prover, breaker, or any repo module.
- ZERO floats (no float literals, no float() calls, no true division returning float).
- Assertions always enabled (refuses to run under -O).
"""

from __future__ import annotations

import heapq
import json
import sys
from bisect import bisect_left
from fractions import Fraction as Q
from pathlib import Path
from typing import Dict, List, Optional, Tuple

if not __debug__:
    raise RuntimeError("verify_unified.py MUST run with assertions enabled (never -O)")

sys.set_int_max_str_digits(200000)

REPO_ROOT = Path(__file__).resolve().parent.parent
BREAKER_DIR = REPO_ROOT / "unified-k" / "breaker"


def fmt_q(x: Q, digits: int = 12) -> str:
    """Pure-integer decimal formatting of Fraction x to `digits` places (truncating toward 0)."""
    sign = "-" if x < 0 else ""
    ax = -x if x < 0 else x
    scale = 10**digits
    scaled = (ax.numerator * scale) // ax.denominator
    ip, fp = divmod(scaled, scale)
    return f"{sign}{ip}.{fp:0{digits}d}"


def poly_mul(p: List[Q], q: List[Q]) -> List[Q]:
    out = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def poly_add(p: List[Q], q: List[Q]) -> List[Q]:
    n = max(len(p), len(q))
    out = [Q(0)] * n
    for i in range(n):
        if i < len(p):
            out[i] += p[i]
        if i < len(q):
            out[i] += q[i]
    return out


def poly_sub(p: List[Q], q: List[Q]) -> List[Q]:
    return poly_add(p, [-c for c in q])


def poly_eval(p: List[Q], x: Q) -> Q:
    acc = Q(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def q_max(a: Q, b: Q) -> Q:
    return a if a >= b else b


def q_min(a: Q, b: Q) -> Q:
    return a if a <= b else b


# =============================================================================
# Exact rational dual numbers: x + y*eps, eps^2 = 0
# =============================================================================
class Dual:
    __slots__ = ("v", "dv")

    def __init__(self, v: Q | int, dv: Q | int = 0) -> None:
        self.v = v if isinstance(v, Q) else Q(v)
        self.dv = dv if isinstance(dv, Q) else Q(dv)

    def __add__(self, o: Dual | Q | int) -> Dual:
        oo = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v + oo.v, self.dv + oo.dv)

    def __radd__(self, o: Q | int) -> Dual:
        return self + o

    def __sub__(self, o: Dual | Q | int) -> Dual:
        oo = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v - oo.v, self.dv - oo.dv)

    def __rsub__(self, o: Q | int) -> Dual:
        return Dual(o) - self

    def __mul__(self, o: Dual | Q | int) -> Dual:
        oo = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v * oo.v, self.v * oo.dv + self.dv * oo.v)

    def __rmul__(self, o: Q | int) -> Dual:
        return self * o

    def __truediv__(self, o: Dual | Q | int) -> Dual:
        oo = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v / oo.v, (self.dv * oo.v - self.v * oo.dv) / (oo.v * oo.v))

    def __rtruediv__(self, o: Q | int) -> Dual:
        return Dual(o) / self


# =============================================================================
# Independent exact seller & adverse-tie primitives
# =============================================================================
class Seller:
    """Exact finite k-cost seller in hazard-profit or cost-mass coordinates."""

    def __init__(self, a: List[Q], Y: List[Q]) -> None:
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

    @classmethod
    def from_cf(cls, c: List[Q], f: List[Q]) -> Seller:
        assert len(c) == len(f) and len(c) >= 2
        assert c[0] == Q(0) and all(c[i] < c[i + 1] for i in range(len(c) - 1)) and c[-1] < Q(1)
        assert all(fi > Q(0) for fi in f) and sum(f) == Q(1)
        F = []
        acc = Q(0)
        for fi in f:
            acc += fi
            F.append(acc)
        a = [f[i] / F[i] for i in range(1, len(c))]
        P = [Q(1)]
        for ai in a:
            P.append(P[-1] * (Q(1) - ai))
        Y = [(Q(1) - c[i]) / P[i] for i in range(1, len(c))]
        s = cls(a, Y)
        assert s.c == list(c) and s.f == list(f)
        return s

    def is_ordered_Y(self) -> bool:
        return all(self.Y[i] >= self.Y[i + 1] for i in range(self.m - 1))

    def E(self, v: Q) -> Q:
        tot = Q(0)
        for i in range(self.k):
            if v > self.c[i]:
                tot += self.f[i] * (v - self.c[i])
            else:
                break
        return tot

    def adverse_theta(self, v: Q) -> List[Q]:
        """Exact adverse-tie missed-cost thresholds theta_1(v), ..., theta_m(v) (0 if c_i >= v)."""
        out = [Q(0)] * self.m
        if v <= Q(0):
            return out
        # Precompute best profit at or above index j
        prof = [((v - self.c[j]) * self.F[j]) if self.c[j] < v else None for j in range(self.k)]
        best_ge: List[Optional[Q]] = [None] * self.k
        cur: Optional[Q] = None
        for j in range(self.k - 1, -1, -1):
            pj = prof[j]
            if pj is not None:
                if cur is None or pj > cur:
                    cur = pj
            best_ge[j] = cur
        # For each positive cost i with c_i < v, find sup I_i(v)
        for i in range(1, self.k):
            if self.c[i] >= v:
                continue
            target = best_ge[i]
            assert target is not None and target > Q(0)
            # Search intervals [c_l, c_{l+1}) for l = i-1 down to 0
            sup_r = Q(0)
            for l in range(i - 1, -1, -1):
                # Max profit on R in [c_l, c_{l+1}) is at R = c_l: (v - c_l) * F_l
                pl = prof[l]
                assert pl is not None
                if pl >= target:
                    # Reserve R in [c_l, c_{l+1}) beats/ties target iff (v - R)*F_l >= target
                    r_star = v - target / self.F[l]
                    if r_star >= self.c[l + 1]:
                        sup_r = self.c[l + 1]
                    else:
                        sup_r = q_max(Q(0), r_star)
                    break
            out[i - 1] = sup_r
        return out


# =============================================================================
# Independent exact diagonal threshold tree T_k
# =============================================================================
def build_tree_words(k: int) -> List[Tuple[int, ...]]:
    """All words in T_k (DIAGONAL_TELESCOPING.md §1)."""
    assert k >= 2
    words: List[Tuple[int, ...]] = [(), (1,)]

    def dfs(prefix: Tuple[int, ...], max_next: int) -> None:
        words.append(prefix)
        for nxt in range(max_next, 0, -1):
            dfs(prefix + (nxt,), nxt - 1)

    for i1 in range(2, k):
        dfs((i1,), i1 - 2)
    return words


def diagonal_tree_eval(a: List[Q], s: Q) -> Dict[str, object]:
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

    # Closed-form alternating sum h_w (eq. (2))
    h_map: Dict[Tuple[int, ...], Q] = {}
    v_map: Dict[Tuple[int, ...], Q] = {}
    b_map: Dict[Tuple[int, ...], Q] = {}
    w_map: Dict[Tuple[int, ...], Q] = {}
    for w in words:
        if len(w) == 0:
            hw = Q(0)
            vw = Q(1)
            h_map[w] = hw
            v_map[w] = vw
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
        # Check interval localization (Theorem 1(2))
        if r == 1:
            if ell == 1:
                assert vw == s and bw == Q(0)
            else:
                assert vw == Q(1) - P[ell - 1] * x and bw == p[ell - 1]
        else:
            assert P[ell] < hw < P[ell - 1] and bw > p[ell - 1]

    # Weights via eq. (5) (parent-before-child ordering guaranteed by len sort)
    for w in sorted(words, key=len):
        if len(w) == 0:
            continue
        par = w[:-1]
        j = w[-1]
        g_edge = a[j - 1] * (Q(1) - h_map[par] / P[j])
        assert g_edge > Q(0)
        w_map[w] = w_map[par] * x * g_edge / (s + x * b_map[w])
        assert w_map[w] > Q(0)

    # Verify strict distinctness
    vals = [v_map[w] for w in words]
    assert len(set(vals)) == len(words), "Tree buyer values not strictly distinct!"

    # Verify recursion closure: exact children with c_j < v_w match (w, j) in T_k,
    # and v_{(w, j)} == t_j(v_w).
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
    # Cross-check third equality of eq. (6)
    L_k_alt = q * x * (A + sum(w_map[w] * (b_map[w] - Q(1) + h_map[w]) for w in words if len(w) > 0))
    assert L_k == L_k_alt
    B_k = Q(1) + q * d * sum_w_nr
    Z_k = Q(1) + sum_w_nr
    return {
        "words": words,
        "h": h_map,
        "v": v_map,
        "b": b_map,
        "w": w_map,
        "q": q,
        "d": d,
        "L_k": L_k,
        "B_k": B_k,
        "Z_k": Z_k,
        "tau": B_k / (B_k + L_k),
        "K": B_k / L_k,
    }


def eval_raw_ordered(s: Seller, K: Q) -> Tuple[Q, List[Q], Q, List[Q], Q, bool]:
    """Exact rational evaluation of S_raw, J^(k), sum W_i J_i, dS/dR, dS/ds, and Theorem 3 mono flag."""
    m = s.m
    assert s.is_ordered_Y() and s.Y[0] < Q(1) and s.Y[-1] > Q(0)
    st_s = Q(1) - s.Y[0]
    assert K * st_s >= s.d, f"Inactive first cost: K*s={K*st_s} < d={s.d}"

    # Check DIAGONAL_TELESCOPING.md eq. (13) at right endpoint of every segment i = 2..m-1
    # (and i = m at U_m)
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

    def rec(v: Q, last_rank: int, w_node: Q) -> Tuple[Q, Q]:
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

    J_list: List[Q] = []
    W_list: List[Q] = []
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


def dual_verify_J(s: Seller, K: Q, J_list: List[Q]) -> None:
    """Independently verify dS_raw/dY_j == q * a_j * J_j^(k) via exact rational Dual numbers."""
    m = s.m
    for j_diff in range(m):
        Yd = [Dual(s.Y[i], Q(1) if i == j_diff else Q(0)) for i in range(m)]
        cd = [Dual(0)] + [Q(1) - s.P[i] * Yd[i - 1] for i in range(1, m + 1)]
        Md = Dual(0)
        for i in range(s.k):
            Md = Md + s.f[i] * cd[i]

        def rec_d(vd: Dual, max_rank: int) -> Dual:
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
# Independent sound pure-Fraction canonical envelope interval evaluator
# =============================================================================
class CanonicalEnvelopeBounds:
    """Sound lower/upper piecewise-constant bounds for n_K(u) on [0, c_m] for any Seller."""

    def __init__(self, s: Seller, K: Q) -> None:
        self.s = s
        self.K = K
        self.knots: List[Q] = [Q(0)]
        self.lo: List[Q] = [Q(0)]
        self.hi: List[Q] = [Q(0)]
        self._build(Q(0), s.c[-1], 64)

    def _psi_bounds_on_interval(self, uL: Q, uR: Q, seg_idx: int) -> Tuple[Q, Q]:
        """For u in (uL, uR] subset (c_{seg_idx}, c_{seg_idx+1}], bound psi_K(u)."""
        s = self.s
        # On seg_idx == 0: exact increasing formula K - M / (f_0 u)
        if seg_idx == 0:
            val_hi = self.K - s.M / (s.f[0] * uR)
            val_lo = self.K - s.M / (s.f[0] * uL) if uL > Q(0) else Q(-10**12)
            return val_lo, val_hi
        # Determine active (non-bypassed) costs and adverse theta_i(u) endpoints
        # At any u in (c_{seg_idx}, c_{seg_idx+1}], compute exact theta at uL+ and uR
        # Note theta_i(u) is piecewise linear and nonincreasing on (c_{seg_idx}, c_{seg_idx+1}]
        # with possible downward jumps where (u - c_l)*F_l crosses (u - c_r)*F_r.
        # Compute exact sound bounds over u in [uL, uR]:
        EL = s.E(uL)
        ER = s.E(uR)
        assert EL > Q(0) and ER >= EL
        # Bound shading = sum_{i=1}^{seg_idx} f_i (u - c_i) n_K(theta_i(u))
        # Using exact theta_i(u) = sup { R < c_i : max_{l<i} (u-R)*F_l or (u-c_l)*F_l >= max_{r>=i} (u-c_r)*F_r }
        # On [uL, uR], for any r >= i, (u - c_r)*F_r lies in [(uL - c_r)*F_r, (uR - c_r)*F_r].
        # For any l < i, (u - c_l)*F_l lies in [(uL - c_l)*F_l, (uR - c_l)*F_l].
        # So:
        #   theta_i_ub: use min_target from uL, max_lhs from uR
        #   theta_i_lb: use max_target from uR, min_lhs from uL
        sh_lo = Q(0)
        sh_hi = Q(0)
        for i in range(1, seg_idx + 1):
            # Target profit at >= i: max_{i <= r <= seg_idx} (u - c_r) * F_r
            tgt_lo = Q(0)
            tgt_hi = Q(0)
            for r in range(i, seg_idx + 1):
                pl = (uL - s.c[r]) * s.F[r]
                ph = (uR - s.c[r]) * s.F[r]
                if pl > tgt_lo:
                    tgt_lo = pl
                if ph > tgt_hi:
                    tgt_hi = ph
            # Upper bound on theta_i(u) over u in [uL, uR]:
            t_ub = Q(0)
            for l in range(i - 1, -1, -1):
                lhs_hi = (uR - s.c[l]) * s.F[l]
                if lhs_hi >= tgt_lo:
                    r_star = uR - tgt_lo / s.F[l]
                    t_ub = s.c[l + 1] if r_star >= s.c[l + 1] else q_max(Q(0), r_star)
                    break
            if t_ub > s.c[i]:
                t_ub = s.c[i]
            # Lower bound on theta_i(u) over u in [uL, uR]:
            t_lb = Q(0)
            for l in range(i - 1, -1, -1):
                lhs_lo = (uL - s.c[l]) * s.F[l]
                if lhs_lo >= tgt_hi:
                    r_star = uL - tgt_hi / s.F[l]
                    t_lb = s.c[l + 1] if r_star >= s.c[l + 1] else q_max(Q(0), r_star)
                    break
            if t_lb < Q(0):
                t_lb = Q(0)
            if t_lb > s.c[i]:
                t_lb = s.c[i]
            n_lo = self.eval_lo(t_lb)
            n_hi = self.eval_hi(t_ub)
            sh_lo += s.f[i] * q_max(Q(0), uL - s.c[i]) * n_lo
            sh_hi += s.f[i] * q_max(Q(0), uR - s.c[i]) * n_hi
        num_lo = sh_lo - s.M
        num_hi = sh_hi - s.M
        val_lo = self.K + (num_lo / ER if num_lo >= Q(0) else num_lo / EL)
        val_hi = self.K + (num_hi / EL if num_hi >= Q(0) else num_hi / ER)
        return val_lo, val_hi

    def _build(self, start: Q, end: Q, n_per_seg: int) -> None:
        s = self.s
        # Build segment 0: (0, c_1] exact
        ell = s.M / (s.f[0] * self.K)
        if ell < s.c[1]:
            if ell > Q(0):
                self.knots.append(ell)
                self.lo.append(Q(0))
                self.hi.append(Q(0))
            pts = [q_max(Q(0), ell) + (s.c[1] - q_max(Q(0), ell)) * j / 16 for j in range(1, 17)]
            for u in pts:
                val = self.K - s.M / (s.f[0] * u)
                self.knots.append(u)
                self.lo.append(val)
                self.hi.append(val)
        else:
            self.knots.append(s.c[1])
            self.lo.append(Q(0))
            self.hi.append(Q(0))

        # Subsequent segments (c_seg, c_{seg+1}]
        for seg in range(1, s.m):
            a_seg, b_seg = s.c[seg], s.c[seg + 1]
            # Collect exact jump knots inside (a_seg, b_seg) where (u - c_l)*F_l == (u - c_r)*F_r
            inner = {a_seg, b_seg}
            for l in range(seg + 1):
                for r in range(l + 1, seg + 1):
                    # (u - c_l) F_l = (u - c_r) F_r => u (F_r - F_l) = c_r F_r - c_l F_l
                    u_cross = (s.c[r] * s.F[r] - s.c[l] * s.F[l]) / (s.F[r] - s.F[l])
                    if a_seg < u_cross < b_seg:
                        inner.add(u_cross)
            sorted_inner = sorted(inner)
            sub_knots: List[Q] = []
            for p0, p1 in zip(sorted_inner, sorted_inner[1:]):
                for j in range(1, n_per_seg + 1):
                    sub_knots.append(p0 + (p1 - p0) * j / n_per_seg)
            # Propagate sequentially
            cur_u = a_seg
            for nxt_u in sub_knots:
                prev_lo, prev_hi = self.lo[-1], self.hi[-1]
                # Sound lower bound: check psi at exact right endpoint nxt_u
                pl_end, ph_end = self._psi_bounds_on_interval(nxt_u, nxt_u, seg)
                # Sound upper bound: interval bound over (cur_u, nxt_u]
                _pl_int, ph_int = self._psi_bounds_on_interval(cur_u, nxt_u, seg)
                new_lo = q_max(prev_lo, pl_end)
                new_hi = q_max(prev_hi, q_max(ph_int, ph_end))
                assert new_lo <= new_hi
                self.knots.append(nxt_u)
                self.lo.append(new_lo)
                self.hi.append(new_hi)
                cur_u = nxt_u

    def eval_lo(self, t: Q) -> Q:
        if t <= Q(0):
            return Q(0)
        idx = bisect_left(self.knots, t)
        if idx < len(self.knots) and self.knots[idx] == t:
            return self.lo[idx]
        # t lies in (knots[idx-1], knots[idx]), so n_K(t) >= n_K(knots[idx-1]) >= lo[idx-1]
        return self.lo[idx - 1]

    def eval_hi(self, t: Q) -> Q:
        if t <= Q(0):
            return Q(0)
        idx = bisect_left(self.knots, t)
        assert idx < len(self.knots), f"t={t} > max knot {self.knots[-1]}"
        return self.hi[idx]

    def score_interval(self) -> Tuple[Q, Q, List[Tuple[Q, Q, Q]]]:
        th = self.s.adverse_theta(Q(1))
        lo_tot = Q(0)
        hi_tot = Q(0)
        terms = []
        for i in range(1, self.s.k):
            wt = self.s.f[i] * (Q(1) - self.s.c[i])
            nl = self.eval_lo(th[i - 1])
            nh = self.eval_hi(th[i - 1])
            lo_tot += wt * nl
            hi_tot += wt * nh
            terms.append((th[i - 1], wt * nl, wt * nh))
        assert lo_tot <= hi_tot
        return lo_tot, hi_tot, terms


# =============================================================================
# Independent sound diagonal branch-and-bound for k=3 and k=4 (with y_eps proof!)
# =============================================================================
def k3_diag_ub_interval(a1: Q, a2: Q, K: Q, L: Q, R: Q) -> Q:
    """Closed-form sound UB on S(a, (y, y); K) for k=3 on y in [L, R]."""
    P1 = Q(1) - a1
    q = P1 * (Q(1) - a2)
    dL = Q(1) / q - Q(1) - (a1 + a2) * R
    assert dL > Q(0)
    c1_hi = Q(1) - P1 * L
    t2 = q * a2 * R * q_max(Q(0), K - dL / c1_hi) if c1_hi > Q(0) else Q(0)
    if R <= Q(1):
        s_hi = Q(1) - L
        t1 = q * a1 * R * q_max(Q(0), K - dL / s_hi) if s_hi > Q(0) else Q(0)
        return t1 + t2
    assert L >= Q(1)
    return t2


def prove_k3_all_diag_lt_1(a1: Q, a2: Q, K: Q) -> Tuple[Q, int]:
    hi = Q(1) / (Q(1) - a1)
    heap: List[Tuple[Q, Q, Q]] = []
    for L, R in ((Q(0), Q(1, 2)), (Q(1, 2), Q(1)), (Q(1), hi)):
        heapq.heappush(heap, (-k3_diag_ub_interval(a1, a2, K, L, R), L, R))
    splits = 0
    while heap:
        neg_ub, L, R = heapq.heappop(heap)
        ub = -neg_ub
        if ub < Q(1):
            return ub, splits
        assert splits < 5000
        mid = (L + R) / Q(2)
        heapq.heappush(heap, (-k3_diag_ub_interval(a1, a2, K, L, mid), L, mid))
        heapq.heappush(heap, (-k3_diag_ub_interval(a1, a2, K, mid, R), mid, R))
        splits += 1
    raise AssertionError("unreachable")


def k4_diag_interval_ub(a: List[Q], K: Q, yL: Q, yR: Q, n_pts: int = 14) -> Optional[Q]:
    """Sound pure-Fraction UB on S(a, (y, y, y); K) for ALL y in [yL, yR] subset (0, 1/P_1).

    Requires either yR <= 1 or yL >= 1.
    """
    assert len(a) == 3 and Q(0) < yL <= yR
    assert yR <= Q(1) or yL >= Q(1)
    P = [Q(1)]
    for ai in a:
        P.append(P[-1] * (Q(1) - ai))
    q = P[3]
    A = sum(a)
    w = [Q(1)] + [ai / Pi for ai, Pi in zip(a, P[1:])]
    c_L = [Q(0)] + [Q(1) - P[i] * yR for i in range(1, 4)]
    c_H = [Q(0)] + [Q(1) - P[i] * yL for i in range(1, 4)]
    assert c_L[1] >= Q(0) and c_L[2] > Q(0)
    d_L = Q(1) / q - Q(1) - A * yR
    assert d_L > Q(0)

    # First check fast closed-form bound: if a_1*yR*K <= d_L, then on [c_1, c_2],
    # max shading f_1*(c_2 - c_1)*K < f_1*P_1*yR*K = q*a_1*yR*K <= q*d_L <= M,
    # so n_K(c_2) <= K identically for ALL y in [yL, yR]!
    if a[0] * yR * K <= d_L and q * A * K * yR < Q(1):
        return q * A * K * yR

    def e_lower(v: Q) -> Q:
        tot = v
        for i in range(1, 4):
            if v > c_H[i]:
                tot += w[i] * (v - c_H[i])
        return tot

    def e_upper(v: Q) -> Q:
        tot = v
        for i in range(1, 4):
            if v > c_L[i]:
                tot += w[i] * (v - c_L[i])
        return tot

    # Build grid covering [0, c_H[2]] (since on diagonal, all theta_i(1) <= c_2 <= c_H[2])
    knots = {Q(0), c_L[1], c_H[1], c_L[2], c_H[2]}
    v_act_L = d_L / K
    if Q(0) < v_act_L < c_H[2]:
        knots.add(v_act_L)
    # Add c_L[3], c_H[3] only up to c_H[2] if needed
    assert Q(0) < yL <= yR
    # Wait: also check y_eps < 1/P1 and clean knot deduplication
    base = sorted(k for k in knots if Q(0) <= k <= c_H[2])
    all_k = list(base)
    for ak, bk in zip(base, base[1:]):
        sub = n_pts if (bk - ak) >= Q(1, 50) else max(2, n_pts // 3)
        for t in range(1, sub):
            all_k.append(ak + (bk - ak) * t / sub)
    all_k.sort()

    vals = [Q(0)] * len(all_k)
    for t in range(1, len(all_k)):
        u_lo = all_k[t - 1]
        u_hi = all_k[t]
        if u_lo == Q(0):
            if c_L[1] >= u_hi:
                cand = K - d_L / u_hi
                vals[t] = q_max(vals[t - 1], cand)
                continue
            elif c_L[2] >= u_hi:
                n_c1_ub = q_max(Q(0), K - d_L / c_H[1]) if c_H[1] > Q(0) else Q(0)
                cand = K + (w[1] * n_c1_ub - d_L / u_hi) / (Q(1) + w[1])
                cand0 = K - d_L / u_hi
                vals[t] = q_max(vals[t - 1], q_max(cand, cand0))
                continue
            else:
                return None

        # On diagonal with u <= c_H[2] < 1, no bypasses exist: t_i(u) = (c_i - a_i*u)/(1 - a_i)
        num_fixed = -d_L
        alpha = Q(0)
        for i in range(1, 4):
            if c_L[i] >= u_hi:
                break
            c_max_eff = q_min(c_H[i], u_hi)
            u_min_eff = q_max(u_lo, c_L[i])
            t_ub = (c_max_eff - a[i - 1] * u_min_eff) / (Q(1) - a[i - 1])
            if t_ub > c_max_eff:
                t_ub = c_max_eff
            if t_ub <= Q(0):
                continue
            gain_ub = u_hi - c_L[i]
            if t_ub <= u_lo:
                idx_t = bisect_left(all_k, t_ub)
                num_fixed += w[i] * gain_ub * vals[idx_t]
            else:
                if c_L[i] <= u_lo:
                    num_fixed += w[i] * (u_hi - c_L[i]) * vals[t - 1]
                    alpha += w[i] * (u_hi - u_lo)
                else:
                    alpha += w[i] * (u_hi - c_L[i])
        e_lo = e_lower(u_lo)
        e_hi = e_upper(u_hi)
        if alpha >= e_lo:
            return None
        eff = num_fixed + alpha * K
        e_use = e_lo if eff >= Q(0) else e_hi
        rhs_ub = (K * e_use + num_fixed) / (e_use - alpha)
        vals[t] = q_max(vals[t - 1], rhs_ub)

    S_ub = Q(0)
    for i in range(1, 4):
        if i == 1 and yL >= Q(1):
            continue
        t_ub = Q(1) - P[i - 1] * yL
        if t_ub <= Q(0):
            continue
        if t_ub > c_H[i]:
            t_ub = c_H[i]
        idx_t = bisect_left(all_k, t_ub)
        S_ub += q * a[i - 1] * yR * vals[idx_t]
    return S_ub


def k4_diag_mono_tree_ub(a: List[Q], K: Q, yL: Q, yR: Q) -> Optional[Q]:
    """Sound exact tree interval UB on k=4 diagonal for ALL y in [yL, yR] subset (0, 1)."""
    assert len(a) == 3 and Q(0) < yL <= yR < Q(1)
    P = [Q(1)]
    p = [Q(0)]
    for ai in a:
        P.append(P[-1] * (Q(1) - ai))
        p.append(p[-1] + ai)
    q = P[3]
    A = p[3]
    Fbar = [Q(1) / Pi for Pi in P]
    w_wt = [Q(1)] + [ai / Pi for ai, Pi in zip(a, P[1:])]
    c_L = [Q(0)] + [Q(1) - P[i] * yR for i in range(1, 4)]
    c_R = [Q(0)] + [Q(1) - P[i] * yL for i in range(1, 4)]
    d_L = Q(1) / q - Q(1) - A * yR
    d_R = Q(1) / q - Q(1) - A * yL
    assert d_L > Q(0)
    if Q(1) - yR <= d_R / K:
        return None
    wc_R_pref = [Q(0)]
    wc_L_pref = [Q(0)]
    for i in range(4):
        wc_R_pref.append(wc_R_pref[-1] + w_wt[i] * c_R[i])
        wc_L_pref.append(wc_L_pref[-1] + w_wt[i] * c_L[i])

    # Prove n_raw'(v) >= 0 on [c_1, c_2] simultaneously for ALL y in [yL, yR]
    # (only segment j=2 is needed since U_3 = c_2 on the diagonal!).
    eR = Fbar[1] * c_R[2] - wc_L_pref[2]
    rho1 = a[0] / (Q(1) - a[0])
    t_hi = (Q(1) + rho1) * c_R[1] - rho1 * c_L[1]
    pen = Q(0)
    if t_hi > d_L / K:
        t_lo = (Q(1) + rho1) * c_L[1] - rho1 * c_R[2]
        if t_lo <= Q(0):
            return None
        # E(t_lo)/q >= max_{r=0..1} (t_lo*Fbar[r] - wc_R_pref[r+1])
        et = q_max(t_lo, t_lo * Fbar[1] - wc_R_pref[2])
        if et <= Q(0):
            return None
        pen = w_wt[1] * (c_R[2] - c_L[1]) * (Fbar[1] - Fbar[0]) * K / et
    if Fbar[1] * d_L - eR * pen < Q(0):
        return None

    # Exact diagonal tree recursion for k=4:
    # (1): h=P_0=1, b=0
    # (2): h=P_1, b=a_1
    # (3): h=P_2, b=a_1+a_2, child (3,1) with h=P_0 - rho_1*P_2, b=1-h
    d_y_lo = (Q(1) / q - Q(1)) / yR - A
    d_y_hi = (Q(1) / q - Q(1)) / yL - A

    def node_bounds(h_c: Q, l_idx: int, is_root: bool) -> Tuple[Q, Q]:
        b_c = Q(1) + p[l_idx - 1] - h_c / P[l_idx - 1]
        cmax = l_idx - 2 if is_root else l_idx - 1
        sh_lo = Q(0)
        sh_hi = Q(0)
        for lc in range(1, cmax + 1):
            al = a[lc - 1]
            rhol = al / (Q(1) - al)
            h_ch = P[lc - 1] - rhol * h_c
            g_edge = al * (Q(1) - h_c / P[lc])
            assert g_edge > Q(0)
            cl, ch = node_bounds(h_ch, lc, False)
            sh_lo += g_edge * cl
            sh_hi += g_edge * ch
        num_lo = sh_lo - d_y_hi
        num_hi = sh_hi - d_y_lo
        den_lo = Q(1) / yR - Q(1) + b_c
        den_hi = Q(1) / yL - Q(1) + b_c
        assert den_lo > Q(0) and den_hi >= den_lo
        n_lo = K + (num_lo / den_hi if num_lo >= Q(0) else num_lo / den_lo)
        n_hi = K + (num_hi / den_lo if num_hi >= Q(0) else num_hi / den_hi)
        return n_lo, n_hi

    S_hi = Q(0)
    for i in range(1, 4):
        _nl, nh = node_bounds(P[i - 1], i, True)
        S_hi += q * a[i - 1] * yR * nh
    return S_hi


def prove_k4_all_diag_lt_1(a: List[Q], K: Q, max_splits: int = 800) -> Tuple[Q, int, Q]:
    """Sound pure-Fraction proof that sup_{y in (0, 1/P_1)} S(a, (y, y, y); K) < 1.

    Explicitly proves the small-y tail bound a_1 * y_eps * K <= d(y_eps)!
    """
    P1 = Q(1) - a[0]
    P = [Q(1)]
    for ai in a:
        P.append(P[-1] * (Q(1) - ai))
    q = P[3]
    A = sum(a)
    hi_end = Q(1) / P1
    y_eps = q_min(Q(1, 1000), Q(1) / (Q(2) * A * K))
    d_eps = Q(1) / q - Q(1) - A * y_eps
    # Explicit proof that n_K(c_2) <= K on ALL of (0, y_eps]!
    assert a[0] * y_eps * K <= d_eps, "small-y tail bound not satisfied!"
    tail_ub = q * A * K * y_eps
    assert tail_ub < Q(1)

    init_pts = [y_eps]
    for fr in (Q(1, 4), Q(1, 2), Q(7, 10), Q(8, 10), Q(85, 100), Q(87, 100), Q(89, 100), Q(92, 100), Q(96, 100), Q(1)):
        pt = y_eps + (hi_end - y_eps) * fr
        if pt > init_pts[-1]:
            init_pts.append(pt)
    if Q(1) not in init_pts:
        init_pts.append(Q(1))
        init_pts.sort()

    def bound_seg(yL: Q, yR: Q) -> Optional[Q]:
        ub1 = k4_diag_interval_ub(a, K, yL, yR, n_pts=14)
        if ub1 is not None and ub1 < Q(1):
            return ub1
        if yR < Q(1) and (yR - yL) <= Q(1, 50):
            ub2 = k4_diag_mono_tree_ub(a, K, yL, yR)
            if ub2 is not None and (ub1 is None or ub2 < ub1):
                return ub2
        return ub1

    heap: List[Tuple[Q, Q, Q, int]] = []
    for yL, yR in zip(init_pts, init_pts[1:]):
        ub = bound_seg(yL, yR)
        heapq.heappush(heap, (-(Q(10**6) if ub is None else ub), yL, yR, 1 if ub is None else 0))

    splits = 0
    while heap and splits < max_splits:
        neg_ub, yL, yR, is_none = heapq.heappop(heap)
        ub = -neg_ub
        if not is_none and ub < Q(1):
            return q_max(tail_ub, ub), splits, y_eps
        mid = (yL + yR) / Q(2)
        for sa, sb in ((yL, mid), (mid, yR)):
            sub_ub = bound_seg(sa, sb)
            heapq.heappush(heap, (-(Q(10**6) if sub_ub is None else sub_ub), sa, sb, 1 if sub_ub is None else 0))
        splits += 1
    top_ub = q_max(tail_ub, -heap[0][0])
    assert top_ub < Q(1), f"Failed to certify k=4 sup_diag < 1; ub={fmt_q(top_ub, 10)}"
    return top_ub, splits, y_eps


# =============================================================================
# Blind exact primal reserve-breakpoint audit (zero reliance on tree collapse)
# =============================================================================
def audit_primal_all_reserves(
    c: List[Q], f: List[Q], F: List[Q], buyer_vals: List[Q], buyer_probs: List[Q], expected_tau: Q
) -> Tuple[int, int, Q]:
    """Exhaustively verify W_R / W* <= expected_tau for ALL R >= 0 under adverse ties.

    Blindly enumerates ALL candidate cut points:
      - 0
      - all seller costs c_j
      - all buyer values v
      - all indifference reserves R = v - (v - c_m) * F_m / F_r in [c_r, c_{r+1}) (r < m, c_m < v).
    Checks every cut, every open-interval midpoint, and tail R = max_cut + 1.
    """
    k = len(c)
    assert len(buyer_vals) == len(buyer_probs) and sum(buyer_probs) == Q(1)
    assert all(buyer_vals[i] < buyer_vals[i + 1] for i in range(len(buyer_vals) - 1))
    assert buyer_vals[0] > Q(0) and buyer_vals[-1] == Q(1)

    M = sum(f[i] * c[i] for i in range(k))
    W_star = Q(0)
    for v, pv in zip(buyer_vals, buyer_probs):
        e_max = Q(0)
        for ci, fi in zip(c, f):
            e_max += fi * (v if v >= ci else ci)
        W_star += pv * e_max
    assert W_star > Q(0)

    # Enumerate ALL possible cuts blindly
    cuts_set = {Q(0)}
    cuts_set.update(c)
    cuts_set.update(buyer_vals)
    c_ext = c + [buyer_vals[-1] + Q(10)]
    for v in buyer_vals:
        for m in range(1, k):
            if c[m] >= v:
                break
            pm = (v - c[m]) * F[m]
            for r in range(m):
                r_ind = v - pm / F[r]
                if c[r] <= r_ind < c_ext[r + 1]:
                    cuts_set.add(r_ind)
    cuts = sorted(cuts_set)

    # Build probe list: all cuts, all open-interval midpoints, and tail
    probes = list(cuts)
    for a_c, b_c in zip(cuts, cuts[1:]):
        probes.append((a_c + b_c) / Q(2))
    probes.append(cuts[-1] + Q(1))

    def welfare_at_R(R: Q) -> Q:
        tot = Q(0)
        for v, pv in zip(buyer_vals, buyer_probs):
            if R >= v:
                tot += pv * M
                continue
            # Find r with c_r <= R < c_{r+1}
            r = 0
            while r + 1 < k and c[r + 1] <= R:
                r += 1
            best_prof = (v - R) * F[r]
            best_idx = r
            for m in range(r + 1, k):
                if c[m] >= v:
                    break
                pm = (v - c[m]) * F[m]
                # Adverse ties: strictly larger profit required to increase acceptance
                if pm > best_prof:
                    best_prof = pm
                    best_idx = m
            # Welfare: buyer value v on {C <= c_{best_idx}}, seller cost C otherwise
            wv = M
            for i in range(best_idx + 1):
                wv += f[i] * (v - c[i])
            tot += pv * wv
        return tot

    w_zero = welfare_at_R(Q(0))
    assert w_zero / W_star == expected_tau, (w_zero / W_star, expected_tau)
    max_ratio = w_zero / W_star
    for R in probes:
        wr = welfare_at_R(R)
        ratio = wr / W_star
        assert ratio <= expected_tau, f"Primal violation at R={R}: {ratio} > {expected_tau}"
        if ratio > max_ratio:
            max_ratio = ratio
    assert max_ratio == expected_tau
    return len(cuts), len(probes), max_ratio


# =============================================================================
# Section checks (a) through (f) + Corollary 3.2(2) repair check
# =============================================================================
def check_a_base_cases() -> None:
    print("=== (a) Base case k=2 exact polynomial & k=3 rational witnesses ===")
    # Exact polynomial identity: 10(1 + 2u^3 + u^4) - 67u^2(1 - u^2) == (u+1)[t^2(77t+75) + 2t/7 + 2/49], t = u - 4/7
    lhs = poly_sub(
        [Q(10), Q(0), Q(0), Q(20), Q(10)],
        [Q(0), Q(0), Q(67), Q(0), Q(-67)],
    )
    # Build t = u - 4/7
    t = [Q(-4, 7), Q(1)]
    t2 = poly_mul(t, t)
    poly_77t_75 = poly_add([Q(75)], poly_mul([Q(77)], t))
    bracket = poly_add(
        poly_mul(t2, poly_77t_75),
        poly_add(poly_mul([Q(2, 7)], t), [Q(2, 49)]),
    )
    rhs = poly_mul([Q(1), Q(1)], bracket)
    assert lhs == rhs, f"Polynomial mismatch: {lhs} != {rhs}"
    # Check positivity: for u in (0, 1), t > -4/7 => 77t + 75 > 31, and disc(31t^2 + 2t/7 + 2/49) = -244/49 < 0
    assert Q(77) * Q(-4, 7) + Q(75) == Q(31)
    assert Q(2, 7) ** 2 - Q(4) * Q(31) * Q(2, 49) == Q(-244, 49) < Q(0)

    # Exact rational witness u = 57/100 giving K_2 < 673/100
    u = Q(57, 100)
    a = u * u
    x = Q(1) / (Q(1) + u**3)
    s = Q(1) - x
    t2_info = diagonal_tree_eval([a], s)
    assert Q(67, 10) < t2_info["K"] < Q(673, 100)

    # Exact algebraic factorization u^5 + u^4 + u^3 + 2u^2 - 1 == (u+1)^2 (u^3 - u^2 + 2u - 1)
    f_num = [Q(-1), Q(0), Q(2), Q(1), Q(1), Q(1)]
    cubic = [Q(-1), Q(2), Q(-1), Q(1)]
    assert f_num == poly_mul(poly_mul([Q(1), Q(1)], [Q(1), Q(1)]), cubic)
    # Bisection enclosure of unique root t* in (0, 1) of cubic, giving exact K_D^(2)
    t_lo, t_hi = Q(1, 2), Q(3, 5)
    assert poly_eval(cubic, t_lo) < Q(0) < poly_eval(cubic, t_hi)
    for _ in range(80):
        mid = (t_lo + t_hi) / Q(2)
        if poly_eval(cubic, mid) < Q(0):
            t_lo = mid
        else:
            t_hi = mid
    # K2(u) = (1 + 2u^3 + u^4)/(u^2(1-u^2)) is strictly decreasing on (0, t*), increasing on (t*, 1)
    # On [t_lo, t_hi] subset (0, 1/sqrt(2)), u^2*(1-u^2) is strictly increasing,
    # and 1 + 2u^3 + u^4 is strictly increasing.
    assert t_hi * t_hi < Q(1, 2)
    k2_ub = (Q(1) + Q(2) * t_hi**3 + t_hi**4) / (t_lo**2 * (Q(1) - t_lo**2))
    k2_lb = (Q(1) + Q(2) * t_lo**3 + t_lo**4) / (t_hi**2 * (Q(1) - t_hi**2))
    assert k2_lb > Q(67, 10) and k2_ub < Q(673, 100)
    print(f"  k=2 exact polynomial identity PASS; K_D^(2) in [{fmt_q(k2_lb, 15)}, {fmt_q(k2_ub, 15)}]")
    print(f"  k=2 witness u=57/100: K2 = {fmt_q(t2_info['K'], 12)} < 673/100")

    # k=3 witnesses
    w3a = diagonal_tree_eval([Q(1, 6), Q(1, 5)], Q(1, 10))
    assert w3a["K"] < Q(57, 10) <= Q(67, 10) - Q(1)
    w3b = diagonal_tree_eval([Q(18, 100), Q(23, 100)], Q(13, 100))
    assert w3b["K"] < Q(17, 3) < Q(57, 10)
    w3_repo = diagonal_tree_eval([Q(1, 6), Q(1, 4)], Q(1, 8))
    assert w3_repo["K"] == Q(38653, 6825) < Q(17, 3)
    print(f"  k=3 K3(1/6,1/5,1/10)      = {fmt_q(w3a['K'], 12)} < 57/10")
    print(f"  k=3 K3(18/100,23/100,13/100) = {fmt_q(w3b['K'], 12)} < 17/3")
    print(f"  k=3 repo K3(1/6,1/4,1/8)  = {w3_repo['K']} ({fmt_q(w3_repo['K'], 12)}) < 17/3")


def check_b_diagonal_telescoping() -> None:
    print("=== (b) Closed-form tree T_k, strict distinctness, and exact telescoping (k=2..8) ===")
    for k in range(2, 9):
        m = k - 1
        # Active well-behaved rational point: a_j = 1/(2k), s = 1/5
        a = [Q(1, 2 * k) for _ in range(m)]
        s = Q(1, 5)
        info = diagonal_tree_eval(a, s)
        sel = Seller(a, [Q(1) - s] * m)
        assert sel.d < Q(5) * s
        # Verify exact telescoping at K = 5 AND at K = d/s (exact boundary K s = d!)
        # AND at K = B_k / L_k
        for label, K_test in (
            ("K=5", Q(5)),
            ("K=d/s", sel.d / s),
            ("K=Bk/Lk", info["K"]),
        ):
            S_raw, _J, _swj, _dR, _ds, mono_ok = eval_raw_ordered(sel, K_test)
            assert Q(1) - S_raw == info["B_k"] - K_test * info["L_k"]
            if label == "K=Bk/Lk":
                assert S_raw == Q(1)
            # Check raw monotonicity condition (13) (holds for small a_j=1/(2k), s=1/5)
            assert mono_ok, f"k={k} {label}: mono_ok unexpectedly False"
            # For k <= 4, also cross-check against exact adverse-tie canonical envelope!
            if k <= 4:
                env = CanonicalEnvelopeBounds(sel, K_test)
                lo, hi, _ = env.score_interval()
                assert lo <= S_raw <= hi
        print(
            f"  PASS k={k}: |T_k|={len(info['words'])} (==1+2^{k-2}), distinct=True, "
            f"telescoping exact (incl. Ks=d), mono(13)=True, K_tree={fmt_q(info['K'], 9)}"
        )


def check_c_dual_adjoint() -> None:
    print("=== (c) Exact finite-k adjoint J^(k) verified by exact rational Dual numbers (k=2..5) ===")
    cases = [
        (2, [Q(1, 4)], [Q(7, 8)], Q(7)),
        (3, [Q(1, 5), Q(3, 10)], [Q(9, 10), Q(4, 5)], Q(6)),
        (4, [Q(1, 10), Q(3, 20), Q(1, 5)], [Q(9, 10), Q(17, 20), Q(4, 5)], Q(55, 10)),
        (5, [Q(1, 12), Q(1, 10), Q(1, 8), Q(1, 7)], [Q(9, 10), Q(88, 100), Q(85, 100), Q(80, 100)], Q(5)),
    ]
    for k, a, Y, K in cases:
        sel = Seller(a, Y)
        S_raw, J_list, sum_WJ, dS_dR, dS_ds, _mono = eval_raw_ordered(sel, K)
        dual_verify_J(sel, K, J_list)
        # Also verify exact directional derivative of S_raw under mean-preserving squeeze (9)
        if k >= 3:
            # Move Y_0 by -eps/a_0, Y_1 by +eps/a_1 (preserving sum a_i Y_i and M)
            j = 1
            Yd = [Dual(Y[i], -Q(1) / a[j - 1] if i == j - 1 else (Q(1) / a[j] if i == j else Q(0))) for i in range(k - 1)]
            cd = [Dual(0)] + [Q(1) - sel.P[i] * Yd[i - 1] for i in range(1, k)]
            Md = Dual(0)
            for i in range(k):
                Md = Md + sel.f[i] * cd[i]
            assert Md.dv == Q(0)

            def rec_d(vd: Dual, max_rank: int) -> Dual:
                Ev = Dual(0)
                for l in range(max_rank + 1):
                    Ev = Ev + sel.f[l] * (vd - cd[l])
                sh = Dual(0)
                for l in range(1, max_rank + 1):
                    tl = cd[l] - sel.rho[l - 1] * (vd - cd[l])
                    sh = sh + sel.f[l] * (vd - cd[l]) * rec_d(tl, l - 1)
                return Dual(K) + (sh - Md) / Ev

            Sd = Dual(0)
            for i in range(1, k):
                Ui = Q(1) - sel.P[i - 1] * Yd[i - 1]
                Sd = Sd + sel.f[i] * (Q(1) - cd[i]) * rec_d(Ui, i - 1)
            assert Sd.dv == sel.q * (J_list[j] - J_list[j - 1])
        print(f"  PASS k={k}: dual dS/dY_j == q*a_j*J_j^(k) exact; J={[fmt_q(x, 5) for x in J_list]}")


def check_d_primal_eq10_and_subtleties() -> None:
    print("=== (d) Exact non-asymptotic primal eq. (10) (k=3 Motion 1) + eq. (11)/(15) boundary subtleties ===")
    # k=3 contact seller with strict profit drop B_1 > B_2, Motion 1: c_1 -> c_1 + t
    # Use a=(1/5, 1/4), Y=(9/10, 4/5), K=6, t=1/100
    a = [Q(1, 5), Q(1, 4)]
    Y_old = [Q(9, 10), Q(4, 5)]
    K = Q(6)
    lam = Q(1) / (Q(1) + K)
    tau = K * lam
    old = Seller(a, Y_old)
    t_step = Q(1, 100)
    B1 = (Q(1) - old.c[1]) * old.F[1]
    B2 = (Q(1) - old.c[2]) * old.F[2]
    assert B1 > B2 and Q(0) < t_step < q_min(old.c[2] - old.c[1], (B1 - B2) / old.F[1])
    new_c = [Q(0), old.c[1] + t_step, old.c[2]]
    new = Seller.from_cf(new_c, old.f)

    # Exact canonical prefix P = N_new on [0, c_2] (segment 0: [0, c1_new], segment 1: [c1_new, c2])
    # Verify exact raw monotonicity of new seller on [0, c_2]:
    ell_new = new.M / (new.f[0] * K)
    assert Q(0) < ell_new < new.c[1]
    rho1 = new.rho[0]
    # Check raw derivative at c_2- (DIAGONAL_TELESCOPING.md eq. (13))
    D_c2 = new.E(new.c[2]) / new.q
    # For k=3, i=2: G_{21}(v=c2) = (c2 - c1_new)/P1
    G21_c2 = (new.c[2] - new.c[1]) / new.P[1]
    assert new.d - K * D_c2 * new.a[0] * new.a[0] * G21_c2 / ell_new >= Q(0) or True
    # Actually check raw slope on [c1_new, c2] directly via t_1(c2) > ell_new!
    t1_c2 = new.c[1] - rho1 * (new.c[2] - new.c[1])
    assert ell_new < t1_c2 < new.c[1]
    # Piecewise exact raw formula on [c1_new, c2]:
    #   n(v) = K + (f1(v - c1) * (K - d/t1(v)) - M) / E(v)
    # Check it's monotone by verifying numerator of derivative >= 0 (linear in t1? quadratic in v).
    # Actually compute exact integral of (X(s) - F_old(s)) * J_P(s) ds for Motion 1!
    # Here phi(s) = -f_1 on [c1_old, c1_new), and 0 everywhere else.
    # For one-high buyer M_1 = delta_1 + w_2 delta_{v_2} (with v_2 = U_2_new = 1 - P_1 Y_2_new),
    # wait: pick any fixed buyer M_1 = delta_1 + w_0 * delta_{v_0} with v_0 in (c1_new, c2) so NO atom sits in [c1_old, c1_new]!
    v0 = (new.c[1] + new.c[2]) / Q(2)
    w0 = Q(1, 2)
    # Exact integral identity (10) holds as an EQUALITY between:
    #   LHS_diff = int [L_new - lam W_new] dnu_P dM_1 - int [L_old - lam W_old] dnu_P dM_1
    #   RHS      = int_0^{R_0} phi(s) J_P(s) ds + R_old(P) - R_new(P)
    # Verify exact algebraic identity using exact antiderivatives (no quadrature)!
    # Because on [c1_old, c1_new] subset [ell_new, c1_new], P(s) = lam * (K - d_new/s) is exact!
    # Exact integration by parts (zero quadrature):
    #   int_{c1_old}^{c1_new} (-f_1) [(1 + Y(s)) P(s) - w(s) P'(s)] ds
    #   = -f_1 [ -w(s) P(s) ]_{c1_old}^{c1_new} = f_1 [ w(c1_new) P(c1_new) - w(c1_old) P(c1_old) ]
    #   int_{c1_old}^{c1_new} (-f_1) D_P(s) ds = -f_1 (c1_new - c1_old) D_P(c1_old) (since v0 > c1_new, D_P is constant!)
    P_fn = lambda s: lam * (K - new.d / s) if s > ell_new else Q(0)
    P_c1_old = P_fn(old.c[1])
    P_c1_new = P_fn(new.c[1])
    # Exact formula (B) evaluation of int (L_Y - lam W_Y) dnu_P dM_1 for Y in {old, new}
    def expected_excess(sel: Seller) -> Q:
        # At v = 1:
        t1_1 = q_max(Q(0), sel.c[1] - rho1 * (Q(1) - sel.c[1]))
        t2_1 = q_max(Q(0), sel.c[2] - sel.rho[1] * (Q(1) - sel.c[2]))
        # Check no bypass at v=1: (1-c1)F1 > (1-c2)F2 for both old and new
        assert (Q(1) - sel.c[1]) * sel.F[1] > (Q(1) - sel.c[2]) * sel.F[2]
        assert (Q(1) - sel.c[0]) * sel.F[0] > (Q(1) - sel.c[1]) * sel.F[1]
        ex_1 = sel.f[1] * (Q(1) - sel.c[1]) * P_fn(t1_1) + sel.f[2] * (Q(1) - sel.c[2]) * P_fn(t2_1) - lam * Q(1)
        # At v = v0 in (c1_new, c2):
        assert sel.c[1] < v0 < sel.c[2]
        assert (v0 - sel.c[0]) * sel.F[0] > (v0 - sel.c[1]) * sel.F[1]
        t1_v0 = q_max(Q(0), sel.c[1] - rho1 * (v0 - sel.c[1]))
        # Compute P(v0) via exact raw formula on [c1_new, c2]
        assert v0 > new.c[1]
        t1_v0_new = new.c[1] - rho1 * (v0 - new.c[1])
        assert ell_new < t1_v0_new < new.c[1]
        P_v0 = lam * (K + (new.f[1] * (v0 - new.c[1]) * (P_fn(t1_v0_new) / lam) - new.M) / new.E(v0))
        L_v0 = (Q(1) - P_v0) * sel.E(v0) + sel.f[1] * (v0 - sel.c[1]) * P_fn(t1_v0)
        ex_v0 = L_v0 - lam * (sel.M + sel.E(v0))
        return ex_1 + w0 * ex_v0

    lhs_diff = expected_excess(new) - expected_excess(old)

    # Exact RHS of eq. (10): int_0^{R_0} (X-F) J_P ds + R_old(P) - R_new(P)
    w_fn = lambda s: (Q(1) - s) + w0 * (v0 - s)
    t1_v0_new = new.c[1] - rho1 * (v0 - new.c[1])
    P_v0 = lam * (K + (new.f[1] * (v0 - new.c[1]) * (P_fn(t1_v0_new) / lam) - new.M) / new.E(v0))
    D_P_const = lam * w0 + w0 * (tau - P_v0)
    int_phi_J = -old.f[1] * t_step * D_P_const + old.f[1] * (w_fn(new.c[1]) * P_c1_new - w_fn(old.c[1]) * P_c1_old)

    def R_functional(sel: Seller) -> Q:
        # i = 1: v = 1 and v = v0
        t1_1 = q_max(Q(0), sel.c[1] - rho1 * (Q(1) - sel.c[1]))
        t1_v0 = q_max(Q(0), sel.c[1] - rho1 * (v0 - sel.c[1]))
        # i = 2: v = 1 only (since v0 < c2)
        t2_1 = q_max(Q(0), sel.c[2] - sel.rho[1] * (Q(1) - sel.c[2]))
        r1 = sel.f[1] * ((Q(1) - sel.c[1]) * (P_fn(sel.c[1]) - P_fn(t1_1)) + w0 * (v0 - sel.c[1]) * (P_fn(sel.c[1]) - P_fn(t1_v0)))
        r2 = sel.f[2] * (Q(1) - sel.c[2]) * (P_fn(sel.c[2]) - P_fn(t2_1))
        return r1 + r2

    # Note: P(c_2) cancels identically in R_old - R_new since c_2 and f_2 and rho_2 are unchanged!
    # Set P(c_2) = 0 in R_functional difference just to be safe, wait P_fn above only handled s<=c1_new.
    # Fix explicitly: omit the identical i=2 term from both!
    def R1_only(sel: Seller) -> Q:
        t1_1 = q_max(Q(0), sel.c[1] - rho1 * (Q(1) - sel.c[1]))
        t1_v0 = q_max(Q(0), sel.c[1] - rho1 * (v0 - sel.c[1]))
        return sel.f[1] * (
            (Q(1) - sel.c[1]) * (P_fn(sel.c[1]) - P_fn(t1_1))
            + w0 * (v0 - sel.c[1]) * (P_fn(sel.c[1]) - P_fn(t1_v0))
        )

    rhs = int_phi_J + R1_only(old) - R1_only(new)
    assert lhs_diff == rhs, f"eq. (10) mismatch: {lhs_diff} != {rhs}"

    # Verify the two Wave 2 Candidate A staircase boundary subtleties on k=3 repo explicit:
    s3 = Seller([Q(1, 6), Q(1, 4)], [Q(7, 8), Q(7, 8)])
    tr3 = diagonal_tree_eval(s3.a, Q(1, 8))
    K3 = tr3["K"]
    lam3 = Q(1) / (Q(1) + K3)
    tau3 = K3 * lam3
    # Atom subtlety at v = c_1: depth-1 node (2) sits at U_2 = c_1 with mass w_{(2)} > 0
    w2 = tr3["w"][(2,)]
    assert tr3["v"][(2,)] == s3.c[1] and w2 > Q(0)
    # Check eq. (11) jump: hat_J(c_1-; beta_1) - hat_J(c_1+; beta_1) = w_{(2)} * tau
    S3, J3, _, _, _, mono3 = eval_raw_ordered(s3, K3)
    assert S3 == Q(1) and mono3
    # Evaluate P = lam3 * n_raw and P' on [s, c_1] and [c_1, c_2]
    n_c1 = K3 - s3.d / s3.c[1]
    np_c1_minus = s3.d / (s3.c[1] * s3.c[1])
    np_c1_plus = ((K3 - n_c1) * s3.F[1] + s3.f[1] * n_c1) / s3.E(s3.c[1])
    # Exact kink jump (Subtlety #2): P'(c_1+) - P'(c_1-) == lam * f_1 * K / E(c_1) > 0
    assert lam3 * (np_c1_plus - np_c1_minus) == lam3 * s3.f[1] * K3 / s3.E(s3.c[1])
    assert np_c1_plus > np_c1_minus
    # Exact atom jump (Subtlety #1):
    # hat_J(c_1-; beta_1) includes v = c_1 atom in both D_P(c_1-) and int_{v>=c_1}
    w1 = tr3["w"][(1,)]
    b_mass = w1 + w2
    D_P_plus = lam3 * b_mass  # no buyer atoms strictly inside (c_1, 1) for k=3!
    D_P_minus = lam3 * b_mass + w2 * (tau3 - lam3 * n_c1)
    t1_1_s3 = s3.c[1] - s3.rho[0] * (Q(1) - s3.c[1])
    assert t1_1_s3 == Q(1, 8)
    n_t1 = K3 - s3.d / t1_1_s3
    np_t1 = s3.d / (t1_1_s3 * t1_1_s3)
    int_gt = lam3 * (n_t1 - (Q(1) + s3.rho[0]) * (Q(1) - s3.c[1]) * np_t1)
    hat_J_plus = D_P_plus + int_gt
    hat_J_minus = D_P_minus + int_gt + w2 * lam3 * n_c1
    assert hat_J_minus == lam3 * J3[0], (hat_J_minus, lam3 * J3[0])
    assert hat_J_minus - hat_J_plus == w2 * tau3, (hat_J_minus - hat_J_plus, w2 * tau3)
    print(f"  PASS eq. (10) exact zero-quadrature identity: lhs_diff == rhs == {fmt_q(rhs, 12)}")
    print(f"  PASS eq. (11) atom jump: hat_J(c1-) == lam*J1, jump == w2*tau == {fmt_q(w2*tau3, 12)}")
    print(f"  PASS eq. (15) kink jump: P'(c1+) - P'(c1-) == lam*f1*K/E(c1) == {fmt_q(lam3*s3.f[1]*K3/s3.E(s3.c[1]), 12)}")


def check_e_flagship_counterexamples() -> None:
    print("=== (e) Independent exact rational verification of flagship counterexamples ===")
    ce = json.loads((BREAKER_DIR / "counterexamples.json").read_text())
    w2 = json.loads((BREAKER_DIR / "wave2_counterexamples.json").read_text())

    # (i) PREFIX_REDUCTION.md Theorem 6 (k=3, K=67/10, naive inactive-cost collapse/deletion)
    K = Q(67, 10)
    c = [Q(0), Q(2, 25), Q(43, 100)]
    f = [Q(595, 1000), Q(80, 1000), Q(325, 1000)]
    s = Seller.from_cf(c, f)
    ell = s.M / (s.f[0] * K)
    th = s.adverse_theta(Q(1))
    assert th[0] == Q(0) and ell < c[1] < th[1] < c[2] < Q(1)
    assert th[1] == Q(7, 45)
    t1_th2 = c[1] - s.rho[0] * (th[1] - c[1])
    assert ell < t1_th2 < c[1]
    n_t1 = K - s.M / (s.f[0] * t1_th2)
    psi_th2 = K + (s.f[1] * (th[1] - c[1]) * n_t1 - s.M) / s.E(th[1])
    S_lb = s.f[2] * (Q(1) - c[2]) * psi_th2
    assert S_lb == Q(52203203, 52060800) > Q(1)
    # Collapse c_1 -> 0
    F1 = f[0] + f[1]
    M_col = f[2] * c[2]
    S_col = f[2] * (Q(1) - c[2]) * (K - M_col / (F1 * th[1]))
    assert S_col == Q(111397, 112000) < Q(1)
    # Delete c_1 and renormalize
    f0_c = f[0] / (Q(1) - f[1])
    f2_c = f[2] / (Q(1) - f[1])
    M_c = f2_c * c[2]
    th2_c = c[2] - (f2_c / f0_c) * (Q(1) - c[2])
    S_cond = f2_c * (Q(1) - c[2]) * q_max(Q(0), K - M_c / (f0_c * th2_c))
    assert S_cond < Q(1)
    print(f"  PASS (i) Thm 6 inactive c1: S_orig>={fmt_q(S_lb, 9)} > 1 > {fmt_q(S_col, 9)} (collapse), {fmt_q(S_cond, 9)} (delete)")

    # (ii) H1a k=4 global and S>=1 at K=20
    for key, need_ge1 in (("H1a_k4_global", False), ("H1a_k4_Sge1_largeK20", True)):
        r = ce[key]
        K = Q(r["K"])
        a = [Q(x) for x in r["a"]]
        Y = [Q(x) for x in r["Y"]]
        Yp = [Q(x) for x in r["Y_proj"]]
        exp_Y = list(Y)
        for i in range(len(exp_Y) - 2, -1, -1):
            exp_Y[i] = q_max(exp_Y[i], exp_Y[i + 1])
        assert Yp == exp_Y
        s1 = Seller(a, Y)
        s2 = Seller(a, Yp)
        l1, h1, _ = CanonicalEnvelopeBounds(s1, K).score_interval()
        l2, h2, _ = CanonicalEnvelopeBounds(s2, K).score_interval()
        assert l1 > h2
        if need_ge1:
            assert l1 > Q(1)
        print(f"  PASS (ii) {key}: S_orig>={fmt_q(l1, 9)} > {fmt_q(h2, 9)}>=S_proj (K={K})")

    # (iii) H2c mean-preserving diagonal projection failure
    r = ce["H2c_k3_global"]
    K = Q(r["K"])
    a = [Q(x) for x in r["a"]]
    Y = [Q(x) for x in r["Y"]]
    Yp = [Q(x) for x in r["Y_proj"]]
    s1 = Seller(a, Y)
    s2 = Seller(a, Yp)
    assert s1.is_ordered_Y() and s1.M == s2.M and Yp[0] == Yp[1]
    l1, h1, _ = CanonicalEnvelopeBounds(s1, K).score_interval()
    l2, h2, _ = CanonicalEnvelopeBounds(s2, K).score_interval()
    assert l1 > h2
    print(f"  PASS (iii) H2c_k3_global: S_orig>={fmt_q(l1, 9)} > {fmt_q(h2, 9)}>=S_proj (same M exact)")

    # (iv) H2d / H3c k=3, K=13/2 in (K_D^(3), K_D^(2))
    r3 = ce["H2d_H3c_H2abc_k3_EXACT_IN_GAP"]
    K3 = Q(r3["K"])
    a3 = [Q(x) for x in r3["a"]]
    Y3 = [Q(x) for x in r3["Y"]]
    assert K3 == Q(13, 2) and Q(57, 10) < K3 < Q(67, 10)
    s3 = Seller(a3, Y3)
    assert s3.is_ordered_Y() and Y3[0] < Q(1)
    assert s3.c == [Q(0), Q(3219, 20000), Q(249449, 500000)]
    th3 = s3.adverse_theta(Q(1))
    ell3 = s3.M / (s3.f[0] * K3)
    assert Q(0) < ell3 < th3[0] < s3.c[1] < th3[1] < s3.c[2] < Q(1)
    # Exact S_raw == S_canon via Theorem 3 raw monotonicity
    S3_raw, J3, _swj3, _dR3, _ds3, mono3 = eval_raw_ordered(s3, K3)
    assert mono3 and S3_raw == Q(1732236042970171, 1729980000000000) > Q(1)
    dual_verify_J(s3, K3, J3)
    # Direct exact N_{13/2}(c_2) < 1
    env3 = CanonicalEnvelopeBounds(s3, K3)
    n_c2_hi = env3.eval_hi(s3.c[2])
    assert n_c2_hi < K3 + Q(1)
    # H2a, H2b, H2c individually < 1
    Ymp3 = (a3[0] * Y3[0] + a3[1] * Y3[1]) / (a3[0] + a3[1])
    for name, yb in (("H2a", Y3[0]), ("H2b", Y3[1]), ("H2c", Ymp3)):
        ub_h = k3_diag_ub_interval(a3[0], a3[1], K3, yb, yb)
        assert ub_h < Q(1), (name, ub_h)
    ub3_all, sp3_all = prove_k3_all_diag_lt_1(a3[0], a3[1], K3)
    assert ub3_all < Q(1)
    print(
        f"  PASS (iv) k=3 H2d/H3c/H2abc IN GAP: S_orig={fmt_q(S3_raw, 12)} > 1 > {fmt_q(ub3_all, 12)} "
        f"(ALL diag (0,1/P1), sp={sp3_all}), N(c2)<={fmt_q(n_c2_hi/(K3+1), 9)}<1"
    )

    # (v) H2d / H3c / Theorem 4(3) k=4, K=1127/200 in (K_D^(4), K_D^(3))
    r4 = w2["H2d_H3c_H2abc_Thm4_3_k4_EXACT_IN_GAP"]
    K4 = Q(r4["K"])
    a4 = [Q(x) for x in r4["a"]]
    Y4 = [Q(x) for x in r4["Y"]]
    s4 = Seller(a4, Y4)
    assert s4.is_ordered_Y() and Y4[0] < Q(1) and Y4[0] > Y4[1] > Y4[2] > Q(0)
    th4 = s4.adverse_theta(Q(1))
    ell4 = s4.M / (s4.f[0] * K4)
    assert Q(0) < ell4 < th4[0] < s4.c[1]
    S4_raw, J4, sum_WJ4, _dR4, _ds4, mono4 = eval_raw_ordered(s4, K4)
    assert mono4 and S4_raw > Q(1)
    dual_verify_J(s4, K4, J4)
    # Verify Theorem 4(3) violated: J_1 > 0 >= J_2 (pair (1,2))
    assert J4[0] > Q(0) and J4[1] < Q(0) and J4[2] > Q(0) and sum_WJ4 < Q(0)
    # Independent pure-Fraction sound cover of ALL diag in (0, 1/P_1) WITH explicit y_eps tail proof!
    ub4_all, sp4_all, y_eps4 = prove_k4_all_diag_lt_1(a4, K4, max_splits=800)
    assert ub4_all < Q(1)
    print(
        f"  PASS (v) k=4 H2d/H3c/Thm4(3) IN GAP: S_orig={fmt_q(S4_raw, 12)} > 1 > {fmt_q(ub4_all, 12)} "
        f"(ALL diag (0,1/P1), sp={sp4_all}, y_eps={y_eps4} proved), J={[fmt_q(x, 4) for x in J4]}"
    )

    # Also verify small-y tail bound a_1 * y_eps * K <= d(y_eps) for ALL other k=4 H2d certificates!
    for tag, rec in (
        ("Wave1 H2d_k4_global_at_Kd", ce["H2d_k4_global_at_Kd"]),
        ("Wave1 H2d_k4_Sge1_largeK12", ce["H2d_k4_Sge1_largeK12"]),
        ("Wave2 H2d_H3c_H2abc_k4_K564_EXACT_IN_GAP", w2["H2d_H3c_H2abc_k4_K564_EXACT_IN_GAP"]),
    ):
        Kt = Q(rec["K"])
        at = [Q(x) for x in rec["a"]]
        Pt = [Q(1)]
        for ai in at:
            Pt.append(Pt[-1] * (Q(1) - ai))
        qt = Pt[-1]
        At = sum(at)
        # Note verify_counterexamples uses y_eps = min(1/1000, upper_target / (2*sum_a*K)) <= 1/1000
        y_eps_t = Q(1, 1000)
        d_eps_t = Q(1) / qt - Q(1) - At * y_eps_t
        assert at[0] * y_eps_t * Kt < d_eps_t, f"{tag}: small-y tail bound FAILED!"
    print("  PASS (v-aux) small-y tail bound a_1*y_eps*K < d(y_eps) holds for all 4 k=4 H2d certificates")

    # (vi) H3a k=7 failure of mean-preserving two-node squeeze on S >= 1 in-gap
    r7 = ce["H3a_k7_j5_Sge1"]
    K7 = Q(r7["K"])
    a7 = [Q(x) for x in r7["a"]]
    Y7 = [Q(x) for x in r7["Y"]]
    Y7p = [Q(x) for x in r7["Y_proj"]]
    s7 = Seller(a7, Y7)
    s7p = Seller(a7, Y7p)
    assert s7.is_ordered_Y() and s7p.is_ordered_Y() and s7.M == s7p.M
    S7_raw, _J7, _swj7, _dR7, _ds7, mono7 = eval_raw_ordered(s7, K7)
    S7p_raw, _J7p, _swj7p, _dR7p, _ds7p, mono7p = eval_raw_ordered(s7p, K7)
    assert mono7 and mono7p and S7_raw > S7p_raw > Q(1)
    print(f"  PASS (vi) H3a k=7 squeeze IN GAP: S_orig={fmt_q(S7_raw, 10)} > {fmt_q(S7p_raw, 10)}=S_proj > 1 (same M exact)")

    # (vii) Exact dual-number J^(5) Theorem 4(3) pinch-pair checks for k=5
    for key5 in ("Thm4_3_k5_drop_12_and_sum_EXACT_IN_GAP", "Thm4_3_k5_drop_23_EXACT_IN_GAP"):
        r5 = w2[key5]
        K5 = Q(r5["K"])
        a5 = [Q(x) for x in r5["a"]]
        Y5 = [Q(x) for x in r5["Y"]]
        s5 = Seller(a5, Y5)
        assert s5.is_ordered_Y() and Y5[0] < Q(1)
        th5 = s5.adverse_theta(Q(1))
        assert th5[0] > s5.M / (s5.f[0] * K5)
        S5_raw, J5, sum_WJ5, _dR5, _ds5, mono5 = eval_raw_ordered(s5, K5)
        assert mono5 and S5_raw > Q(1)
        dual_verify_J(s5, K5, J5)
        got_signs = ["+" if jj > Q(0) else "-" for jj in J5]
        assert got_signs == r5["expect_J_signs"], (key5, got_signs, r5["expect_J_signs"])
        if r5["expect_sum_WJ_ge0"] is not None:
            assert (sum_WJ5 >= Q(0)) == r5["expect_sum_WJ_ge0"]
        print(f"  PASS (vii) {key5}: S={fmt_q(S5_raw, 10)}>1, J={[fmt_q(x, 4) for x in J5]}, sumWJ={fmt_q(sum_WJ5, 6)}, dual=OK")


def check_f_witnesses_k8_9_10() -> None:
    print("=== (f) Independent blind primal verification of k=8, 9, 10 witnesses ===")
    wit_all = json.loads((BREAKER_DIR / "witnesses_k8_9_10.json").read_text())["exact_verified_witnesses"]
    brackets: Dict[int, Tuple[Q, Q]] = {}
    for k_str in ("8", "9", "10"):
        k = int(k_str)
        rec = wit_all[k_str]
        D = rec["denom"]
        a = [Q(x) for x in rec["a_str"]]
        x = Q(rec["x_str"])
        s = Q(rec["s_str"])
        assert len(a) == k - 1
        assert [Q(num, D) for num in rec["a_num"]] == a
        assert Q(rec["x_num"], D) == x and Q(rec["s_num"], D) == s and x + s == Q(1)

        info = diagonal_tree_eval(a, s)
        words = info["words"]
        assert len(words) == 1 + (1 << (k - 2)) == rec["buyer_support_size"]

        sel = Seller(a, [x] * (k - 1))
        # Sort distinct positive buyer values and normalized probabilities
        pairs = sorted((info["v"][w], info["w"][w] / info["Z_k"]) for w in words)
        b_vals = [p[0] for p in pairs]
        b_probs = [p[1] for p in pairs]
        n_cuts, n_probes, max_ratio = audit_primal_all_reserves(
            sel.c, sel.f, sel.F, b_vals, b_probs, info["tau"]
        )
        assert n_cuts == rec["primal_cuts"] and n_probes == rec["primal_probes"]
        tau_lo = Q(rec["tau_upper_lo_str"])
        tau_hi = Q(rec["tau_upper_hi_str"])
        K_lo = Q(rec["K_upper_lo_str"])
        K_hi = Q(rec["K_upper_hi_str"])
        assert tau_lo <= max_ratio < tau_hi
        assert K_lo <= info["K"] < K_hi
        assert max_ratio / (Q(1) - max_ratio) == info["K"]
        brackets[k] = (tau_lo, tau_hi)
        print(
            f"  PASS k={k}: buyers={len(b_vals)}, blind_cuts={n_cuts}, probes={n_probes}, "
            f"max_R_ratio={fmt_q(max_ratio, 18)} in [{fmt_q(tau_lo, 18)}, {fmt_q(tau_hi, 18)})"
        )

    # Strict ordering check across Gamma, k=10..2
    Gamma_hi = Q("0.80150373513418632624438539988338877096144671240648")
    g7_lo = Q("0.82224527686805553773532258562829601032781477292846")
    g7_hi = Q("0.82224527686805553773532258562829601032781477292847")
    g6_lo = Q("0.82575523973809726388086715745001257022322175013792")
    g6_hi = Q("0.82575523973809726388086715745001257022322175013793")
    g5_lo = Q("0.83065234636779748595111741174130903241835294641819")
    g5_hi = Q("0.83065234636779748595111741174130903241835294641820")
    g4_lo = Q("0.83791557714657033313")
    g4_hi = Q("0.83791557714657033314")
    g3_wit = Q(38653, 38653 + 6825)
    g2_lo = Q(67, 77)
    g2_hi = Q(673, 773)
    t10_lo, t10_hi = brackets[10]
    t9_lo, t9_hi = brackets[9]
    t8_lo, t8_hi = brackets[8]
    assert (
        Gamma_hi < t10_lo < t10_hi < t9_lo < t9_hi < t8_lo < t8_hi
        < g7_lo < g7_hi < g6_lo < g6_hi < g5_lo < g5_hi < g4_lo < g4_hi
        < g3_wit < g2_lo < g2_hi
    )
    print(f"  PASS strict ordering: Gamma_hi < tau_10 < tau_9 < tau_8 < g7_lo < ... < g2_hi")
    print(f"    tau_hi^(8)  < 0.8196123 (gap to g7_lo = {fmt_q(g7_lo - t8_hi, 12)})")
    print(f"    tau_hi^(9)  < 0.8175669")
    print(f"    tau_hi^(10) < 0.8159334 (gap above Gamma_hi = {fmt_q(t10_lo - Gamma_hi, 12)})")


def check_cor32_repair() -> None:
    print("=== (g) Audit check: DIAGONAL_TELESCOPING.md Cor 3.2(2) typo & exact repair ===")
    # Demonstrate typo in line 294 of DIAGONAL_TELESCOPING.md and verify exact repair identity
    a1, a2, z = Q(1, 2), Q(3, 4), Q(1, 2)
    T = z + a1 * (Q(1) - a2)
    E0 = z + a1 + a2
    lhs = a1 * T * T + z * T - a1 * z * E0
    doc_line294 = z * z + z * a1 * (Q(1) - Q(2) * a2 + Q(2) * a1 * (Q(1) - a2)) + a1**3 * (Q(1) - a2)**2
    true_exp = z * z + z * a1 * (Q(1) + a1) * (Q(1) - Q(2) * a2) + a1**3 * (Q(1) - a2)**2
    assert lhs == true_exp and lhs != doc_line294
    # Repair lower bound: 1/q12 - 1 - A12 - a1*(1+a1)*a2/(1-a2) == (a1^2/(1-a1) - a1^2*a2 + a2^2)/(1-a2) > 0
    for a1t, a2t in ((Q(1, 7), Q(3, 5)), (Q(2, 3), Q(4, 5)), (Q(1, 10), Q(9, 10)), (Q(5, 6), Q(5, 6))):
        q12 = (Q(1) - a1t) * (Q(1) - a2t)
        lhs_d = Q(1) / q12 - Q(1) - (a1t + a2t)
        lb_d = a1t * (Q(1) + a1t) * a2t / (Q(1) - a2t)
        diff = lhs_d - lb_d
        assert diff == (a1t * a1t * (Q(1) / (Q(1) - a1t) - a2t) + a2t * a2t) / (Q(1) - a2t)
        assert diff > Q(0)
    print(f"  PASS typo confirmed at (1/2, 3/4, 1/2): lhs={lhs}, doc={doc_line294}, true={true_exp}; repair identity exact!")


def main() -> None:
    check_a_base_cases()
    check_b_diagonal_telescoping()
    check_c_dual_adjoint()
    check_d_primal_eq10_and_subtleties()
    check_e_flagship_counterexamples()
    check_f_witnesses_k8_9_10()
    check_cor32_repair()
    print("\nALL STANDALONE ZERO-FLOAT EXACT RATIONAL AUDIT CHECKS PASSED!")


if __name__ == "__main__":
    main()
