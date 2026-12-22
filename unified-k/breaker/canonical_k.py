#!/usr/bin/env python3
"""Unified finite-k canonical envelope, adverse-tie thresholds, and primal verifier.

Supports both:
  1. Fast floating-point evaluation (for exploration and optimization).
  2. Pure exact stdlib fractions.Fraction interval evaluation (zero floats,
     assertions enabled) with an exact monotonicity derivative shortcut so
     monotone active regions return exact zero-width rational intervals, and
     adaptive rational branch-and-bound on arbitrary non-monotone / bypassed
     sellers.

Conventions match finite-support/THEOREM.md, four-cost/SHARP.md,
five-cost/SHARP.md, six-cost/BYPASS.md, six-cost/LOCAL.md, and seven-cost/SHARP.md:
  - High buyer scaled to H = 1; seller costs 0 = c_0 < c_1 < ... < c_{k-1} < 1.
  - Hazards a_1, ..., a_{k-1} in (0, 1); P_0 = 1, P_i = prod_{j<=i}(1 - a_j),
    q = P_{k-1} = F_0 = f_0.
  - Cumulative CDF F_i = q / P_i, atom masses f_0 = q, f_i = q * a_i / P_i.
  - High-buyer rescaled profits Y_i = (1 - c_i) / P_i > 0, so c_i = 1 - P_i * Y_i.
  - Ordering 0 < c_1 < ... < c_{k-1} < 1 iff P_1 * Y_1 < 1, Y_i > 0, and
    (1 - a_{i+1}) * Y_{i+1} < Y_i for 1 <= i <= k - 2.
  - Mean M = sum f_i c_i = 1 - q * (1 + sum_{i=1}^{k-1} a_i Y_i), d = M / q.
  - Welfare target gamma = K / (1 + K), loss target lambda = 1 / (1 + K),
    K = gamma / (1 - gamma) > 0.
  - Scaled canonical envelope n_K(v) = N_K(v) / lambda = max(0, sup_{u in (0, v]} psi(u)),
    where psi(u) = K + (sum_{j: c_j < u} f_j (u - c_j) n_K(theta_j(u)) - M) / E(u).
  - High-buyer score S(a, Y; K) = sum_{i=1}^{k-1} f_i (1 - c_i) n_K(theta_i(1))
    = q * sum_{i=1}^{k-1} a_i Y_i n_K(theta_i(1)).
  - Violation of welfare guarantee >= K / (1 + K) is S(a, Y; K) > 1 (or N_K(c_{k-1}) > 1).
"""

from __future__ import annotations

import heapq
import math
from bisect import bisect_right
from dataclasses import dataclass
from fractions import Fraction as Q
from typing import Dict, List, Optional, Sequence, Tuple

if not __debug__:
    raise RuntimeError("canonical_k.py must be run with assertions enabled (never -O)")


# ---------------------------------------------------------------------------
# Exact rational (fractions.Fraction) engine -- ZERO floats
# ---------------------------------------------------------------------------

def _to_Q(x) -> Q:
    if isinstance(x, Q):
        return x
    if isinstance(x, int):
        return Q(x)
    if isinstance(x, str):
        return Q(x)
    raise TypeError(f"Expected exact rational (Fraction/int/str), got {type(x).__name__}")


def adverse_missed_exact(c: Sequence[Q], F: Sequence[Q], v: Q, R: Q) -> List[bool]:
    """Brute-force adverse-tie check: return list missed[i] for 0 <= i < len(c).

    Under adverse ties, buyer opts out at 0 profit and otherwise chooses the
    smallest optimal price p in {R} U {c_m : R <= c_m < v}.
    Cost c_i is missed iff the chosen action does not trade with c_i
    (opt-out misses all costs; price p misses all c_i > p).
    """
    assert v > 0 and R >= 0
    if R >= v:
        return [True] * len(c)
    # Candidate (profit, -price) so max selects largest profit, smallest price.
    # Bidding R gives acceptance probability F[l] where c[l] <= R < c[l+1].
    l = bisect_right(c, R) - 1
    assert l >= 0
    best_profit = (v - R) * F[l]
    best_price = R
    for m in range(l + 1, len(c)):
        if c[m] >= v:
            break
        prof = (v - c[m]) * F[m]
        if prof > best_profit:
            best_profit = prof
            best_price = c[m]
    assert best_profit > 0
    return [ci > best_price for ci in c]


def exact_theta_at(c: Sequence[Q], F: Sequence[Q], v: Q) -> List[Tuple[Q, int, int]]:
    """Compute true adverse-tie missed-cost thresholds theta_i(v) for 1 <= i < j.

    Here j is the number of costs strictly below v (so c_{j-1} < v <= c_j).
    Handles arbitrary unordered/bypassed high-buyer profits and q < max_m F_m (v - c_m).

    Returns list of length j - 1; entry idx = i - 1 is (theta_i, m_i, r_i) where:
      - m_i in {i, ..., j-1} achieves B_i(v) = max_{i <= m < j} (v - c_m) F_m
      - r_i in {0, ..., i-1} is the largest index with (v - c_r) F_r >= B_i(v),
        or -1 if no such r exists (in which case theta_i = 0 and I_i(v) is empty).
      - When r_i >= 0, theta_i = v - B_i(v) / F_{r_i} in [c_{r_i}, c_{r_i + 1}).
    """
    assert v > 0
    k = len(c)
    j = bisect_right(c, v)
    # Strictly below v: decrement while c[j-1] == v.
    while j > 0 and c[j - 1] >= v:
        j -= 1
    if j <= 1:
        return []

    # Suffix maximum B_i(v) and argmax m_i for i = j-1 down to 1.
    # For ties among m in {i..j-1}, any maximizer gives the same B_i; pick smallest.
    B = [Q(0)] * j
    M_idx = [0] * j
    cur_best = Q(-1)
    cur_m = j - 1
    for m in range(j - 1, 0, -1):
        prof = (v - c[m]) * F[m]
        if prof >= cur_best:
            cur_best = prof
            cur_m = m
        B[m] = cur_best
        M_idx[m] = cur_m

    out: List[Tuple[Q, int, int]] = []
    for i in range(1, j):
        Bi = B[i]
        mi = M_idx[i]
        ri = -1
        for r in range(i - 1, -1, -1):
            if (v - c[r]) * F[r] >= Bi:
                ri = r
                break
        if ri < 0:
            out.append((Q(0), mi, -1))
        else:
            th = v - Bi / F[ri]
            assert c[ri] <= th < c[ri + 1], f"threshold range violation: {c[ri]} <= {th} < {c[ri+1]}"
            out.append((th, mi, ri))
    return out


class ExactSeller:
    """Exact rational k-cost seller in hazard-profit and cost-mass coordinates."""

    def __init__(self, a: Sequence[Q], Y: Sequence[Q], c: Sequence[Q], F: Sequence[Q], f: Sequence[Q]):
        self.k = len(c)
        assert self.k >= 2
        self.m = self.k - 1
        self.a: Tuple[Q, ...] = tuple(a)
        self.Y: Tuple[Q, ...] = tuple(Y)
        self.c: Tuple[Q, ...] = tuple(c)
        self.F: Tuple[Q, ...] = tuple(F)
        self.f: Tuple[Q, ...] = tuple(f)
        assert self.c[0] == 0
        assert all(self.c[i] < self.c[i + 1] for i in range(self.k - 1))
        assert self.c[-1] < 1
        assert all(0 < ai < 1 for ai in self.a)
        assert all(yi > 0 for yi in self.Y)
        assert all(fi > 0 for fi in self.f)
        assert sum(self.f) == 1

        P = [Q(1)]
        for ai in self.a:
            P.append(P[-1] * (1 - ai))
        self.P: Tuple[Q, ...] = tuple(P)
        self.q: Q = self.P[-1]
        assert self.q == self.f[0] == self.F[0]
        for i in range(1, self.k):
            assert self.c[i] == 1 - self.P[i] * self.Y[i - 1]
            assert self.F[i] == self.q / self.P[i]
            assert self.f[i] == self.q * self.a[i - 1] / self.P[i]
            assert self.F[i] == self.F[i - 1] + self.f[i]

        self.M: Q = sum(ci * fi for ci, fi in zip(self.c, self.f))
        assert self.M == 1 - self.q * (1 + sum(ai * yi for ai, yi in zip(self.a, self.Y)))
        assert self.M > 0
        self.d: Q = self.M / self.q

        # Prefix sums for fast E(v) = v * F[j-1] - sum_{i<j} f_i c_i
        fc_pref = [Q(0)]
        for fi, ci in zip(self.f, self.c):
            fc_pref.append(fc_pref[-1] + fi * ci)
        self._fc_pref: Tuple[Q, ...] = tuple(fc_pref)
        self._w: Tuple[Q, ...] = tuple(fi / self.q for fi in self.f)  # f_i / q
        self._Fbar: Tuple[Q, ...] = tuple(Fi / self.q for Fi in self.F)  # 1 / P_i

        # Cache constant-(m_i, r_i) subintervals for each step j in 2..k-1
        self._subintervals_cache: Dict[int, List[Tuple[Q, Q, Tuple[Tuple[int, int], ...]]]] = {}

    @classmethod
    def from_aY(cls, a: Sequence, Y: Sequence) -> "ExactSeller":
        a_q = [_to_Q(x) for x in a]
        Y_q = [_to_Q(x) for x in Y]
        m = len(a_q)
        assert m >= 1 and len(Y_q) == m
        assert all(0 < ai < 1 for ai in a_q), "hazards must lie in (0, 1)"
        assert all(yi > 0 for yi in Y_q), "Y_i must be > 0"
        P = [Q(1)]
        for ai in a_q:
            P.append(P[-1] * (1 - ai))
        q = P[-1]
        c = [Q(0)] + [1 - P[i] * Y_q[i - 1] for i in range(1, m + 1)]
        assert all(c[i] < c[i + 1] for i in range(m)), f"costs not strictly increasing: {c}"
        assert c[-1] < 1, "top cost must be < 1"
        F = [q / Pi for Pi in P]
        f = [F[0]] + [F[i] - F[i - 1] for i in range(1, m + 1)]
        return cls(a_q, Y_q, c, F, f)

    @classmethod
    def from_cf(cls, c: Sequence, f: Sequence) -> "ExactSeller":
        c_q = [_to_Q(x) for x in c]
        f_q = [_to_Q(x) for x in f]
        k = len(c_q)
        assert k >= 2 and len(f_q) == k
        assert c_q[0] == 0 and c_q[-1] < 1
        assert all(c_q[i] < c_q[i + 1] for i in range(k - 1))
        assert all(fi > 0 for fi in f_q) and sum(f_q) == 1
        F = []
        acc = Q(0)
        for fi in f_q:
            acc += fi
            F.append(acc)
        a = [f_q[i] / F[i] for i in range(1, k)]
        P = [Q(1)]
        for ai in a:
            P.append(P[-1] * (1 - ai))
        Y = [(1 - c_q[i]) / P[i] for i in range(1, k)]
        return cls(a, Y, c_q, F, f_q)

    def E(self, v: Q) -> Q:
        if v <= 0:
            return Q(0)
        j = bisect_right(self.c, v)
        return v * self.F[j - 1] - self._fc_pref[j]

    def e(self, v: Q) -> Q:
        """Normalized first-best gains E(v) / q."""
        if v <= 0:
            return Q(0)
        j = bisect_right(self.c, v)
        return (v * self.F[j - 1] - self._fc_pref[j]) / self.q

    def theta_at(self, v: Q) -> List[Tuple[Q, int, int]]:
        return exact_theta_at(self.c, self.F, v)

    def is_ordered_Y(self) -> bool:
        return all(self.Y[i] >= self.Y[i + 1] for i in range(self.m - 1))

    def has_bypass_at_1(self) -> bool:
        return any(self.Y[i] < self.Y[i + 1] for i in range(self.m - 1)) or any(
            yi > 1 for yi in self.Y
        )

    def subintervals(self, j: int) -> List[Tuple[Q, Q, Tuple[Tuple[int, int], ...]]]:
        """Partition (c_{j-1}, c_j] into subintervals where (m_i, r_i) are constant for all 1 <= i < j."""
        if j in self._subintervals_cache:
            return self._subintervals_cache[j]
        assert 2 <= j <= self.k - 1
        lo = self.c[j - 1]
        hi = self.c[j]
        pts = {lo, hi}
        c, F = self.c, self.F
        # All pairwise crossings (u - c_a) F_a = (u - c_b) F_b for 0 <= a < b < j
        for a_idx in range(j - 1):
            for b_idx in range(a_idx + 1, j):
                u = (c[b_idx] * F[b_idx] - c[a_idx] * F[a_idx]) / (F[b_idx] - F[a_idx])
                if lo < u < hi:
                    pts.add(u)
        sorted_pts = sorted(pts)
        res = []
        for uL, uR in zip(sorted_pts, sorted_pts[1:]):
            mid = (uL + uR) / 2
            th = exact_theta_at(c, F, mid)
            assert len(th) == j - 1
            mr = tuple((m_i, r_i) for (_, m_i, r_i) in th)
            # Double check interior constancy isn't violated by exact midpoint tie:
            # Since ALL pairwise crossings strictly in (lo, hi) are in sorted_pts,
            # no two (u - c_a) F_a can be equal anywhere in (uL, uR).
            res.append((uL, uR, mr))
        self._subintervals_cache[j] = res
        return res

    def staircase_tree(self) -> Dict[Q, Q]:
        """Construct the equal-profit staircase buyer tree (unnormalized weights).

        Requires Y_1 = Y_2 = ... = Y_{k-1} = 1 - s with 0 < s < 1.
        Returns dict mapping distinct buyer values v -> unnormalized weight w_v.
        """
        assert all(y == self.Y[0] for y in self.Y), "Seller is not on equal-profit diagonal"
        assert 0 < self.Y[0] < 1, "Diagonal requires 0 < Y_i < 1 (i.e. 0 < s < 1)"
        nodes: Dict[Q, Q] = {}

        def grow(v: Q, mass: Q) -> None:
            nodes[v] = nodes.get(v, Q(0)) + mass
            for i in range(1, self.k):
                ci = self.c[i]
                if ci >= v:
                    break
                ai = self.a[i - 1]
                t = ci - ai * (v - ci) / (1 - ai)
                assert self.c[i - 1] <= t < ci and t > 0
                grow(t, mass * self.f[i] * (v - ci) / self.E(t))

        grow(Q(1), Q(1))
        return nodes

    def staircase_stats(self) -> Tuple[Q, Q, Q, Q, int]:
        """Return (B, L, tau, K, n_distinct_buyers) for an equal-profit diagonal seller."""
        nodes = self.staircase_tree()
        nonroot_w = sum(w for v, w in nodes.items() if v != 1)
        L = sum(w * self.E(v) for v, w in nodes.items() if v != 1)
        B = 1 + self.M * nonroot_w
        assert L > 0 and B > 0
        return B, L, B / (B + L), B / L, len(nodes)


def audit_primal_exact(
    c: Sequence[Q],
    f: Sequence[Q],
    buyer_dict: Dict[Q, Q],
) -> Dict[str, object]:
    """Independent exact rational primal reserve-ratio evaluator under adverse ties.

    Enumerates ALL seller costs, ALL buyer values, ALL indifference crossings
    v - (v - c_i) F_i / F_j in [c_j, c_{j+1}], all open-cell midpoints, and tail max+1.
    Uses pure fractions.Fraction arithmetic and assertions.
    """
    k = len(c)
    assert c[0] == 0 and all(c[i] < c[i + 1] for i in range(k - 1))
    assert all(fi > 0 for fi in f) and sum(f) == 1
    assert all(v >= 0 and w > 0 for v, w in buyer_dict.items())

    F: List[Q] = []
    acc = Q(0)
    for fi in f:
        acc += fi
        F.append(acc)
    fc_pref = [Q(0)]
    for fi, ci in zip(f, c):
        fc_pref.append(fc_pref[-1] + fi * ci)
    M = fc_pref[-1]

    # Collect all regime cuts
    cuts = set(c) | set(buyer_dict.keys())
    for v in buyer_dict:
        if v <= 0:
            continue
        for j in range(k - 1):
            if c[j] >= v:
                break
            Fj = F[j]
            cj = c[j]
            cj1 = c[j + 1]
            for i in range(j + 1, k):
                if c[i] >= v:
                    break
                t = v - (v - c[i]) * F[i] / Fj
                if cj <= t <= cj1:
                    cuts.add(t)
    cuts_sorted = sorted(cuts)
    probes = cuts_sorted + [(l + r) / 2 for l, r in zip(cuts_sorted, cuts_sorted[1:])] + [cuts_sorted[-1] + 1]

    # Precompute E(v) and prefix welfare terms M + sum_{u<=c_i} f_u (v - u)
    # = M + v * F[i] - fc_pref[i+1]
    items = list(buyer_dict.items())

    def welfare_at_R(R: Q) -> Q:
        l = bisect_right(c, R) - 1  # largest index with c[l] <= R (or -1 if R < 0)
        tot = Q(0)
        for v, mass in items:
            if R >= v or l < 0:
                tot += mass * M
                continue
            # Candidate 1: opt-out -> profit 0, welfare M
            best_prof = (v - R) * F[l]
            best_wel = M + v * F[l] - fc_pref[l + 1]
            # Candidates: seller costs c_m with m > l and c_m < v
            for m in range(l + 1, k):
                cm = c[m]
                if cm >= v:
                    break
                prof = (v - cm) * F[m]
                if prof > best_prof:
                    best_prof = prof
                    best_wel = M + v * F[m] - fc_pref[m + 1]
                # Ties favor smaller price (already seen), so strict > only!
            assert best_prof > 0
            tot += mass * best_wel
        return tot

    FB = Q(0)
    for v, mass in items:
        if v <= 0:
            FB += mass * M
        else:
            j = bisect_right(c, v)
            FB += mass * (M + v * F[j - 1] - fc_pref[j])
    assert FB > 0

    W_vals = [welfare_at_R(r) for r in probes]
    max_W = max(W_vals)
    best_idx = W_vals.index(max_W)
    return {
        "ratio": max_W / FB,
        "odds": max_W / (FB - max_W),
        "max_W": max_W,
        "W_at_0": welfare_at_R(Q(0)),
        "FB": FB,
        "best_R": probes[best_idx],
        "n_cuts": len(cuts_sorted),
        "n_probes": len(probes),
        "n_buyers": len(buyer_dict),
        "W_vals": W_vals,
        "probes": probes,
    }


class ExactCanonicalEnv:
    """Rigorous exact rational interval enclosure for n_K(v) on [0, c_{k-1}].

    Guarantees lo <= n_K(v) <= hi for every call, using ZERO floating point.
    On segments where psi'(u) >= 0 is proved by exact rational derivative bound
    (using the universal inequality 0 <= n_K'(t) <= K F(t) / E(t) a.e.), the
    running sup evaluates directly at endpoints with zero width (lo == hi).
    On any remaining segment, adaptive rational midpoint branch-and-bound
    converges rigorously to any requested rational tolerance.
    """

    def __init__(self, seller: ExactSeller, K):
        self.s = seller
        self.K = _to_Q(K)
        assert self.K > 0
        self.v_act = self.s.d / self.K  # Activation point in segment (0, c_1]
        self._pt_cache: Dict[Q, Tuple[Q, Q]] = {Q(0): (Q(0), Q(0))}
        self._seg_mono_cache: Dict[Tuple[int, Q, Q, Tuple[Tuple[int, int], ...]], bool] = {}

    def _update_cache(self, v: Q, lo: Q, hi: Q) -> Tuple[Q, Q]:
        assert lo <= hi, f"Unsound interval at v={v}: {lo} > {hi}"
        if lo < 0:
            lo = Q(0)
        if v in self._pt_cache:
            plo, phi = self._pt_cache[v]
            lo = max(lo, plo)
            hi = min(hi, phi)
            assert lo <= hi, f"Inconsistent cached bounds at v={v}: [{plo},{phi}] vs [{lo},{hi}]"
        self._pt_cache[v] = (lo, hi)
        return (lo, hi)

    def _psi_interval_on_mr(
        self,
        uL: Q,
        uR: Q,
        mr: Tuple[Tuple[int, int], ...],
        tol: Q,
        max_splits: int,
    ) -> Tuple[Q, Q]:
        """Rigorous [psi_lo, psi_hi] enclosing psi(u) for all u in (uL, uR] with fixed mr.

        (At u == uL, gives the right limit, which is <= psi(uL) by left continuity.)
        """
        s = self.s
        c, Fbar, w = s.c, s._Fbar, s._w
        eL = s.e(uL)
        eR = s.e(uR)
        assert eL > 0 and eR >= eL

        num_lo = -s.d
        num_hi = -s.d
        n_active = sum(1 for (_, r_i) in mr if r_i >= 0)
        sub_tol = tol / max(2, 2 * n_active)
        for idx, (m_i, r_i) in enumerate(mr):
            if r_i < 0:
                continue
            i = idx + 1
            ratio = Fbar[m_i] / Fbar[r_i]  # F_{m_i} / F_{r_i} > 1
            # theta_i(u) = u - (u - c_{m_i}) * ratio, strictly decreasing in u
            t_hi = uL - (uL - c[m_i]) * ratio  # at uL
            t_lo = uR - (uR - c[m_i]) * ratio  # at uR
            # Clip at 0 (note: exact mr guarantees t >= c_{r_i} >= 0 in interior;
            # at exact endpoint t_lo could be >= c_{r_i} or equal 0).
            if t_hi <= 0:
                continue
            if t_lo < 0:
                t_lo = Q(0)
            # Monotonicity of n_K gives n_lo(t_lo) <= n_K(theta_i(u)) <= n_hi(t_hi).
            n_lo = self.n_interval(t_lo, tol=sub_tol, max_splits=max_splits)[0]
            n_hi = self.n_interval(t_hi, tol=sub_tol, max_splits=max_splits)[1]
            # Weight * gain is w[i] * (u - c[i]) >= 0 and increasing in u.
            gL = uL - c[i]
            gR = uR - c[i]
            assert gL >= 0
            num_lo += w[i] * gL * n_lo
            num_hi += w[i] * gR * n_hi

        psi_lo = self.K + (num_lo / eL if num_lo < 0 else num_lo / eR)
        psi_hi = self.K + (num_hi / eR if num_hi < 0 else num_hi / eL)
        assert psi_lo <= psi_hi
        return psi_lo, psi_hi

    def _prove_psi_nondecreasing(
        self, j: int, uL: Q, uR: Q, mr: Tuple[Tuple[int, int], ...]
    ) -> bool:
        """Exact sufficient condition proving psi'(u) >= 0 a.e. on (uL, uR).

        Uses universal bound 0 <= n_K'(t) <= K F(t) / E(t) a.e. (and n_K(t) = 0 iff e(t) <= d/K).
        Since F(theta_i(u)) = F_{r_i} on (uL, uR):
          E(u)^2 psi'(u) / q^2 >= Fbar_{j-1} * d
              - e(u) * sum_{i: r_i >= 0, e(theta_i(uL)) > d/K}
                  w_i * (u - c_i) * (Fbar_{m_i} - Fbar_{r_i}) * K / e(theta_i(u)).
        """
        key = (j, uL, uR, mr)
        if key in self._seg_mono_cache:
            return self._seg_mono_cache[key]
        s = self.s
        c, Fbar, w = s.c, s._Fbar, s._w
        eR = s.e(uR)
        penalty = Q(0)
        for idx, (m_i, r_i) in enumerate(mr):
            if r_i < 0:
                continue
            ratio = Fbar[m_i] / Fbar[r_i]
            t_hi = uL - (uL - c[m_i]) * ratio
            # n_K(t) = 0 iff E(t) <= M/K, i.e. e(t) <= d/K.  For t > c_1 this is
            # stronger than t <= d/K, which was used here before 2026-12-22.
            if t_hi <= 0 or s.e(t_hi) <= self.v_act:
                continue
            t_lo = uR - (uR - c[m_i]) * ratio
            if t_lo <= 0:
                # Can't lower bound e(t_lo) away from 0 safely
                self._seg_mono_cache[key] = False
                return False
            e_t_lo = s.e(t_lo)
            i = idx + 1
            penalty += w[i] * (uR - c[i]) * (Fbar[m_i] - Fbar[r_i]) * self.K / e_t_lo
        ok = (Fbar[j - 1] * s.d - eR * penalty) >= 0
        self._seg_mono_cache[key] = ok
        return ok

    def _sup_on_mr(
        self,
        j: int,
        uL: Q,
        uR: Q,
        mr: Tuple[Tuple[int, int], ...],
        cur_lo: Q,
        tol: Q,
        max_splits: int,
    ) -> Tuple[Q, Q]:
        """Compute rigorous [lo, hi] enclosing max(cur_lo, sup_{u in (uL, uR]} psi(u))."""
        if uL == uR:
            return (cur_lo, cur_lo)
        # Fast exact monotonicity shortcut:
        if self._prove_psi_nondecreasing(j, uL, uR, mr):
            pL, pH = self._psi_interval_on_mr(uR, uR, mr, tol=tol, max_splits=max_splits)
            return (max(cur_lo, pL), max(cur_lo, pH))

        # Check right endpoint immediately to tighten cur_lo
        p_end_L, p_end_H = self._psi_interval_on_mr(uR, uR, mr, tol=tol, max_splits=max_splits)
        best_lo = max(cur_lo, p_end_L)
        best_hi = max(cur_lo, p_end_H)

        # Max-heap of (-ub, a, b)
        pL, pH = self._psi_interval_on_mr(uL, uR, mr, tol=tol, max_splits=max_splits)
        if pH <= best_lo:
            return (best_lo, best_hi)
        if pH <= best_lo + tol:
            return (best_lo, max(best_hi, pH))

        heap: List[Tuple[Q, Q, Q]] = [(-pH, uL, uR)]
        splits = 0
        while heap:
            neg_ub, a, b = heapq.heappop(heap)
            ub = -neg_ub
            if ub <= best_lo:
                # All remaining entries have smaller ub <= best_lo!
                break
            if ub <= best_lo + tol or splits >= max_splits:
                best_hi = max(best_hi, ub)
                continue
            mid = (a + b) / 2
            # If proved monotone on [a, mid] or [mid, b], avoid further splits on that half!
            for (sa, sb) in ((a, mid), (mid, b)):
                if self._prove_psi_nondecreasing(j, sa, sb, mr):
                    mpL, mpH = self._psi_interval_on_mr(sb, sb, mr, tol=tol, max_splits=max_splits)
                    if mpL > best_lo:
                        best_lo = mpL
                    if mpH > best_lo + tol:
                        best_hi = max(best_hi, mpH)
                    else:
                        best_hi = max(best_hi, mpH)
                else:
                    # Also evaluate midpoint to tighten best_lo
                    mpL, mpH = self._psi_interval_on_mr(sb, sb, mr, tol=tol, max_splits=max_splits)
                    if mpL > best_lo:
                        best_lo = mpL
                    best_hi = max(best_hi, mpH)
                    spL, spH = self._psi_interval_on_mr(sa, sb, mr, tol=tol, max_splits=max_splits)
                    if spH > best_lo:
                        if spH <= best_lo + tol:
                            best_hi = max(best_hi, spH)
                        else:
                            heapq.heappush(heap, (-spH, sa, sb))
            splits += 1

        # Note: best_hi tracks any unpruned upper bounds including monotone leaves & tol-stopped leaves.
        if best_hi < best_lo:
            best_hi = best_lo
        return (best_lo, best_hi)

    def n_interval(
        self,
        v: Q,
        tol: Q = Q(1, 10**25),
        max_splits: int = 2000,
    ) -> Tuple[Q, Q]:
        """Return rigorous (lo, hi) with lo <= n_K(v) <= hi for exact rational v <= c_{k-1}."""
        v = _to_Q(v)
        assert v <= self.s.c[-1], f"n_K only defined up to c_{{k-1}}={self.s.c[-1]}, got {v}"
        if v <= 0:
            return (Q(0), Q(0))
        if v <= self.s.c[1]:
            val = self.K - self.s.d / v
            if val < 0:
                val = Q(0)
            return self._update_cache(v, val, val)

        if v in self._pt_cache:
            plo, phi = self._pt_cache[v]
            if phi - plo <= tol:
                return (plo, phi)

        # Find segment j such that c_{j-1} < v <= c_j
        j = bisect_right(self.s.c, v)
        if self.s.c[j - 1] == v:
            j -= 1
        assert 2 <= j <= self.s.k - 1 and self.s.c[j - 1] < v <= self.s.c[j]

        # Start from n_K(c_{j-1})
        base_lo, base_hi = self.n_interval(self.s.c[j - 1], tol=tol / 2, max_splits=max_splits)
        cur_lo, cur_hi = base_lo, base_hi
        for uL, uR, mr in self.s.subintervals(j):
            if uL >= v:
                break
            hi_end = min(v, uR)
            lo_s, hi_s = self._sup_on_mr(j, uL, hi_end, mr, cur_lo, tol=tol, max_splits=max_splits)
            cur_lo = max(cur_lo, lo_s)
            cur_hi = max(cur_hi, hi_s)
        return self._update_cache(v, cur_lo, cur_hi)

    def psi_interval_at(
        self,
        u: Q,
        tol: Q = Q(1, 10**25),
        max_splits: int = 2000,
    ) -> Tuple[Q, Q]:
        """Exact interval for psi(u) at u in (0, c_{k-1}]."""
        u = _to_Q(u)
        assert 0 < u <= self.s.c[-1]
        if u <= self.s.c[1]:
            val = self.K - self.s.d / u
            return (val, val)
        th = self.s.theta_at(u)
        s = self.s
        num_lo = -s.d
        num_hi = -s.d
        active = sum(1 for (_, _, ri) in th if ri >= 0)
        sub_tol = tol / max(2, 2 * active)
        for idx, (t_i, _mi, ri) in enumerate(th):
            if ri < 0 or t_i <= 0:
                continue
            i = idx + 1
            n_lo, n_hi = self.n_interval(t_i, tol=sub_tol, max_splits=max_splits)
            coeff = s._w[i] * (u - s.c[i])
            num_lo += coeff * n_lo
            num_hi += coeff * n_hi
        eu = s.e(u)
        return (self.K + num_lo / eu, self.K + num_hi / eu)

    def score_interval(
        self,
        tol: Q = Q(1, 10**25),
        max_splits: int = 2000,
    ) -> Tuple[Q, Q, List[Tuple[Q, Q, Q]]]:
        """Return (S_lo, S_hi, term_info) where term_info has (theta_i, term_lo, term_hi)."""
        s = self.s
        th = s.theta_at(Q(1))
        assert len(th) == s.m
        S_lo = Q(0)
        S_hi = Q(0)
        terms: List[Tuple[Q, Q, Q]] = []
        sub_tol = tol / max(2, 2 * s.m)
        for idx, (t_i, _mi, ri) in enumerate(th):
            if ri < 0 or t_i <= 0:
                terms.append((Q(0), Q(0), Q(0)))
                continue
            coeff = s.q * s.a[idx] * s.Y[idx]
            n_lo, n_hi = self.n_interval(t_i, tol=sub_tol, max_splits=max_splits)
            tl, th_val = coeff * n_lo, coeff * n_hi
            S_lo += tl
            S_hi += th_val
            terms.append((t_i, tl, th_val))
        return S_lo, S_hi, terms


# ---------------------------------------------------------------------------
# Fast floating-point engine (for optimization & large-scale falsification)
# ---------------------------------------------------------------------------

def float_seller_from_aY(a: Sequence[float], Y: Sequence[float]):
    """Validate and build lightweight float representation of a k-cost seller."""
    m = len(a)
    if m < 1 or len(Y) != m:
        return None
    P = [1.0] * (m + 1)
    for i in range(m):
        ai = float(a[i])
        if not (0.0 < ai < 1.0):
            return None
        P[i + 1] = P[i] * (1.0 - ai)
    q = P[m]
    if q <= 0.0:
        return None
    c = [0.0] * (m + 1)
    for i in range(1, m + 1):
        yi = float(Y[i - 1])
        if yi <= 0.0:
            return None
        ci = 1.0 - P[i] * yi
        if not (c[i - 1] < ci < 1.0):
            return None
        c[i] = ci
    F = [q / Pi for Pi in P]
    f = [F[0]] + [F[i] - F[i - 1] for i in range(1, m + 1)]
    fc_pref = [0.0] * (m + 2)
    for i in range(m + 1):
        fc_pref[i + 1] = fc_pref[i] + f[i] * c[i]
    M = fc_pref[m + 1]
    if M <= 0.0:
        return None
    d = M / q
    w = [fi / q for fi in f]
    Fbar = [Fi / q for Fi in F]
    return (m + 1, list(a), list(Y), P, q, c, F, f, fc_pref, M, d, w, Fbar)


def float_theta_at(c: Sequence[float], F: Sequence[float], v: float) -> List[Tuple[float, int, int]]:
    """True adverse-tie thresholds theta_i(v) in float for 1 <= i < j (c_{j-1} < v <= c_j)."""
    j = bisect_right(c, v)
    while j > 0 and c[j - 1] >= v:
        j -= 1
    if j <= 1:
        return []
    B = [0.0] * j
    M_idx = [0] * j
    cur_best = -1.0
    cur_m = j - 1
    for m in range(j - 1, 0, -1):
        prof = (v - c[m]) * F[m]
        if prof >= cur_best:
            cur_best = prof
            cur_m = m
        B[m] = cur_best
        M_idx[m] = cur_m
    out = []
    for i in range(1, j):
        Bi = B[i]
        mi = M_idx[i]
        tie_tol = 1e-13 * max(1.0, abs(Bi))
        ri = -1
        for r in range(i - 1, -1, -1):
            if (v - c[r]) * F[r] >= Bi - tie_tol:
                ri = r
                break
        if ri < 0:
            out.append((0.0, mi, -1))
        else:
            th = v - Bi / F[ri]
            if th < c[ri]:
                th = c[ri]
            out.append((th, mi, ri))
    return out


class FloatCanonicalEnv:
    """Fast and accurate float evaluator for n_K(v) with exact-recursion fast path.

    First attempts to verify monotonicity of psi on each constant-(m_i, r_i)
    subinterval using an analytic derivative lower bound (same universal bound
    0 <= n_K'(t) <= K F(t) / E(t)). When verified, n_K(v) is computed by exact
    recursion (machine precision ~1e-15, microseconds per call!).
    Otherwise, builds a fine piecewise running-sup table (including crossing
    points, activation preimages, and local-peak refinement).
    """

    def __init__(self, seller_tuple, K: float, n_grid: int = 96, check_grid: int = 24):
        (k, a, Y, P, q, c, F, f, fc_pref, M, d, w, Fbar) = seller_tuple
        self.k = k
        self.m = k - 1
        self.a = a
        self.Y = Y
        self.P = P
        self.q = q
        self.c = c
        self.F = F
        self.f = f
        self.fc_pref = fc_pref
        self.M = M
        self.d = d
        self.w = w
        self.Fbar = Fbar
        self.K = float(K)
        self.v_act = d / self.K

        # Build constant-(m_i, r_i) subintervals for j = 2..k-1
        self.subs: List[List[Tuple[float, float, List[Tuple[int, int]]]]] = [[], []]
        for j in range(2, k):
            lo, hi = c[j - 1], c[j]
            pts = [lo, hi]
            for a_idx in range(j - 1):
                for b_idx in range(a_idx + 1, j):
                    denom = F[b_idx] - F[a_idx]
                    if denom > 0.0:
                        u = (c[b_idx] * F[b_idx] - c[a_idx] * F[a_idx]) / denom
                        if lo + 1e-15 < u < hi - 1e-15:
                            pts.append(u)
            pts.sort()
            # Deduplicate near-identical crossings
            dedup = [pts[0]]
            for p in pts[1:]:
                if p - dedup[-1] > 1e-15 * max(1.0, hi):
                    dedup.append(p)
            if dedup[-1] != hi:
                dedup[-1] = hi
            seg_subs = []
            for uL, uR in zip(dedup, dedup[1:]):
                mid = 0.5 * (uL + uR)
                th = float_theta_at(c, F, mid)
                mr = [(m_i, r_i) for (_, m_i, r_i) in th]
                seg_subs.append((uL, uR, mr))
            self.subs.append(seg_subs)

        # Check universal monotonicity sufficient condition per segment (fast!)
        self.seg_mono: List[bool] = [True, True]
        for j in range(2, k):
            ok = True
            for (uL, uR, mr) in self.subs[j]:
                eR = self.e_at_seg(j, uR)
                pen = 0.0
                for idx, (m_i, r_i) in enumerate(mr):
                    if r_i < 0:
                        continue
                    ratio = Fbar[m_i] / Fbar[r_i]
                    t_hi = uL - (uL - c[m_i]) * ratio
                    if t_hi <= 0 or self.e(t_hi) <= self.v_act:
                        continue
                    t_lo = uR - (uR - c[m_i]) * ratio
                    if t_lo <= 1e-15:
                        ok = False
                        break
                    et = self.e(t_lo)
                    if et <= 0.0:
                        ok = False
                        break
                    i = idx + 1
                    pen += w[i] * (uR - c[i]) * (Fbar[m_i] - Fbar[r_i]) * self.K / et
                if not ok or Fbar[j - 1] * d - eR * pen < 0.0:
                    ok = False
                    break
            self.seg_mono.append(ok)

        self._all_mono = all(self.seg_mono)
        # Precomputed values at c_j when building table
        self._table_u: Optional[List[List[float]]] = None
        self._table_n: Optional[List[List[float]]] = None
        self._c_vals: List[float] = [0.0] * k
        if self._all_mono:
            self._c_vals[1] = max(0.0, self.K - d / c[1])
            for j in range(2, k):
                self._c_vals[j] = self._n_mono(c[j], j)
        else:
            self._build_table(n_grid, check_grid)

    def e_at_seg(self, j: int, u: float) -> float:
        return (u * self.F[j - 1] - self.fc_pref[j]) / self.q

    def e(self, v: float) -> float:
        if v <= 0.0:
            return 0.0
        j = bisect_right(self.c, v)
        return (v * self.F[j - 1] - self.fc_pref[j]) / self.q

    def _psi_on_mr_fn(self, j: int, u: float, mr: List[Tuple[int, int]], n_fn) -> float:
        c, Fbar, w = self.c, self.Fbar, self.w
        num = -self.d
        for idx, (m_i, r_i) in enumerate(mr):
            if r_i < 0:
                continue
            ratio = Fbar[m_i] / Fbar[r_i]
            t = u - (u - c[m_i]) * ratio
            if t <= 0.0:
                continue
            i = idx + 1
            num += w[i] * (u - c[i]) * n_fn(t)
        return self.K + num / self.e_at_seg(j, u)

    def _n_mono(self, v: float, j_hint: Optional[int] = None) -> float:
        if v <= 0.0:
            return 0.0
        c = self.c
        if v <= c[1]:
            val = self.K - self.d / v
            return val if val > 0.0 else 0.0
        j = j_hint if j_hint is not None else bisect_right(c, v)
        if j >= self.k or c[j - 1] == v:
            j = min(j, self.k - 1)
            if c[j] == v:
                return self._c_vals[j]
            while j >= 2 and c[j - 1] >= v:
                j -= 1
        # Since all segments are monotone, sup on (c_{j-1}, v] is attained at v!
        mr = [(m_i, r_i) for (_, m_i, r_i) in float_theta_at(c, self.F, v)]
        val = self._psi_on_mr_fn(j, v, mr, self._n_mono)
        base = self._c_vals[j - 1]
        return val if val > base else base

    def _build_table(self, n_grid: int, check_grid: int) -> None:
        c, Fbar = self.c, self.Fbar
        self._table_u = [[], []]
        self._table_n = [[], []]
        self._c_vals[0] = 0.0
        self._c_vals[1] = max(0.0, self.K - self.d / c[1])

        def eval_prev(t: float) -> float:
            if t <= 0.0:
                return 0.0
            if t <= c[1]:
                val = self.K - self.d / t
                return val if val > 0.0 else 0.0
            j_t = bisect_right(c, t)
            if j_t >= self.k:
                j_t = self.k - 1
            while j_t >= 2 and c[j_t - 1] >= t:
                j_t -= 1
            if c[j_t] == t:
                return self._c_vals[j_t]
            us = self._table_u[j_t]
            ns = self._table_n[j_t]
            pos = bisect_right(us, t) - 1
            if pos < 0:
                return self._c_vals[j_t - 1]
            if pos >= len(us) - 1:
                return ns[-1]
            # Linear interpolation (since running sup is continuous & nondecreasing)
            u0, u1 = us[pos], us[pos + 1]
            if u1 == u0:
                return ns[pos + 1]
            frac = (t - u0) / (u1 - u0)
            return ns[pos] + frac * (ns[pos + 1] - ns[pos])

        def eval_prev_exact(t: float, max_j: int) -> float:
            # Exact recursive evaluation for already-monotone earlier segments
            if t <= 0.0:
                return 0.0
            if t <= c[1]:
                val = self.K - self.d / t
                return val if val > 0.0 else 0.0
            j_t = bisect_right(c, t)
            if j_t >= self.k:
                j_t = self.k - 1
            while j_t >= 2 and c[j_t - 1] >= t:
                j_t -= 1
            if c[j_t] == t:
                return self._c_vals[j_t]
            if self.seg_mono[j_t] and j_t <= max_j:
                mr = [(m_i, r_i) for (_, m_i, r_i) in float_theta_at(c, self.F, t)]
                val = self._psi_on_mr_fn(j_t, t, mr, lambda z: eval_prev_exact(z, max_j))
                base = self._c_vals[j_t - 1]
                return val if val > base else base
            return eval_prev(t)

        # Important knot preimages (c_1..c_{j-1} and v_act) for sharper kinks
        base_knots = [self.v_act] + list(c[1:-1])

        for j in range(2, self.k):
            prev_fn = (lambda z, jj=j - 1: eval_prev_exact(z, jj))
            us: List[float] = [c[j - 1]]
            ns: List[float] = [self._c_vals[j - 1]]
            cur_max = self._c_vals[j - 1]
            for (uL, uR, mr) in self.subs[j]:
                # Build grid on [uL, uR] including preimages of base_knots
                pts = [uL + (uR - uL) * t / n_grid for t in range(n_grid + 1)]
                for (m_i, r_i) in mr:
                    if r_i < 0:
                        continue
                    ratio = Fbar[m_i] / Fbar[r_i]
                    denom = 1.0 - ratio  # < 0
                    for knot in base_knots:
                        if 0.0 < knot < c[j - 1]:
                            # knot = u - (u - c_m) * ratio = u*(1-ratio) + c_m*ratio
                            u_pre = (knot - c[m_i] * ratio) / denom
                            if uL < u_pre < uR:
                                pts.append(u_pre)
                pts.sort()
                # Evaluate psi along pts and refine any local peak by golden section
                vals = [self._psi_on_mr_fn(j, u, mr, prev_fn) for u in pts]
                for idx_p in range(len(pts)):
                    u = pts[idx_p]
                    v_p = vals[idx_p]
                    if 0 < idx_p < len(pts) - 1 and v_p >= vals[idx_p - 1] and v_p >= vals[idx_p + 1] and v_p > cur_max - 1e-12:
                        # Golden-section refinement on [pts[idx_p-1], pts[idx_p+1]]
                        ga, gb = pts[idx_p - 1], pts[idx_p + 1]
                        phi = 0.6180339887498949
                        x1 = gb - phi * (gb - ga)
                        x2 = ga + phi * (gb - ga)
                        f1 = self._psi_on_mr_fn(j, x1, mr, prev_fn)
                        f2 = self._psi_on_mr_fn(j, x2, mr, prev_fn)
                        for _ in range(28):
                            if f1 < f2:
                                ga = x1
                                x1, f1 = x2, f2
                                x2 = ga + phi * (gb - ga)
                                f2 = self._psi_on_mr_fn(j, x2, mr, prev_fn)
                            else:
                                gb = x2
                                x2, f2 = x1, f1
                                x1 = gb - phi * (gb - ga)
                                f1 = self._psi_on_mr_fn(j, x1, mr, prev_fn)
                        if f1 > v_p:
                            v_p = f1
                            u = x1
                        if f2 > v_p:
                            v_p = f2
                            u = x2
                    if v_p > cur_max:
                        cur_max = v_p
                    if u > us[-1]:
                        us.append(u)
                        ns.append(cur_max)
                    elif cur_max > ns[-1]:
                        ns[-1] = cur_max
            self._table_u.append(us)
            self._table_n.append(ns)
            self._c_vals[j] = cur_max

    def n(self, v: float) -> float:
        if v <= 0.0:
            return 0.0
        if v <= self.c[1]:
            val = self.K - self.d / v
            return val if val > 0.0 else 0.0
        if self._all_mono:
            return self._n_mono(v)
        c = self.c
        j_t = bisect_right(c, v)
        if j_t >= self.k:
            j_t = self.k - 1
        while j_t >= 2 and c[j_t - 1] >= v:
            j_t -= 1
        if c[j_t] == v:
            return self._c_vals[j_t]
        us = self._table_u[j_t]
        ns = self._table_n[j_t]
        pos = bisect_right(us, v) - 1
        if pos < 0:
            return self._c_vals[j_t - 1]
        if pos >= len(us) - 1:
            return ns[-1]
        u0, u1 = us[pos], us[pos + 1]
        if u1 == u0:
            return ns[pos + 1]
        return ns[pos] + (v - u0) / (u1 - u0) * (ns[pos + 1] - ns[pos])

    def score(self) -> Tuple[float, List[float], List[float]]:
        th = float_theta_at(self.c, self.F, 1.0)
        thetas = []
        nvals = []
        S = 0.0
        for idx, (ti, _mi, ri) in enumerate(th):
            thetas.append(ti if ri >= 0 else 0.0)
            if ri < 0 or ti <= 0.0:
                nvals.append(0.0)
            else:
                nv = self.n(ti)
                nvals.append(nv)
                S += self.q * self.a[idx] * self.Y[idx] * nv
        return S, nvals, thetas


def float_score_aY(a: Sequence[float], Y: Sequence[float], K: float, n_grid: int = 64) -> float:
    """Return high-buyer score S(a, Y; K), or -1.0 if infeasible."""
    seller = float_seller_from_aY(a, Y)
    if seller is None:
        return -1.0
    env = FloatCanonicalEnv(seller, K, n_grid=n_grid)
    return env.score()[0]


def float_staircase_BK_ratio(a: Sequence[float], s: float) -> Tuple[float, float, float, float]:
    """Fast exact float evaluation of equal-profit staircase (B, L, tau, K) for (a, s).

    Here Y_i = 1 - s for all i = 1..k-1, so x = 1 - s in (0, 1).
    """
    m = len(a)
    x = 1.0 - s
    if not (0.0 < x < 1.0) or not all(0.0 < ai < 1.0 for ai in a):
        return (1.0, 0.0, 1.0, float("inf"))
    P = [1.0] * (m + 1)
    for i in range(m):
        P[i + 1] = P[i] * (1.0 - a[i])
    q = P[m]
    c = [0.0] + [1.0 - P[i] * x for i in range(1, m + 1)]
    F = [q / Pi for Pi in P]
    f = [F[0]] + [F[i] - F[i - 1] for i in range(1, m + 1)]
    fc_pref = [0.0] * (m + 2)
    for i in range(m + 1):
        fc_pref[i + 1] = fc_pref[i] + f[i] * c[i]
    M = fc_pref[m + 1]

    # Iterative BFS matching seven-cost/upper.py (1 + 2^{k-2} nodes)
    sum_w = 0.0
    L = 0.0
    stack = [(1.0, 1.0)]
    while stack:
        v, w = stack.pop()
        for i in range(1, m + 1):
            ci = c[i]
            if ci >= v:
                break
            ai = a[i - 1]
            u = ci - ai * (v - ci) / (1.0 - ai)
            # E(u)
            j = bisect_right(c, u)
            eu = u * F[j - 1] - fc_pref[j]
            wu = w * f[i] * (v - ci) / eu
            sum_w += wu
            L += wu * eu
            if i > 1:
                stack.append((u, wu))
    B = 1.0 + M * sum_w
    return (B, L, B / (B + L), B / L)


# ---------------------------------------------------------------------------
# Self-test against repo benchmarks for k = 3, 4, 5, 6, 7 and random bypasses
# ---------------------------------------------------------------------------

def _self_test() -> None:
    import random

    print("1. Testing exact adverse-tie thresholds vs brute-force bidding (incl. bypasses & ties)...")
    rng = random.Random(20261219)
    for k in (3, 4, 5, 6, 7):
        for trial in range(15):
            a = [Q(rng.randint(1, 9), 10 + rng.randint(0, 10)) for _ in range(k - 1)]
            # Construct arbitrary c in (0, 1) strictly increasing (gives arbitrary bypasses!)
            gaps = [rng.randint(1, 8) for _ in range(k)]
            tot = sum(gaps)
            c = [Q(0)]
            acc = 0
            for g in gaps[:-1]:
                acc += g
                c.append(Q(acc, tot))
            P = [Q(1)]
            for ai in a:
                P.append(P[-1] * (1 - ai))
            q = P[-1]
            F = [q / Pi for Pi in P]
            f = [F[0]] + [F[i] - F[i - 1] for i in range(1, k)]
            s = ExactSeller.from_cf(c, f)
            # Test v = 1 and random v values (including cost endpoints!)
            vs = [Q(1)] + [c[i] for i in range(1, k)] + [
                Q(rng.randint(1, 20), 21) for _ in range(4)
            ]
            for v in vs:
                th = s.theta_at(v)
                for idx, (ti, mi, ri) in enumerate(th):
                    i = idx + 1
                    # Check just below ti (if ti > 0), at ti (if ti > 0), just above ti
                    if ri >= 0 and ti > 0:
                        eps = min(ti, v - ti) / 1000
                        assert adverse_missed_exact(s.c, s.F, v, ti - eps)[i] is True
                        assert adverse_missed_exact(s.c, s.F, v, ti)[i] is True
                        assert adverse_missed_exact(s.c, s.F, v, ti + eps)[i] is False
                    elif ri >= 0 and ti == 0:
                        assert adverse_missed_exact(s.c, s.F, v, Q(0))[i] is True
                        assert adverse_missed_exact(s.c, s.F, v, min(s.c[1], v) / 1000)[i] is False
                    else:
                        assert adverse_missed_exact(s.c, s.F, v, Q(0))[i] is False
    print("   PASS (all ordered, bypassed, q<max, and endpoint tie cases match brute force)")

    print("2. Cross-checking k=3,4,5,6,7 repo benchmarks (exact Fraction primal + canonical)...")
    benchmarks = [
        (3, [Q(1, 6), Q(1, 4)], Q(7, 8), Q(38653, 6825), None, None),
        (
            4,
            [
                Q(1) - Q("0.240952652412578071413007978105") / Q("2.222804932924641708482494289616"),
            ],
            None,
            None,
            None,
            None,
        ),
    ]
    # k=3
    a3 = [Q(1, 6), Q(1, 4)]
    Y3 = [Q(7, 8), Q(7, 8)]
    s3 = ExactSeller.from_aY(a3, Y3)
    B3, L3, tau3, K3, nb3 = s3.staircase_stats()
    assert K3 == Q(38653, 6825) and nb3 == 3
    pr3 = audit_primal_exact(s3.c, s3.f, s3.staircase_tree())
    assert pr3["ratio"] == tau3 and pr3["odds"] == K3
    env3 = ExactCanonicalEnv(s3, K3)
    slo3, shi3, _ = env3.score_interval()
    assert slo3 == shi3 == 1, f"k=3 expected exact 1, got [{slo3}, {shi3}]"
    print(f"   k=3: buyers={nb3}, tau={float(tau3):.12f}, K={K3}, canonical=[{slo3}, {shi3}]")

    # k=4 (from four-cost/ENCLOSURE.md)
    w4 = Q("0.240952652412578071413007978105")
    c4 = Q("0.475380659429974285587364033515")
    d4 = Q("0.741216577511514947691932779804")
    H4 = Q("2.222804932924641708482494289616")
    s4 = ExactSeller.from_cf([Q(0), c4 / H4, d4 / H4, Q(1) / H4], [
        (H4 - 1) / (H4 - w4),
        (H4 - 1) / (H4 - c4) - (H4 - 1) / (H4 - w4),
        (H4 - 1) / (H4 - d4) - (H4 - 1) / (H4 - c4),
        1 - (H4 - 1) / (H4 - d4),
    ])
    B4, L4, tau4, K4, nb4 = s4.staircase_stats()
    assert nb4 == 5
    assert Q("0.83791557714657033313") <= tau4 < Q("0.83791557714657033314")
    pr4 = audit_primal_exact(s4.c, s4.f, s4.staircase_tree())
    assert pr4["ratio"] == tau4
    env4 = ExactCanonicalEnv(s4, K4)
    slo4, shi4, _ = env4.score_interval()
    assert slo4 == shi4 == 1
    print(f"   k=4: buyers={nb4}, tau={float(tau4):.16f}, K={float(K4):.12f}, canonical exact 1")

    # k=5 (from five-cost/verify.py)
    a5 = [Q(n, 10**12) for n in (87341320220, 112671202115, 129072804143, 141769916827)]
    x5 = Q(901996502713, 10**12)
    s5 = ExactSeller.from_aY(a5, [x5] * 4)
    B5, L5, tau5, K5, nb5 = s5.staircase_stats()
    assert nb5 == 9
    assert Q("0.83065234636779748595") < tau5 < Q("0.83065234636779748596")
    pr5 = audit_primal_exact(s5.c, s5.f, s5.staircase_tree())
    assert pr5["ratio"] == tau5 and pr5["n_cuts"] == 11 and pr5["n_probes"] == 22
    env5 = ExactCanonicalEnv(s5, K5)
    slo5, shi5, _ = env5.score_interval()
    assert slo5 == shi5 == 1
    print(f"   k=5: buyers={nb5}, tau={float(tau5):.16f}, K={float(K5):.12f}, canonical exact 1")

    # k=6 (from six-cost/verify_upper.py)
    a6 = [Q(n, 10**12) for n in (68649787158, 88102834782, 101393447721, 110949417010, 119018257556)]
    x6 = Q(908703919160, 10**12)
    s6 = ExactSeller.from_aY(a6, [x6] * 5)
    B6, L6, tau6, K6, nb6 = s6.staircase_stats()
    assert nb6 == 17
    assert Q(47390534928965, 10**13) < K6 < Q(47390534928966, 10**13)
    pr6 = audit_primal_exact(s6.c, s6.f, s6.staircase_tree())
    assert pr6["ratio"] == tau6 and pr6["n_cuts"] == 19 and pr6["n_probes"] == 38
    env6 = ExactCanonicalEnv(s6, K6)
    slo6, shi6, _ = env6.score_interval()
    assert slo6 == shi6 == 1
    print(f"   k=6: buyers={nb6}, tau={float(tau6):.16f}, K={float(K6):.12f}, canonical exact 1")

    # k=7 (from seven-cost/upper.py)
    a7 = [Q(n, 10**8) for n in (5630307, 7157420, 8265670, 9060784, 9686575, 10241737)]
    x7 = Q(91332648, 10**8)
    s7 = ExactSeller.from_aY(a7, [x7] * 6)
    B7, L7, tau7, K7, nb7 = s7.staircase_stats()
    assert nb7 == 33
    assert Q(82224527686, 10**11) < tau7 < Q(82224527687, 10**11)
    pr7 = audit_primal_exact(s7.c, s7.f, s7.staircase_tree())
    assert pr7["ratio"] == tau7 and pr7["n_cuts"] == 35 and pr7["n_probes"] == 70
    env7 = ExactCanonicalEnv(s7, K7)
    slo7, shi7, _ = env7.score_interval()
    assert slo7 == shi7 == 1
    print(f"   k=7: buyers={nb7}, tau={float(tau7):.16f}, K={float(K7):.12f}, canonical exact 1")

    print("3. Cross-checking float vs exact Fraction interval evaluator (incl. non-monotone / bypasses)...")
    exact_ties_skipped = 0
    nonmono_tested = 0
    for k in (3, 4, 5, 6):
        for trial in range(8):
            a = [Q(rng.randint(1, 5), 12) for _ in range(k - 1)]
            gaps = [rng.randint(1, 5) for _ in range(k)]
            tot = sum(gaps)
            c = [Q(0)]
            acc = 0
            for g in gaps[:-1]:
                acc += g
                c.append(Q(acc, tot))
            P = [Q(1)]
            for ai in a:
                P.append(P[-1] * (1 - ai))
            q = P[-1]
            F = [q / Pi for Pi in P]
            f = [F[0]] + [F[i] - F[i - 1] for i in range(1, k)]
            s = ExactSeller.from_cf(c, f)
            K = Q(rng.choice([2, 3, 4, 5, 6, 10]), 1)
            # Detect exact profit ties at v=1 where 1-ULP float rounding changes r_i
            profs = [(1 - s.c[i]) * s.F[i] for i in range(s.k)]
            has_exact_tie = any(profs[i] == profs[j] for i in range(s.k) for j in range(i + 1, s.k))
            env_q = ExactCanonicalEnv(s, K)
            slo, shi, _ = env_q.score_interval(tol=Q(1, 10**6), max_splits=120)
            env_f = FloatCanonicalEnv(
                float_seller_from_aY([float(x) for x in s.a], [float(x) for x in s.Y]),
                float(K),
                n_grid=96,
            )
            if not env_f._all_mono:
                nonmono_tested += 1
            if has_exact_tie:
                exact_ties_skipped += 1
                continue
            sf, _, _ = env_f.score()
            assert float(slo) - 1e-4 <= sf <= float(shi) + 1e-4, (
                f"Mismatch k={k} trial={trial}: float={sf}, exact=[{float(slo)}, {float(shi)}]"
            )
    # Explicit non-monotone seller check (large a_1, small K -> dip in psi_2!)
    s_nm = ExactSeller.from_aY([Q(7, 10), Q(1, 5), Q(1, 4)], [Q(9, 10), Q(9, 10), Q(9, 10)])
    env_nm_q = ExactCanonicalEnv(s_nm, Q(4, 1))
    slo_nm, shi_nm, _ = env_nm_q.score_interval(tol=Q(1, 10**8), max_splits=300)
    env_nm_f = FloatCanonicalEnv(
        float_seller_from_aY([0.7, 0.2, 0.25], [0.9, 0.9, 0.9]), 4.0, n_grid=128
    )
    sf_nm, _, _ = env_nm_f.score()
    assert float(slo_nm) - 1e-5 <= sf_nm <= float(shi_nm) + 1e-5, (
        f"Non-monotone mismatch: float={sf_nm}, exact=[{float(slo_nm)}, {float(shi_nm)}]"
    )
    # Also test a k=4 case where psi_2 strictly decreases then recovers (known from four-cost/SHARP.md)
    s_nm2 = ExactSeller.from_aY([Q(1, 2), Q(1, 5), Q(1, 10)], [Q(4, 5), Q(4, 5), Q(4, 5)])
    env_nm2_q = ExactCanonicalEnv(s_nm2, Q(5, 1))
    n_c2_lo, n_c2_hi = env_nm2_q.n_interval(s_nm2.c[2], tol=Q(1, 10**10), max_splits=400)
    env_nm2_f = FloatCanonicalEnv(
        float_seller_from_aY([0.5, 0.2, 0.1], [0.8, 0.8, 0.8]), 5.0, n_grid=128
    )
    nf_c2 = env_nm2_f.n(float(s_nm2.c[2]))
    assert float(n_c2_lo) - 1e-5 <= nf_c2 <= float(n_c2_hi) + 1e-5
    print(
        f"   PASS (nonmono_tested={nonmono_tested}, exact_ties_skipped={exact_ties_skipped}, "
        f"nm2_c2=[{float(n_c2_lo):.10f}, {float(n_c2_hi):.10f}] vs float={nf_c2:.10f})"
    )


if __name__ == "__main__":
    _self_test()
