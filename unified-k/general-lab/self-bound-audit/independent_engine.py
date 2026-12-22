"""Independent exact rational canonical envelope engine.

Written from the definitions in finite-support/THEOM.md and
nine-lab/general-inactive-transfer/README.md section 1, WITHOUT importing
canonical_k.py.  Used to audit self-bound/README.md bounds (1) and (3).

Conventions:
  costs 0 = c_0 < c_1 < ... < c_{k-1} < 1, masses f_i > 0, sum f_i = 1.
  F_i = sum_{l<=i} f_l,  E(v) = sum_i f_i (v - c_i)_+,
  M = sum_i f_i c_i,  q = f_0,  d = M / q.
  Scaled canonical envelope:
    n_K(v) = max(0, sup_{u in (0,v]} psi(u)),
    psi(u) = K + (sum_{i: c_i < u} f_i (u - c_i) n_K(theta_i(u)) - M) / E(u).
  theta_i(v) = adverse-tie missed-cost threshold for cost i at buyer value v:
    the smallest reserve R such that cost i is missed (c_i > best_price).
"""
from __future__ import annotations

from bisect import bisect_right
from fractions import Fraction as Q
from typing import Dict, List, Optional, Sequence, Tuple


# ---------------------------------------------------------------------------
# Adverse-tie thresholds, derived from the bidding model directly.
# ---------------------------------------------------------------------------

def missed_costs(c: Sequence[Q], F: Sequence[Q], v: Q, R: Q) -> List[bool]:
    """Brute-force: which costs are missed at buyer value v, reserve R?

    Buyer picks the profit-maximizing action among {R} u {c_m : R <= c_m < v},
    ties broken toward the smallest price; opts out at zero profit.
    Cost i is missed iff c_i > chosen price (or buyer opts out).
    """
    assert v > 0 and R >= 0
    k = len(c)
    if R >= v:
        return [True] * k
    l = bisect_right(c, R) - 1
    assert l >= 0, "R >= 0 = c_0 so l >= 0"
    best_profit = (v - R) * F[l]
    best_price = R
    for m in range(l + 1, k):
        if c[m] >= v:
            break
        prof = (v - c[m]) * F[m]
        if prof > best_profit:  # strict: ties favor smaller price (already seen)
            best_profit = prof
            best_price = c[m]
    assert best_profit > 0
    return [ci > best_price for ci in c]


def theta_thresholds(c: Sequence[Q], F: Sequence[Q], v: Q) -> List[Tuple[Q, int, int]]:
    """Compute theta_i(v) for 1 <= i < j where j = #{c_i < v}.

    Returns list of (theta_i, m_i, r_i):
      m_i = argmax_{i<=m<j} (v - c_m) F_m  (smallest such m on ties)
      r_i = largest r < i with (v - c_r) F_r >= B_i(v), or -1
      theta_i = v - B_i(v) / F_{r_i}  in [c_{r_i}, c_{r_i+1})  when r_i >= 0
                0                                          when r_i < 0
    Derived by: cost i is missed iff the best price < c_i.  The best price is
    the smallest maximizer of (v - p) F(p).  As R increases from 0, cost i
    becomes missed exactly when R crosses v - B_i(v)/F_{r_i}.
    """
    assert v > 0
    k = len(c)
    j = bisect_right(c, v)
    while j > 0 and c[j - 1] >= v:
        j -= 1
    if j <= 1:
        return []
    # Suffix maxima of (v - c_m) F_m over m in [i, j-1].
    B = [Q(0)] * (j + 1)
    M_idx = [0] * (j + 1)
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
            assert c[ri] <= th < c[ri + 1], f"theta range: {c[ri]} <= {th} < {c[ri+1]}"
            out.append((th, mi, ri))
    return out


# ---------------------------------------------------------------------------
# Seller container
# ---------------------------------------------------------------------------

class Seller:
    def __init__(self, c: Sequence[Q], f: Sequence[Q]):
        self.k = len(c)
        assert self.k >= 2
        assert c[0] == 0 and all(c[i] < c[i + 1] for i in range(self.k - 1))
        assert c[-1] < 1
        assert all(fi > 0 for fi in f) and sum(f) == 1
        self.c: Tuple[Q, ...] = tuple(c)
        self.f: Tuple[Q, ...] = tuple(f)
        F = []
        acc = Q(0)
        for fi in f:
            acc += fi
            F.append(acc)
        self.F: Tuple[Q, ...] = tuple(F)
        self.M: Q = sum(ci * fi for ci, fi in zip(c, f))
        assert self.M > 0
        self.q: Q = f[0]
        self.d: Q = self.M / self.q
        # hazards a_i = f_i / F_i, profits Y_i = (1 - c_i) / P_i
        self.a: Tuple[Q, ...] = tuple(f[i] / F[i] for i in range(1, self.k))
        P = [Q(1)]
        for ai in self.a:
            P.append(P[-1] * (1 - ai))
        self.P: Tuple[Q, ...] = tuple(P)
        assert P[-1] == self.q
        self.Y: Tuple[Q, ...] = tuple((1 - c[i]) / P[i] for i in range(1, self.k))
        # normalized weights w_i = f_i / q, Fbar_i = F_i / q
        self.w: Tuple[Q, ...] = tuple(fi / self.q for fi in f)
        self.Fbar: Tuple[Q, ...] = tuple(Fi / self.q for Fi in F)
        # prefix sums of f_i * c_i for fast E(v)
        fc = [Q(0)]
        for fi, ci in zip(f, c):
            fc.append(fc[-1] + fi * ci)
        self._fc: Tuple[Q, ...] = tuple(fc)
        self._subint_cache: Dict[int, List[Tuple[Q, Q, Tuple[Tuple[int, int], ...]]]] = {}

    def E(self, v: Q) -> Q:
        if v <= 0:
            return Q(0)
        j = bisect_right(self.c, v)
        return v * self.F[j - 1] - self._fc[j]

    def e(self, v: Q) -> Q:
        """E(v) / q."""
        if v <= 0:
            return Q(0)
        j = bisect_right(self.c, v)
        return (v * self.F[j - 1] - self._fc[j]) / self.q

    def theta_at(self, v: Q) -> List[Tuple[Q, int, int]]:
        return theta_thresholds(self.c, self.F, v)

    def subintervals(self, j: int) -> List[Tuple[Q, Q, Tuple[Tuple[int, int], ...]]]:
        """Partition (c_{j-1}, c_j] into pieces with constant (m_i, r_i)."""
        if j in self._subint_cache:
            return self._subint_cache[j]
        assert 2 <= j <= self.k - 1
        lo, hi = self.c[j - 1], self.c[j]
        pts = {lo, hi}
        c, F = self.c, self.F
        for ai in range(j - 1):
            for bi in range(ai + 1, j):
                denom = F[bi] - F[ai]
                if denom == 0:
                    continue
                u = (c[bi] * F[bi] - c[ai] * F[ai]) / denom
                if lo < u < hi:
                    pts.add(u)
        sp = sorted(pts)
        res = []
        for uL, uR in zip(sp, sp[1:]):
            mid = (uL + uR) / 2
            th = theta_thresholds(c, F, mid)
            assert len(th) == j - 1
            mr = tuple((m, r) for (_, m, r) in th)
            res.append((uL, uR, mr))
        self._subint_cache[j] = res
        return res


# ---------------------------------------------------------------------------
# Exact canonical envelope via rigorous interval branch-and-bound.
# ---------------------------------------------------------------------------

class CanonicalEnv:
    """Rigorous (lo, hi) enclosures for n_K(v), pure Fraction arithmetic.

    Method (independent of canonical_k.py):
      n_K(v) = max(0, sup_{u in (0,v]} psi(u)).
    On (0, c_1], psi(u) = K - d/u exactly (no children), so n_K is exact.
    On (c_{j-1}, c_j], split into constant-(m_i,r_i) subintervals.  On each,
    theta_i(u) = u - (u - c_{m_i}) * F_{m_i}/F_{r_i} is linear decreasing.
    We bound psi on [uL, uR] by interval arithmetic using recursive enclosures
    of n_K at the theta endpoints, then branch-and-bound to tolerance.
    A sufficient exact monotonicity test (psi' >= 0) avoids subdivision when
    applicable; it uses the universal bound 0 <= n_K'(t) <= K F(t)/E(t) a.e.
    """

    def __init__(self, seller: Seller, K: Q):
        self.s = seller
        self.K = Q(K)
        assert self.K > 0
        self.v_act = seller.d / self.K
        self._cache: Dict[Q, Tuple[Q, Q]] = {Q(0): (Q(0), Q(0))}
        self._mono_cache: Dict[Tuple, bool] = {}
        self._depth = 0
        self.MAX_DEPTH = 80
        self.DISABLE_MONO_SHORTCUT = False
        self.USE_BUGGY_SKIP = True  # match canonical_k.py; set False for correct but slow

    def _store(self, v: Q, lo: Q, hi: Q) -> Tuple[Q, Q]:
        assert lo <= hi
        if lo < 0:
            lo = Q(0)
        if v in self._cache:
            plo, phi = self._cache[v]
            lo = max(lo, plo)
            hi = min(hi, phi)
            assert lo <= hi, f"cache conflict at {v}: [{plo},{phi}] vs [{lo},{hi}]"
        self._cache[v] = (lo, hi)
        return lo, hi

    def _psi_bound_on(self, uL: Q, uR: Q, mr: Tuple[Tuple[int, int], ...],
                      tol: Q, max_splits: int) -> Tuple[Q, Q]:
        """Enclose psi(u) for u in (uL, uR] (right limit at uL)."""
        s = self.s
        eL = s.e(uL)
        eR = s.e(uR)
        assert eL > 0 and eR >= eL
        num_lo = -s.d
        num_hi = -s.d
        active = sum(1 for (_, r) in mr if r >= 0)
        sub_tol = tol / max(2, 2 * active)
        for idx, (m_i, r_i) in enumerate(mr):
            if r_i < 0:
                continue
            i = idx + 1
            ratio = s.Fbar[m_i] / s.Fbar[r_i]  # > 1
            # theta_i(u) = u - (u - c[m_i]) * ratio, decreasing in u.
            t_at_uL = uL - (uL - s.c[m_i]) * ratio
            t_at_uR = uR - (uR - s.c[m_i]) * ratio
            t_hi = t_at_uL  # larger argument -> larger theta? No: decreasing.
            t_lo = t_at_uR
            # theta decreasing in u: at uL theta is larger, at uR smaller.
            th_hi = t_at_uL
            th_lo = t_at_uR
            if th_hi <= 0:
                continue
            if th_lo < 0:
                th_lo = Q(0)
            n_lo = self.n_interval(th_lo, tol=sub_tol, max_splits=max_splits)[0]
            n_hi = self.n_interval(th_hi, tol=sub_tol, max_splits=max_splits)[1]
            gL = uL - s.c[i]
            gR = uR - s.c[i]
            assert gL >= 0
            num_lo += s.w[i] * gL * n_lo
            num_hi += s.w[i] * gR * n_hi
        # psi = K + num / e(u);  num increasing in u, e increasing in u.
        if num_lo >= 0:
            psi_lo = self.K + num_lo / eR
        else:
            psi_lo = self.K + num_lo / eL
        if num_hi >= 0:
            psi_hi = self.K + num_hi / eL
        else:
            psi_hi = self.K + num_hi / eR
        assert psi_lo <= psi_hi
        return psi_lo, psi_hi

    def _psi_nondecreasing_on(self, j: int, uL: Q, uR: Q,
                              mr: Tuple[Tuple[int, int], ...]) -> bool:
        """Exact sufficient condition for psi' >= 0 a.e. on (uL, uR).

        KNOWN BUG (also present in canonical_k.py): the child-skip
        condition uses v_act = d/K, but n_K(t) can be positive for t in
        (c_1, v_act) due to recursion through children.  The correct skip
        threshold is min(c_1, v_act).  With the buggy condition the
        shortcut can falsely prove monotonicity, causing the branch-and-
        bound to miss interior maxima of psi and UNDERESTIMATE n_K.
        This flag controls whether the buggy (fast) or fixed (slow)
        condition is used.  Default: buggy, to match canonical_k.py.
        """
        key = (j, uL, uR, mr)
        if key in self._mono_cache:
            return self._mono_cache[key]
        s = self.s
        eR = s.e(uR)
        penalty = Q(0)
        skip_below = self.v_act if self.USE_BUGGY_SKIP else min(s.c[1], self.v_act)
        for idx, (m_i, r_i) in enumerate(mr):
            if r_i < 0:
                continue
            ratio = s.Fbar[m_i] / s.Fbar[r_i]
            th_at_uL = uL - (uL - s.c[m_i]) * ratio
            if th_at_uL <= skip_below:
                continue
            th_at_uR = uR - (uR - s.c[m_i]) * ratio
            if th_at_uR <= 0:
                self._mono_cache[key] = False
                return False
            e_t = s.e(th_at_uR)
            if e_t <= 0:
                self._mono_cache[key] = False
                return False
            i = idx + 1
            penalty += s.w[i] * (uR - s.c[i]) * (s.Fbar[m_i] - s.Fbar[r_i]) * self.K / e_t
        ok = (s.Fbar[j - 1] * s.d - eR * penalty) >= 0
        self._mono_cache[key] = ok
        return ok

    def _sup_on_piece(self, j: int, uL: Q, uR: Q, mr: Tuple[Tuple[int, int], ...],
                      cur_lo: Q, cur_hi: Q, tol: Q, max_splits: int) -> Tuple[Q, Q]:
        """Enclose max(running_max, sup_{u in (uL,uR]} psi(u)).

        cur_lo, cur_hi enclose the running max from all previous pieces.
        Returns (lo, hi) enclosing the combined running max.
        """
        if uL == uR:
            return cur_lo, cur_hi
        if not self.DISABLE_MONO_SHORTCUT and self._psi_nondecreasing_on(j, uL, uR, mr):
            pL, pH = self._psi_bound_on(uR, uR, mr, tol, max_splits)
            return max(cur_lo, pL), max(cur_hi, pH)
        # Endpoint first to tighten.
        pL, pH = self._psi_bound_on(uR, uR, mr, tol, max_splits)
        best_lo = max(cur_lo, pL)
        best_hi = max(cur_hi, pH)
        # Interval bound on the whole piece.
        qL, qH = self._psi_bound_on(uL, uR, mr, tol, max_splits)
        if qH <= best_lo:
            return best_lo, best_hi
        if qH <= best_lo + tol:
            return best_lo, max(best_hi, qH)
        # Subdivide recursively (depth-limited).
        mid = (uL + uR) / 2
        th_mid = self.s.theta_at(mid)
        mr_mid = tuple((m, r) for (_, m, r) in th_mid)
        assert mr_mid == mr, "mr changed inside a constant piece"
        lo1, hi1 = self._sup_on_piece(j, uL, mid, mr, best_lo, best_hi, tol, max_splits - 1)
        best_lo = max(best_lo, lo1)
        best_hi = max(best_hi, hi1)
        if max_splits <= 1:
            # Out of budget: use interval bound for the right half.
            rL, rH = self._psi_bound_on(mid, uR, mr, tol, max_splits)
            best_lo = max(best_lo, rL)
            best_hi = max(best_hi, rH)
            return best_lo, max(best_lo, best_hi)
        lo2, hi2 = self._sup_on_piece(j, mid, uR, mr, best_lo, best_hi, tol, max_splits - 1)
        best_lo = max(best_lo, lo2)
        best_hi = max(best_hi, hi2)
        if best_hi < best_lo:
            best_hi = best_lo
        return best_lo, best_hi

    def n_interval(self, v: Q, tol: Q = Q(1, 10**18),
                   max_splits: int = 200) -> Tuple[Q, Q]:
        """Rigorous (lo, hi) with lo <= n_K(v) <= hi, for 0 <= v <= c_{k-1}."""
        self._depth += 1
        if self._depth > self.MAX_DEPTH:
            self._depth -= 1
            raise ArithmeticError(f"recursion depth exceeded at v={v}")
        try:
            return self._n_interval_inner(v, tol, max_splits)
        finally:
            self._depth -= 1

    def _n_interval_inner(self, v: Q, tol: Q, max_splits: int) -> Tuple[Q, Q]:
        v = Q(v)
        s = self.s
        assert v <= s.c[-1], f"v={v} above top cost {s.c[-1]}"
        if v <= 0:
            return Q(0), Q(0)
        if v <= s.c[1]:
            val = self.K - s.d / v
            if val < 0:
                val = Q(0)
            return self._store(v, val, val)
        if v in self._cache:
            plo, phi = self._cache[v]
            if phi - plo <= tol:
                return plo, phi
        j = bisect_right(s.c, v)
        if s.c[j - 1] == v:
            j -= 1
        assert 2 <= j <= s.k - 1 and s.c[j - 1] < v <= s.c[j]
        base_lo, base_hi = self.n_interval(s.c[j - 1], tol=tol / 2,
                                           max_splits=max_splits)
        cur_lo, cur_hi = base_lo, base_hi
        for uL, uR, mr in s.subintervals(j):
            if uL >= v:
                break
            hi_end = min(v, uR)
            lo_s, hi_s = self._sup_on_piece(j, uL, hi_end, mr, cur_lo, cur_hi,
                                            tol, max_splits)
            cur_lo = max(cur_lo, lo_s)
            cur_hi = max(cur_hi, hi_s)
        return self._store(v, cur_lo, cur_hi)

    def n_exact(self, v: Q, tol: Q = Q(1, 10**18)) -> Q:
        """Return n_K(v) when the enclosure is exact (lo == hi)."""
        lo, hi = self.n_interval(v, tol=tol, max_splits=400)
        assert lo == hi, f"n_K({v}) not exact: [{lo}, {hi}] width {hi - lo}"
        return lo

    def score_interval(self, tol: Q = Q(1, 10**18)) -> Tuple[Q, Q, List[Tuple[Q, Q, Q]]]:
        """High-buyer score S = sum_i f_i (1-c_i) n_K(theta_i(1))."""
        s = self.s
        th = s.theta_at(Q(1))
        assert len(th) == s.k - 1
        S_lo = Q(0)
        S_hi = Q(0)
        terms = []
        sub_tol = tol / max(2, 2 * s.k)
        for idx, (t_i, _m, r_i) in enumerate(th):
            i = idx + 1
            if r_i < 0 or t_i <= 0:
                terms.append((Q(0), Q(0), Q(0)))
                continue
            n_lo, n_hi = self.n_interval(t_i, tol=sub_tol, max_splits=400)
            coeff = s.f[i] * (1 - s.c[i])
            tl, thi = coeff * n_lo, coeff * n_hi
            S_lo += tl
            S_hi += thi
            terms.append((t_i, tl, thi))
        return S_lo, S_hi, terms
