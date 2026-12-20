#!/usr/bin/env python3
"""Low-cost rigorous interval floor for G = Pi_D * t * cut2 on subboxes.

INNER module for the eight-cost diagonal lower bound (k=8, m=7).
Coordinates are A1-style: (a_1,...,a_7, s) with x = 1-s.

G = Pi_D * t * cut2 is a sum of 35 rational terms, each a polynomial
numerator divided by a product of positive polynomial denominator factors.
No dense polynomial expansion is ever performed.

Two bounding methods on a box B:
  termwise   -- interval-bound each factor of each term, sum the lower bounds
  meanvalue  -- exact value+gradient at center, interval Hessian on B,
                Taylor correction G(x) >= G(c) - r*|grad|_1 - r^2/2*|H|_1

OUTER interface: floor_on_box(box, k_prime, t) returns a Fraction lower
bound for G on the box.  OUTER adds it to their minimum Bernstein control
of H_K on the same box:  bernstein_lo(H_K) + floor_on_box(G) <= min(H_K+G)
= min Pi_D*t*(1-F+cut2).  If the sum is >= 0 on every subbox of a
partition, then 1-S_raw >= 1-F+cut2 >= 0 on the open cube.

All verdicts use exact Fraction or dyadic-interval arithmetic with
assertions.  Run with python3 -B (assertions enabled).
"""
from fractions import Fraction as Q
from math import prod

from a2_hessian import AD, I, SCALE, CENTER
from slack_check import Profile, Evaluation, rounded_center

if not __debug__:
    raise RuntimeError("enable assertions; never run this checker with -O")

M = 7  # number of positive costs


# ---------------------------------------------------------------------------
# Exact pointwise evaluation (reference, uses slack_check.Evaluation)
# ---------------------------------------------------------------------------

def G_exact(p, k_prime, t):
    """Exact Fraction value of Pi_D * t * cut2 at profile p."""
    K = Q(k_prime, t)
    ev = Evaluation(p, K, max_depth=2, exact_depth=1)
    pi_d = prod(p.D)
    return pi_d * t * ev.slack


def H_K_exact(p, k_prime, t):
    """Exact Fraction value of H_K = Pi_D * t * (1-F) at profile p."""
    K = Q(k_prime, t)
    ev = Evaluation(p, K, max_depth=1, exact_depth=0)
    pi_d = prod(p.D)
    return pi_d * t * (1 - ev.forced)


# ---------------------------------------------------------------------------
# Fraction interval arithmetic (exact, for termwise bounds)
# ---------------------------------------------------------------------------

class FIV:
    """Closed Fraction interval with exact endpoints."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if isinstance(lo, FIV):
            self.lo, self.hi = lo.lo, lo.hi
            return
        if hi is None:
            hi = lo
        self.lo = Q(lo)
        self.hi = Q(hi)
        assert self.lo <= self.hi

    @classmethod
    def var(cls, lo, hi):
        return cls(Q(lo), Q(hi))

    def __add__(self, o):
        o = FIV(o)
        return FIV(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __neg__(self):
        return FIV(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + -FIV(o)

    def __rsub__(self, o):
        return FIV(o) + -self

    def __mul__(self, o):
        o = FIV(o)
        c = (self.lo * o.lo, self.lo * o.hi,
             self.hi * o.lo, self.hi * o.hi)
        return FIV(min(c), max(c))

    __rmul__ = __mul__

    def inv(self):
        assert self.lo > 0, "nonpositive interval denominator"
        return FIV(Q(1) / self.hi, Q(1) / self.lo)

    def __truediv__(self, o):
        return self * FIV(o).inv()

    def norm(self):
        """max(|lo|, |hi|) as a Fraction."""
        return max(-self.lo, self.hi)

    def __repr__(self):
        return f"FIV({float(self.lo):.6e}, {float(self.hi):.6e})"


# ---------------------------------------------------------------------------
# Shared expression builder: works with FIV, AD, or plain Fraction values.
# All quantities are built from the 8 input variables (a_1..a_7, s).
# ---------------------------------------------------------------------------

def _build_quantities(v, k_prime, t):
    """Build all derived quantities from input variables v[0..7] = (a_1..a_7, s).

    Works with any numeric type supporting +, -, *, / (Fraction, FIV, AD).
    Returns a dict of lists.  All denominators are positive on the open cube.
    """
    a = list(v[:M])
    s = v[M]
    x = 1 - s
    one = 1 + 0 * s  # multiplicative identity of the right type

    # P_i = prod_{l<=i} (1-a_l),  P_0 = 1
    P = [one]
    for u in a:
        P.append(P[-1] * (1 - u))
    q = P[M]

    # W_i = a_i * x, D_i = s + sum_{l<i} W_l, Z_i = D_i + W_i
    W, D, Z = [], [], []
    running = 0 * s
    for j in range(M):
        D.append(s + running)
        W.append(a[j] * x)
        running = running + W[-1]
        Z.append(s + running)

    Mconst = 1 - q * (1 + running)

    # Lambda_j = t*q*L_j (polynomial).  Lambda_0 = t*M.
    Lambda = [t * Mconst]
    for j in range(1, M):
        Lambda.append(Lambda[-1] * (1 - a[j - 1])
                      + q * k_prime * a[j - 1] * Z[j - 1])

    # Pi_D = prod D_r, and Pi_D/D_i for each i
    pi_d = prod(D)
    pi_d_over = [pi_d / D[i] for i in range(M)]

    return dict(a=a, s=s, x=x, P=P, q=q, W=W, D=D, Z=Z,
                M=Mconst, Lambda=Lambda, pi_d=pi_d, pi_d_over=pi_d_over)


def _term_list(Q_, k_prime, t):
    """Return the list of (numerator, denominator) factor-lists for G.

    Each term is (list_of_num_factors, list_of_den_factors).
    G = sum over terms of (prod num) / (prod den).
    All denominator factors are positive on the open cube.
    """
    a, x, P, q = Q_["a"], Q_["x"], Q_["P"], Q_["q"]
    W, D, Z = Q_["W"], Q_["D"], Q_["Z"]
    Lambda, pi_d_over = Q_["Lambda"], Q_["pi_d_over"]

    terms = []

    # --- G1: Pi_D * t * cut1, 15 terms (i=3..7, j=1..i-2) ---
    # term = W_i * b_ij^2 * Lambda_{j-1} * (Pi_D/D_i) / (Z_j * (Z_j - b_ij))
    for i in range(3, M + 1):       # 1-indexed i
        for j in range(1, i - 1):   # 1-indexed j
            # H_ij = prod_{l=j+1}^{i-1} (1-a_l)   (0-indexed: a[j]..a[i-2])
            H_ij = 1 + 0 * x
            for ell in range(j, i - 1):  # 0-indexed ell = j..i-2
                H_ij = H_ij * (1 - a[ell])
            b_ij = a[j - 1] * x * (1 - H_ij)
            Z_j = Z[j - 1]
            e_u = Z_j - b_ij  # = e(u_ij), polynomial, positive
            num = [W[i - 1], b_ij, b_ij, Lambda[j - 1], pi_d_over[i - 1]]
            den = [Z_j, e_u]
            terms.append((num, den))

    # --- G2: Pi_D * t * cut2_extra ---
    # term(i,j,l) = W_i * b_ij * (Pi_D/D_i) * nu^2 * Lambda_{l-1}
    #               / (e_u * Z_l^2 * P_l^2 * (1-a_j)^2)
    # where nu = a_l * x * (P_l*(1-a_j) - P_j*(1-a_j*H_ij))
    for i in range(3, M + 1):
        for j in range(1, i - 1):
            H_ij = 1 + 0 * x
            for ell in range(j, i - 1):
                H_ij = H_ij * (1 - a[ell])
            b_ij = a[j - 1] * x * (1 - H_ij)
            Z_j = Z[j - 1]
            e_u = Z_j - b_ij
            P_j = P[j]
            one_minus_aj = 1 - a[j - 1]
            for l in range(1, j):  # 1-indexed l = 1..j-1
                P_l = P[l]
                Z_l = Z[l - 1]
                # nu = a_l * x * (P_l*(1-a_j) - P_j*(1-a_j*H_ij))
                nu = a[l - 1] * x * (P_l * one_minus_aj
                                     - P_j * (1 - a[j - 1] * H_ij))
                num = [W[i - 1], b_ij, pi_d_over[i - 1],
                       nu, nu, Lambda[l - 1]]
                den = [e_u, Z_l, Z_l, P_l, P_l,
                       one_minus_aj, one_minus_aj]
                terms.append((num, den))

    return terms


def G_expression(v, k_prime, t):
    """Evaluate G = Pi_D * t * cut2 at variables v (Fraction, FIV, or AD).

    Returns a single value of the same type.  For AD inputs, the result
    carries value, gradient, and Hessian information.
    """
    Q_ = _build_quantities(v, k_prime, t)
    terms = _term_list(Q_, k_prime, t)
    total = 0 * Q_["s"]
    for num, den in terms:
        n = 1 + 0 * Q_["s"]
        for f in num:
            n = n * f
        d = 1 + 0 * Q_["s"]
        for f in den:
            d = d * f
        total = total + n / d
    return total


def H_K_expression(v, k_prime, t):
    """Evaluate H_K = Pi_D * t * (1-F) at variables v (Fraction, FIV, or AD).

    Mirrors build_factored in slack_polynomial.py / build_diagonal in
    a1_diagonal_lower.py, kept in factored form without expansion.
    """
    Q_ = _build_quantities(v, k_prime, t)
    a, q, W, D, Z = Q_["a"], Q_["q"], Q_["W"], Q_["D"], Q_["Z"]
    Mconst = Q_["M"]
    s = Q_["s"]
    one = 1 + 0 * s

    # Lambda recurrence (same as in _build_quantities but built inline
    # to match the R-list structure of build_factored).
    L = t * Mconst  # Lambda_0
    R = [W[0] * L]
    forced = one * t
    for j in range(M):
        forced = forced - q * k_prime * W[j] * (1 + sum(a[:j]))
        if j < M - 1:
            U = L * a[j] * sum(W[j + 1:])
            L = L * (1 - a[j]) + q * k_prime * a[j] * Z[j]
            R.append(U + W[j + 1] * L)
    H = forced
    E = one
    for j in range(M):
        H = H * D[j] + E * R[j]
        E = E * D[j]
    return H


def H_K_interval_floor(box_lo, box_hi, k_prime, t):
    """Rigorous lower bound for H_K on the box via FIV interval arithmetic.

    This is a first-order (O(r) error) bound.  For a tighter O(r^2) bound
    comparable to OUTER's Bernstein control, use H_K_meanvalue_floor.
    """
    v = [FIV.var(box_lo[k], box_hi[k]) for k in range(8)]
    h = H_K_expression(v, k_prime, t)
    return h.lo


def H_K_meanvalue_floor(box_lo, box_hi, k_prime, t):
    """Rigorous lower bound for H_K on the box via mean-value correction.

    Uses the same O(r^2) Taylor technique as meanvalue_floor for G.
    This is a good proxy for OUTER's minimum Bernstein control, which
    also has O(r^2) error on small boxes.
    """
    mid = tuple((Q(box_lo[k]) + Q(box_hi[k])) / 2 for k in range(8))
    r = max((Q(box_hi[k]) - Q(box_lo[k])) / 2 for k in range(8))

    # Exact H_K(c) via Fraction arithmetic.
    h_center = H_K_expression(list(mid), k_prime, t)
    assert isinstance(h_center, Q)

    # AD on the box for gradient and Hessian sup bounds.
    v_box = _ad_vars_from_box(box_lo, box_hi)
    H_box = H_K_expression(v_box, k_prime, t)

    # AD at center for gradient bound.
    v_mid = _ad_vars_at_point(mid)
    H_mid = H_K_expression(v_mid, k_prime, t)
    grad_bound = sum(Q(max(-g.lo, g.hi), SCALE) for g in H_mid.g)
    grad_term = r * grad_bound

    hess_sup = Q(0)
    for i in range(8):
        for j in range(8):
            h = H_box.H[i][j]
            hess_sup += Q(max(-h.lo, h.hi), SCALE)
    hess_term = (r * r / 2) * hess_sup
    return h_center - grad_term - hess_term


# ---------------------------------------------------------------------------
# Method A: termwise interval floor
# ---------------------------------------------------------------------------

def termwise_floor(box_lo, box_hi, k_prime, t):
    """Rigorous lower bound for G on the box via termwise intervals.

    box_lo, box_hi: tuples of 8 Fractions (a_1..a_7, s), lo <= hi.
    Returns a Fraction lower bound for G on the box.

    Method: build each polynomial factor as a FIV on the box, then for each
    term compute prod(num_los) / prod(den_his).  All terms are nonnegative
    on the open cube, so the sum of term lower bounds is a valid lower bound.
    """
    assert len(box_lo) == 8 and len(box_hi) == 8
    v = [FIV.var(box_lo[k], box_hi[k]) for k in range(8)]
    Q_ = _build_quantities(v, k_prime, t)
    terms = _term_list(Q_, k_prime, t)

    total_lo = Q(0)
    for num, den in terms:
        n_lo = Q(1)
        for f in num:
            n_lo *= f.lo
        d_hi = Q(1)
        for f in den:
            assert f.lo > 0, "denominator factor not positive on box"
            d_hi *= f.hi
        assert n_lo >= 0, "numerator factor negative on box"
        total_lo += n_lo / d_hi
    return total_lo


# ---------------------------------------------------------------------------
# Method B: mean-value correction floor
# ---------------------------------------------------------------------------

def _ad_vars_from_box(box_lo, box_hi):
    """Create AD variables on the box (dyadic intervals at 2^-224 scale)."""
    return [AD.var(k, I.bounds(Q(box_lo[k]), Q(box_hi[k])))
            for k in range(8)]


def _ad_vars_at_point(pt):
    """Create AD variables at a single point (degenerate intervals)."""
    return [AD.var(k, I.bounds(Q(pt[k]), Q(pt[k]))) for k in range(8)]


def meanvalue_floor(box_lo, box_hi, k_prime, t, order=2):
    """Rigorous lower bound for G on the box via mean-value correction.

    order=1: G(x) >= G(c) - r * sum_i sup_B |dG/dx_i|
    order=2: G(x) >= G(c) - r * sum_i |dG/dx_i(c)|
                    - (r^2/2) * sum_{i,j} sup_B |d2G/dx_i dx_j|

    where c is the box midpoint and r is the sup-radius (max half-width).
    G(c) is computed exactly with Fraction arithmetic.  Gradient and
    Hessian bounds come from dyadic interval AD (a2_hessian.I/AD) and are
    rigorous upper bounds on the true derivatives.
    Returns a Fraction lower bound.
    """
    assert len(box_lo) == 8 and len(box_hi) == 8
    mid = tuple((Q(box_lo[k]) + Q(box_hi[k])) / 2 for k in range(8))
    r = max((Q(box_hi[k]) - Q(box_lo[k])) / 2 for k in range(8))

    # Exact G(c) via Fraction arithmetic (no interval rounding).
    g_center = G_expression(list(mid), k_prime, t)
    assert isinstance(g_center, Q)

    # AD on the full box: rigorous sup bounds on gradient and Hessian.
    v_box = _ad_vars_from_box(box_lo, box_hi)
    G_box = G_expression(v_box, k_prime, t)

    if order == 1:
        # First-order: G(x) >= G(c) - r * sum_i sup_B |dG/dx_i|
        correction = r * sum(Q(max(-g.lo, g.hi), SCALE) for g in G_box.g)
        return g_center - correction

    # Second-order: gradient bound at center + Hessian sup on box.
    v_mid = _ad_vars_at_point(mid)
    G_mid = G_expression(v_mid, k_prime, t)
    # |dG/dx_i(c)| <= max(|glo|, |ghi|) from the degenerate-interval AD.
    grad_bound = sum(Q(max(-g.lo, g.hi), SCALE) for g in G_mid.g)
    grad_term = r * grad_bound
    hess_sup = Q(0)
    for i in range(8):
        for j in range(8):
            h = G_box.H[i][j]
            hess_sup += Q(max(-h.lo, h.hi), SCALE)
    hess_term = (r * r / 2) * hess_sup
    return g_center - grad_term - hess_term


# ---------------------------------------------------------------------------
# OUTER interface
# ---------------------------------------------------------------------------

def floor_on_box(box_lo, box_hi, k_prime, t, method="auto"):
    """OUTER interface: rigorous lower bound for G = Pi_D*t*cut2 on a box.

    Parameters
    ----------
    box_lo, box_hi : tuple of 8 Fractions
        Box corners in A1 coordinates (a_1,...,a_7, s), lo <= hi componentwise.
        The box must lie in the open cube (all denominators positive).
    k_prime, t : int
        K = k_prime / t is the target odds.
    method : str
        "termwise", "meanvalue1", "meanvalue2", or "auto" (default).
        "auto" computes both termwise and meanvalue2 and returns the better.

    Returns
    -------
    (floor, info) : (Fraction, dict)
        floor is a rigorous lower bound for G on the box.
        info contains method used, both bounds, and timing.

    Usage by OUTER
    --------------
    h_lo = min_bernstein_control(H_K, box)   # OUTER's existing machinery
    g_lo, info = floor_on_box(box_lo, box_hi, k_prime, t)
    assert h_lo + g_lo >= 0   # then Pi_D*t*(1-F+cut2) >= 0 on this box
    """
    import time
    info = {}
    t0 = time.monotonic()

    tw = termwise_floor(box_lo, box_hi, k_prime, t)
    t1 = time.monotonic()
    info["termwise"] = tw
    info["termwise_seconds"] = t1 - t0

    mv1 = meanvalue_floor(box_lo, box_hi, k_prime, t, order=1)
    t2 = time.monotonic()
    info["meanvalue1"] = mv1
    info["meanvalue1_seconds"] = t2 - t1

    mv2 = meanvalue_floor(box_lo, box_hi, k_prime, t, order=2)
    t3 = time.monotonic()
    info["meanvalue2"] = mv2
    info["meanvalue2_seconds"] = t3 - t2

    if method == "termwise":
        best, name = tw, "termwise"
    elif method == "meanvalue1":
        best, name = mv1, "meanvalue1"
    elif method == "meanvalue2":
        best, name = mv2, "meanvalue2"
    else:  # auto
        candidates = [(tw, "termwise"), (mv1, "meanvalue1"), (mv2, "meanvalue2")]
        best, name = max(candidates, key=lambda x: x[0])

    info["method_used"] = name
    info["total_seconds"] = t3 - t0
    return best, info


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------

def _self_test():
    """Verify G_expression and H_K_expression against slack_check.Evaluation."""
    p = rounded_center()

    for k_prime, t in ((227, 50), (204903, 45097), (454361, 100000)):
        # Exact Fraction evaluation via our expression builder
        pt = tuple(p.a) + (p.s,)
        g_ours = G_expression(list(pt), k_prime, t)
        g_ref = G_exact(p, k_prime, t)
        assert g_ours == g_ref, (k_prime, t, float(g_ours), float(g_ref))

        # H_K expression check
        h_ours = H_K_expression(list(pt), k_prime, t)
        h_ref = H_K_exact(p, k_prime, t)
        assert h_ours == h_ref, (k_prime, t, float(h_ours), float(h_ref))

        # FIV point evaluation should match too
        g_fiv = G_expression([FIV(v) for v in pt], k_prime, t)
        assert g_fiv.lo == g_ref and g_fiv.hi == g_ref

        # AD point evaluation should bracket the exact value (dyadic rounding)
        g_ad = G_expression(_ad_vars_at_point(pt), k_prime, t)
        lo_q = Q(g_ad.v.lo, SCALE)
        hi_q = Q(g_ad.v.hi, SCALE)
        assert lo_q <= g_ref <= hi_q, (k_prime, t, float(lo_q), float(g_ref), float(hi_q))

    # Off-center probes
    probes = [
        ([Q(v, 100) for v in (2, 3, 4, 5, 6, 7, 8)], Q(4, 5)),
        ([Q(v, 100) for v in (8, 7, 6, 5, 4, 3, 2)], Q(9, 10)),
    ]
    for a, x in probes:
        p2 = Profile(a, x)
        pt = tuple(p2.a) + (p2.s,)
        for k_prime, t in ((227, 50), (454, 100)):
            g_ours = G_expression(list(pt), k_prime, t)
            g_ref = G_exact(p2, k_prime, t)
            assert g_ours == g_ref, (k_prime, t)

    # Termwise floor on a degenerate box (point) must equal the exact value.
    pt = tuple(p.a) + (p.s,)
    for k_prime, t in ((227, 50), (204903, 45097)):
        tw = termwise_floor(pt, pt, k_prime, t)
        g_ref = G_exact(p, k_prime, t)
        assert tw == g_ref, (k_prime, t, float(tw), float(g_ref))

    # Mean-value floor on a degenerate box must equal the exact value.
    for k_prime, t in ((227, 50), (204903, 45097)):
        mv = meanvalue_floor(pt, pt, k_prime, t, order=2)
        g_ref = G_exact(p, k_prime, t)
        assert mv == g_ref, (k_prime, t, float(mv), float(g_ref))

    # Termwise floor on a small box must be <= exact value at any interior point.
    import random
    random.seed(42)
    for _ in range(20):
        # Random small box around rounded center
        r = Q(1, 10**random.randint(3, 6))
        lo = tuple(max(Q(0), v - r) for v in pt)
        hi = tuple(min(Q(1), v + r) for v in pt)
        # Ensure strict interior
        lo = tuple(max(Q(1, 10**9), v) for v in lo)
        hi = tuple(min(Q(1) - Q(1, 10**9), v) for v in hi)
        for k_prime, t in ((227, 50), (204903, 45097)):
            tw = termwise_floor(lo, hi, k_prime, t)
            mv = meanvalue_floor(lo, hi, k_prime, t, order=2)
            # Both must be <= G at the midpoint
            mid = tuple((lo[k] + hi[k]) / 2 for k in range(8))
            p_mid = Profile(list(mid[:7]), 1 - mid[7])
            g_mid = G_exact(p_mid, k_prime, t)
            assert tw <= g_mid, (float(tw), float(g_mid))
            assert mv <= g_mid, (float(mv), float(g_mid))

            # Also check at 8 random interior points
            for _ in range(8):
                pt_rand = tuple(lo[k] + (hi[k]-lo[k]) * Q(random.randint(1,999), 1000)
                                for k in range(8))
                p_rand = Profile(list(pt_rand[:7]), 1 - pt_rand[7])
                g_rand = G_exact(p_rand, k_prime, t)
                assert tw <= g_rand, (float(tw), float(g_rand))
                assert mv <= g_rand, (float(mv), float(g_rand))

    print("PASS: G_expression matches Evaluation at all test points")
    print("PASS: termwise and meanvalue floors are valid lower bounds")
    print("PASS: degenerate-box floors equal exact values")


if __name__ == "__main__":
    _self_test()
