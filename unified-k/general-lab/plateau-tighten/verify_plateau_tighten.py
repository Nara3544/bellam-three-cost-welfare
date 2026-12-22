#!/usr/bin/env python3
"""Monotone Bellman tightening of the piecewise supersolution (plateau-tighten).

Derives and exactly replays the depth-d live-rank expansion bounds U^(d) of
plateau-excess on the exact k=9, l=2 stress seller of plateau-stress:

    U^(0) = U_pw = 1.138574868253937...  > 1   (plain piecewise supersolution)
    U^(1) < 1                                  (one Bellman expansion)
    U^(2) <= U^(1) < 1                         (two expansions)

Run without -O:
    python3 -B verify_plateau_tighten.py > results.txt

Only the read-only canonical engine is imported. Every proof assertion uses
Fraction or integer-square-root arithmetic; floats appear only in diagnostics.
No git operations or delegated workers are used; only this directory is written.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
import bisect
import sys

if not __debug__:
    raise RuntimeError("run without -O")

ROOT = Path(__file__).resolve().parents[3]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "unified-k" / "breaker"))
import canonical_k as ck  # noqa: E402

T1 = F(448146, 100000)
K_LO = F(44814591370690666, 10**16)
K_HI = F(44814591370690667, 10**16)
SCALE = 10**30
TOL = F(1, 10**12)


def diagnostic(x):
    return f"{float(x):.17g}"


def digest(x):
    return sha256(f"{x.numerator}/{x.denominator}".encode()).hexdigest()


def sqrt_bracket(x, scale=SCALE):
    """Directed rational enclosure lo <= sqrt(x) <= hi."""
    assert x >= 0
    root = isqrt((x.numerator * scale * scale) // x.denominator)
    lo, hi = F(root, scale), F(root + 1, scale)
    assert lo * lo <= x <= hi * hi
    return lo, hi


# ---------------------------------------------------------------------------
# Exact stress seller (plateau-stress parameterization, read-only rebuild).
# ---------------------------------------------------------------------------


def stress_params():
    den = 10**6
    Q = F(828498, den)
    u = F(6415, den)
    c1 = F(84476, den)
    c2 = F(89887, den)
    hazards = [F(x, den) for x in (51364, 65364, 76494, 85070, 91910, 97607)]
    Y = F(900691, den)
    return Q, u, c1, c2, Y, hazards


def build_seller(Q, u, c1, c2, Y, hazards):
    """Exact rational k=9 seller with two low and six live aligned ranks."""
    v = 1 - Q - u
    P = [F(1)]
    for a in hazards:
        P.append(P[-1] * (1 - a))
    q = P[-1]
    profits = [Y] * 6
    costs = [F(0), c1, c2] + [1 - P[i] * profits[i - 1] for i in range(1, 7)]
    masses = [Q * q, u * q, v * q] + [q * hazards[i - 1] / P[i] for i in range(1, 7)]
    seller = ck.ExactSeller.from_cf(costs, masses)
    assert sum(masses) == 1
    assert seller.F[2] == q
    return seller


class RawRecursion:
    """Independent raw recursive replay; not a running-max substitute.

    rec.n(t) <= n_K(t) pointwise (induction: the raw recursion value is
    bounded by the raw source, which is bounded by the running maximum).
    """

    def __init__(self, seller, K, cap=200000):
        self.s = seller
        self.K = K
        self.cache = {}
        self.cap = cap
        self.count = 0

    def n(self, v):
        s = self.s
        if v <= 0:
            return F(0)
        if v in self.cache:
            return self.cache[v]
        self.count += 1
        assert self.count <= self.cap
        if v <= s.c[1]:
            value = max(F(0), self.K - s.d / v)
            self.cache[v] = value
            return value
        numerator = -s.M
        for idx, (t, _mi, ri) in enumerate(s.theta_at(v)):
            i = idx + 1
            if ri < 0 or t <= 0 or s.c[i] >= v:
                continue
            gain = s.f[i] * (v - s.c[i])
            if gain > 0:
                numerator += gain * self.n(t)
        value = max(F(0), self.K + numerator / s.E(v))
        self.cache[v] = value
        return value

    def psi_rec(self, u):
        """Raw source with rec.n children; psi_rec(u) <= psi(u) <= n_K(u)."""
        s = self.s
        num = -s.M
        for idx, (t, _mi, ri) in enumerate(s.theta_at(u)):
            j = idx + 1
            if ri < 0 or t <= 0 or s.c[j] >= u:
                continue
            g = s.f[j] * (u - s.c[j])
            if g > 0:
                num += g * self.n(t)
        return self.K + num / s.E(u)


# ---------------------------------------------------------------------------
# Inherited low-two / high-contact framework (replayed exactly, as in
# plateau-stress).  Returns the parameter dict used by the certificates.
# ---------------------------------------------------------------------------


def live_G(seller, b, x):
    return sum((seller.f[i] * max(F(0), x - (seller.c[i] - b))
                for i in range(3, seller.k)), F(0))


def check_framework(seller, K, N_hi, Lmax_hi, L1max_hi):
    """Scalar hypotheses, high contact, and the low-charge allowance grid."""
    s = seller
    q, p, sr = s.f[:3]
    c, b = s.c[1:3]
    F1, FF = s.F[1], s.F[2]
    M = s.M
    W = p * c + sr * b
    H = p + sr
    A = b * FF - W
    assert H == FF - q
    assert A == q * b + p * (b - c)
    assert A > q * c > M / K
    assert L1max_hi <= Lmax_hi
    h = M / (q * K)
    assert h < c
    vstar = (b * FF - c * F1) / sr
    par = {"q": q, "p": p, "s": sr, "c": c, "b": b, "F1": F1, "F": FF,
           "M": M, "K": K, "N": N_hi, "W": W, "A": A, "H": H, "h": h,
           "Lmax": Lmax_hi, "L1max": L1max_hi, "MoK": M / K, "vstar": vstar}

    # High contact: the b-prefix stays dominant for every live rank.
    gaps = [(1 - b) * FF - (1 - s.c[i]) * s.F[i] for i in range(3, s.k)]
    assert all(gap >= 0 for gap in gaps)
    for i in range(3, s.k):
        for v in (s.c[i], F(1)):
            if v <= b or v > 1:
                continue
            Ab = (v - b) * FF
            live = (v - s.c[i]) * s.F[i]
            assert Ab - live == gaps[i - 3] + (1 - v) * (s.F[i] - FF) >= 0

    # Low-charge regime replay on an exact grid: both regimes and the
    # affine allowance L(v) <= Lmax + s*N*(v-b) of aggregate-low-two (1).
    r = p / q
    points = {b + (1 - b) * F(j, 16) for j in range(1, 17)}
    points.update(s.c[3:])
    points.add(vstar)
    for v in sorted(points):
        if v <= b or v > 1:
            continue
        x = v - b
        Ac, Ab = (v - c) * F1, (v - b) * FF
        actual = s.theta_at(v)
        if Ac >= Ab:
            theta_c = max(F(0), c - r * (v - c))
            theta_b = v - Ab / F1
            assert actual[0][0] == theta_c and actual[1][0] == theta_b
            D1 = q * theta_c
            assert D1 == max(F(0), q * c - p * (v - c))
            if D1 > par["MoK"]:
                L1 = (q * c - D1) * (K - M / D1)
                assert 0 <= L1 <= L1max_hi
            upper = L1max_hi + sr * N_hi * x
        else:
            theta = max(F(0), v - Ab / q)
            assert actual[0][0] == theta and actual[1][0] == theta
            D = max(F(0), b * FF - H * v)
            if D > par["MoK"]:
                L = (A - D) * (K - M / D)
                assert 0 <= L <= Lmax_hi
                upper = Lmax_hi
            else:
                upper = F(0)
        assert upper <= Lmax_hi + sr * N_hi * x
        G = live_G(s, b, x)
        assert s.E(v) == FF * v - W + G
    assert s.E(b) == A and live_G(s, b, F(0)) == 0
    par["gaps"] = gaps
    return par


# ---------------------------------------------------------------------------
# Piecewise-affine supersolution phi_pw (plateau-excess section 4.2), rebuilt
# with directed upper constants N_hi, Lmax_hi.
# ---------------------------------------------------------------------------


def piecewise_certificate(seller, par):
    K, sr, b, M, FF, A = (par[z] for z in ("K", "s", "b", "M", "F", "A"))
    N, Lmax = par["N"], par["Lmax"]
    X = 1 - b
    knots = sorted(set([F(0), X] + [seller.c[i] - b for i in range(3, seller.k)]))
    assert knots[0] == 0 and knots[-1] == X
    pieces = []
    required = N - K
    for xl, xr in zip(knots, knots[1:]):
        assert xl < xr
        mid = (xl + xr) / 2
        active = [i for i in range(3, seller.k) if mid > seller.c[i] - b]
        Gxl = live_G(seller, b, xl)
        Gamma = sum((seller.f[i] for i in active), F(0))
        for x in (xl, mid, xr):
            assert live_G(seller, b, x) == Gxl + Gamma * (x - xl)
        B = A + FF * xl
        R0 = Lmax - M + sr * N * xl + K * Gxl
        R1 = sr * N + K * Gamma
        u = max(required, R0 / B)
        lam = max(F(0), (R1 - FF * u) / B)
        width = xr - xl
        constant = B * u - R0
        linear = B * lam + FF * u - R1
        quadratic = FF * lam
        assert constant >= 0 and linear >= 0 and quadratic >= 0
        for y in (F(0), width / 2, width):
            assert constant + linear * y + quadratic * y**2 >= 0
        right = u + lam * width
        assert right >= required
        pieces.append({"xl": xl, "xr": xr, "u": u, "lam": lam, "right": right})
        required = right
    for left, right in zip(pieces, pieces[1:]):
        assert left["xr"] == right["xl"]
        assert right["u"] >= left["right"]
    return pieces


class PiecewiseBound:
    """Left-continuous piecewise-affine nondecreasing bound on [0, X]."""

    def __init__(self, pieces, X, base):
        self.pieces = pieces
        self.X = X
        self.base = base  # value for x <= 0 (the N-K clip)

    def eval(self, x):
        if x <= 0:
            return self.base
        if x >= self.X:
            return self.pieces[-1]["right"]
        for piece in self.pieces:
            if x <= piece["xr"]:
                return piece["u"] + piece["lam"] * (x - piece["xl"])
        raise AssertionError(x)

    def affine(self, x):
        """Local affine coefficients (a, b) with eval(x') = a*x' + b near x."""
        assert 0 < x < self.X
        for piece in self.pieces:
            if x <= piece["xr"]:
                return piece["lam"], piece["u"] - piece["lam"] * piece["xl"]
        raise AssertionError(x)

    def knots(self):
        ks = sorted(set([p["xl"] for p in self.pieces]
                        + [p["xr"] for p in self.pieces]))
        return [k for k in ks if 0 < k < self.X]


class StepBound:
    """Nondecreasing step bound: value V_l on (x_{l-1}, x_l], base for x<=0."""

    def __init__(self, xs, Vs, base):
        assert len(xs) == len(Vs) and len(xs) >= 1
        assert all(xs[i] < xs[i + 1] for i in range(len(xs) - 1))
        assert all(Vs[i] <= Vs[i + 1] for i in range(len(Vs) - 1))
        assert all(x > 0 for x in xs)
        self.xs = xs
        self.Vs = Vs
        self.base = base

    def _idx(self, x):
        for l in range(len(self.xs)):
            if x <= self.xs[l]:
                return l
        return len(self.xs) - 1

    def eval(self, x):
        if x <= 0:
            return self.base
        return self.Vs[self._idx(x)]

    def affine(self, x):
        assert x > 0
        return F(0), self.eval(x)

    def knots(self):
        return list(self.xs)


# ---------------------------------------------------------------------------
# Bellman tightening machinery.
#
# For a bound phi with Y(w) <= phi(w-b) on (b, tmax] and Y <= N-K on [0, b],
# define (exact adverse-tie thresholds theta_j):
#   h_phi(u) = [Lmax + sN(u-b) + K G(u) - M
#               + sum_{j>=3} g_j(u) phibar(theta_j(u)-b)] / E(u)
#   (T phi)(x) = max(N-K, sup_{u in (b, b+x]} h_phi(u)).
# Lemma 1 (README): psi(u)-K <= h_phi(u) and Y(v) <= (T phi)(v-b).
# ---------------------------------------------------------------------------


class Tightener:
    def __init__(self, seller, par):
        self.s = seller
        self.par = par
        self.K = par["K"]
        self.N = par["N"]
        self.b = par["b"]
        self.sr = par["s"]
        self.M = par["M"]
        self.Lmax = par["Lmax"]
        self.base = self.N - self.K

    def h_point(self, u, bound):
        """Pointwise h_phi(u) with exact adverse-tie thresholds."""
        s = self.s
        b = self.b
        num = (self.Lmax + self.sr * self.N * (u - b)
               + self.K * live_G(s, b, u - b) - self.M)
        for idx, (t, _mi, ri) in enumerate(s.theta_at(u)):
            j = idx + 1
            if j < 3:
                continue
            g = s.f[j] * max(F(0), u - s.c[j])
            if g <= 0:
                continue
            if ri < 0 or t <= 0 or t <= b:
                child = self.base
            else:
                child = bound.eval(t - b)
            num += g * child
        return num / s.E(u)

    def elementary_knots(self, bound, lo, hi):
        """All knots of h_phi on (lo, hi]: live costs, constant-(m,r)
        subinterval boundaries, and preimages under each live theta_j of
        b, 0, and b + (bound knots)."""
        s = self.s
        b = self.b
        knots = {lo, hi}
        for i in range(3, s.k):
            if lo < s.c[i] <= hi:
                knots.add(s.c[i])
        for j in range(2, s.k):
            seglo, seghi = s.c[j - 1], s.c[j]
            if seghi <= lo or seglo >= hi:
                continue
            for (uL, uR, _mr) in s.subintervals(j):
                if uR > lo and uL < hi:
                    knots.add(max(uL, lo))
                    knots.add(min(uR, hi))
        targets = {b, F(0)}
        for k in bound.knots():
            targets.add(b + k)
        for j in range(3, s.k):
            for segj in range(2, s.k):
                seglo, seghi = s.c[segj - 1], s.c[segj]
                if seghi <= lo or seglo >= hi:
                    continue
                for (uL, uR, _mr) in s.subintervals(segj):
                    a = max(uL, lo)
                    bb = min(uR, hi)
                    if a >= bb:
                        continue
                    mid = (a + bb) / 2
                    th = s.theta_at(mid)
                    if j - 1 >= len(th):
                        continue
                    _t, m_j, r_j = th[j - 1]
                    if r_j < 0:
                        continue
                    rho = s.F[m_j] / s.F[r_j]
                    slope = 1 - rho
                    intercept = rho * s.c[m_j]
                    if slope == 0:
                        continue
                    for tgt in targets:
                        upre = (tgt - intercept) / slope
                        if a < upre < bb:
                            knots.add(upre)
        return sorted(knots)

    def interval_coeffs(self, uL, uR, bound):
        """(n0, n1, n2, e0, e1): numerator n0+n1 u+n2 u^2, E = e0+e1 u.

        Asserts exact agreement with the pointwise h at interior probes.
        """
        s = self.s
        b = self.b
        mid = (uL + uR) / 2
        th = s.theta_at(mid)
        Gmid = live_G(s, b, mid - b)
        active = [i for i in range(3, s.k) if mid > s.c[i]]
        Gamma = sum((s.f[i] for i in active), F(0))
        n0 = self.Lmax - self.sr * self.N * b + self.K * (Gmid - Gamma * mid) - self.M
        n1 = self.sr * self.N + self.K * Gamma
        n2 = F(0)
        for idx, (t, m_j, r_j) in enumerate(th):
            j = idx + 1
            if j < 3 or mid <= s.c[j]:
                continue
            g_slope = s.f[j]
            g_int = -s.f[j] * s.c[j]
            if r_j < 0 or t <= 0 or t <= b:
                n0 += g_int * self.base
                n1 += g_slope * self.base
                continue
            rho = s.F[m_j] / s.F[r_j]
            th_slope = 1 - rho
            th_int = rho * s.c[m_j]
            a, bb = bound.affine(t - b)
            ph_slope = a * th_slope
            ph_int = a * (th_int - b) + bb
            n0 += g_int * ph_int
            n1 += g_slope * ph_int + g_int * ph_slope
            n2 += g_slope * ph_slope
        seg = bisect.bisect_right(s.c, mid)
        e1 = s.F[seg - 1]
        e0 = -s._fc_pref[seg]
        assert s.E(mid) == e0 + e1 * mid

        def Nquad(u):
            return n0 + n1 * u + n2 * u * u

        for probe in (mid, (uL + mid) / 2, (mid + uR) / 2):
            assert uL < probe < uR and probe > b
            lhs = Nquad(probe) / (e0 + e1 * probe)
            rhs = self.h_point(probe, bound)
            assert lhs == rhs, (float(probe), float(lhs), float(rhs))
        return n0, n1, n2, e0, e1

    def majorant(self, coeffs, uL, uR):
        """Affine majorant N~ >= N on [uL, uR] and the monotone deg-1/1 bound.

        Returns (sup_ub, hmaj_uL, hmaj_uR, branch, sign, A0, A1) where
        N~(u) = A0 + A1 u, hmaj = N~/E, and sup_{[uL,uR]} h <= sup_ub.

        The numerator N is concave (n2 <= 0): each child product is an
        increasing affine gain times a nonincreasing affine phi o theta_j
        (theta_j has slope 1 - F_m/F_r < 0 and phi slopes are >= 0), so
        n2 = sum f_j * lam_p * (1 - rho_j) <= 0.  Concave N lies below its
        midpoint tangent with the exact identity N~ - N = -n2 (u-mid)^2.
        (Convex N, not expected here, would lie below its secant.)
        hmaj = N~/E has derivative numerator the constant A1 e0 - A0 e1,
        hence is monotone on [uL, uR] and attains its sup at an endpoint.
        """
        n0, n1, n2, e0, e1 = coeffs
        mid = (uL + uR) / 2
        if n2 <= 0:
            branch = "tangent"
            Nm = n0 + n1 * mid + n2 * mid * mid
            Npm = n1 + 2 * n2 * mid
            A1 = Npm
            A0 = Nm - Npm * mid
            for u in (uL, mid, uR):
                diff = (A0 + A1 * u) - (n0 + n1 * u + n2 * u * u)
                assert diff == -n2 * (u - mid) ** 2 and diff >= 0
        else:
            branch = "secant"
            NL = n0 + n1 * uL + n2 * uL * uL
            NR = n0 + n1 * uR + n2 * uR * uR
            A1 = (NR - NL) / (uR - uL)
            A0 = NL - A1 * uL
            for u in (uL, mid, uR):
                assert (A0 + A1 * u) >= (n0 + n1 * u + n2 * u * u)
        sign = A1 * e0 - A0 * e1
        hL = (A0 + A1 * uL) / (e0 + e1 * uL)
        hR = (A0 + A1 * uR) / (e0 + e1 * uR)
        return max(hL, hR), hL, hR, branch, sign, A0, A1

    def build_intervals(self, bound, lo, hi):
        knots = self.elementary_knots(bound, lo, hi)
        intervals = []
        for uL, uR in zip(knots, knots[1:]):
            if uL >= hi:
                break
            uR = min(uR, hi)
            if uR <= uL:
                continue
            coeffs = self.interval_coeffs(uL, uR, bound)
            maj = self.majorant(coeffs, uL, uR)
            intervals.append((uL, uR, coeffs, maj))
        return knots, intervals

    def sup_upto(self, t, bound, knots, intervals):
        """Exact rational upper bound of max(N-K, sup_{u in (b,t]} h(u)).

        Includes every exact knot value in (b, t] and, per elementary
        interval, the majorant endpoints clipped to t (the majorant is
        monotone, so its sup on [uL, min(uR,t)] is at an endpoint and it
        dominates h including all one-sided limits).
        """
        best = self.base
        for k in knots:
            if self.b < k <= t:
                best = max(best, self.h_point(k, bound))
        for (uL, uR, coeffs, maj) in intervals:
            if uL >= t:
                break
            uuR = min(uR, t)
            if uuR <= uL:
                continue
            _sup, hL, _hR, _branch, _sign, A0, A1 = maj
            _n0, _n1, _n2, e0, e1 = coeffs
            h_at_uuR = (A0 + A1 * uuR) / (e0 + e1 * uuR)
            best = max(best, hL, h_at_uuR)
        return best


# ---------------------------------------------------------------------------
# Root score bound at depth d.
# ---------------------------------------------------------------------------


def low_root_term(seller, K, N_hi):
    """Upper bound of L(1) = sum_{i=1,2} g_i(1) n_K(theta_i(1)).

    Low root cutoffs satisfy theta_i(1) < c_i <= b.  For t <= c_1 the
    canonical engine gives n_K(t) = max(0, K - d/t) exactly; otherwise
    n_K(t) <= N_hi.  Zero cutoffs contribute exactly 0.
    """
    s = seller
    root = s.theta_at(F(1))
    total = F(0)
    for i in (1, 2):
        t, _mi, ri = root[i - 1]
        g = s.f[i] * (1 - s.c[i])
        if g <= 0 or ri < 0 or t <= 0:
            continue
        assert t < s.c[i]
        if t <= s.c[1]:
            total += g * max(F(0), K - s.d / t)
        else:
            total += g * N_hi
    return total


def root_bound(seller, par, Phi, tmax):
    """U = L(1) + sum_{i>=3} g_i(1) * (K + Phi(t_i)) (N_hi term if t_i <= b)."""
    s = seller
    K, b, N_hi = par["K"], par["b"], par["N"]
    root = s.theta_at(F(1))
    U = low_root_term(s, K, N_hi)
    per_rank = []
    for i in range(3, s.k):
        t, _mi, ri = root[i - 1]
        g = s.f[i] * (1 - s.c[i])
        if g <= 0 or ri < 0 or t <= 0:
            per_rank.append((i, t, g, None, F(0)))
            continue
        if t <= b:
            per_rank.append((i, t, g, N_hi - K, g * N_hi))
            U += g * N_hi
        else:
            assert t <= tmax
            phi = Phi(t)
            per_rank.append((i, t, g, phi, g * (K + phi)))
            U += g * (K + phi)
    return U, per_rank


# ---------------------------------------------------------------------------
# Top-level per-seller computation.
# ---------------------------------------------------------------------------


def compute_seller(seller, K, label, engine_tol=TOL, engine_splits=5000,
                   want_depth2=True, sanity=False):
    s = seller
    b = s.c[2]
    q, p, sr = s.f[:3]
    c = s.c[1]
    FF = s.F[2]
    A = b * FF - (p * c + sr * b)
    env = ck.ExactCanonicalEnv(s, K)
    Nlo, Nhi = env.n_interval(b, tol=engine_tol, max_splits=engine_splits)
    loA, _hiA = sqrt_bracket(K * s.M * A)
    lo1, _hi1 = sqrt_bracket(K * s.M * q * c)
    Lmax_hi = K * A + s.M - 2 * loA
    L1max_hi = K * q * c + s.M - 2 * lo1
    par = check_framework(s, K, Nhi, Lmax_hi, L1max_hi)
    pieces = piecewise_certificate(s, par)
    tig = Tightener(s, par)

    root = s.theta_at(F(1))
    live_ts = []
    for i in range(3, s.k):
        t, _mi, ri = root[i - 1]
        g = s.f[i] * (1 - s.c[i])
        if g > 0 and ri >= 0 and t > b:
            live_ts.append(t)
    tmax = max(live_ts) if live_ts else b

    bound0 = PiecewiseBound(pieces, 1 - b, tig.base)

    def Phi0(t):
        return bound0.eval(t - b)

    U0, per0 = root_bound(s, par, Phi0, tmax)

    # depth 1: one Bellman expansion of phi_pw
    knots1, intervals1 = tig.build_intervals(bound0, b, tmax)

    def Phi1(t):
        return tig.sup_upto(t, bound0, knots1, intervals1)

    U1, per1 = root_bound(s, par, Phi1, tmax)

    # grid completeness check: the sup bound dominates pointwise h on a grid
    grid_ok = 0
    for t in live_ts:
        bound_t = Phi1(t)
        for gi in range(1, 65):
            u = b + (t - b) * F(gi, 64)
            assert bound_t >= tig.h_point(u, bound0), (float(u), label)
            grid_ok += 1

    result = {"label": label, "K": K, "N_lo": Nlo, "N_hi": Nhi, "par": par,
              "U0": U0, "U1": U1, "per0": per0, "per1": per1,
              "knots1": knots1, "intervals1": intervals1, "tig": tig,
              "bound0": bound0, "tmax": tmax, "pieces": pieces,
              "grid_ok": grid_ok, "live_ts": live_ts}

    # depth 2: step majorant of T phi_pw, then a second expansion
    if want_depth2 and live_ts:
        ks = [k for k in knots1 if b < k <= tmax]
        xs = [k - b for k in ks]
        Vs = [tig.sup_upto(k, bound0, knots1, intervals1) for k in ks]
        step = StepBound(xs, Vs, tig.base)
        knots2, intervals2 = tig.build_intervals(step, b, tmax)

        def Phi2(t):
            return tig.sup_upto(t, step, knots2, intervals2)

        U2, per2 = root_bound(s, par, Phi2, tmax)
        for t in live_ts:
            bound_t = Phi2(t)
            for gi in range(1, 65):
                u = b + (t - b) * F(gi, 64)
                assert bound_t >= tig.h_point(u, step), (float(u), label, "d2")
        result.update({"U2": U2, "per2": per2, "step": step,
                       "knots2": knots2, "intervals2": intervals2})

    if sanity:
        lo, hi, _terms = env.score_interval(tol=engine_tol,
                                            max_splits=engine_splits)
        assert lo == hi
        rec = RawRecursion(s, K)
        S = lo
        trueY = {}
        for i in range(3, s.k):
            t, _mi, ri = root[i - 1]
            if ri < 0 or t <= 0:
                trueY[i] = -K
                continue
            nlo, nhi = env.n_interval(t, tol=engine_tol,
                                      max_splits=engine_splits)
            assert nlo == nhi
            assert rec.n(t) == nlo
            trueY[i] = nlo - K
        result["S"] = S
        result["trueY"] = trueY
        assert result["U0"] >= S
        assert result["U1"] >= S
        if "U2" in result:
            assert result["U2"] >= S
        for (i, t, g, phi, _term) in per1:
            if phi is not None and t > b and g > 0:
                assert phi >= trueY[i], (i, float(phi), float(trueY[i]))
        # Lemma 1 sample check: h >= psi_rec - K at knots and midpoints
        # (psi_rec <= psi, so this is a necessary condition of Lemma 1).
        probes = set()
        for k in knots1:
            if b < k <= tmax:
                probes.add(k)
        for (uL, uR, _c, _m) in intervals1:
            probes.add((uL + uR) / 2)
        n_checked = 0
        for u in sorted(probes):
            if u <= b or u > tmax:
                continue
            h = tig.h_point(u, bound0)
            assert h >= rec.psi_rec(u) - K, (float(u), float(h))
            n_checked += 1
        result["lemma1_probes"] = n_checked
    return result


# ---------------------------------------------------------------------------
# Neighborhood study: exact pointwise certificates on perturbed sellers.
# ---------------------------------------------------------------------------


def try_certify(Q, u, c1, c2, Y, hazards, K):
    """Return (status, U1, margin, info); status in
    invalid / out-of-class / certified / failed."""
    try:
        seller = build_seller(Q, u, c1, c2, Y, hazards)
    except AssertionError as e:
        return ("invalid", None, None, str(e)[:60])
    try:
        res = compute_seller(seller, K, "perturb", engine_tol=F(1, 10**10),
                             engine_splits=2000, want_depth2=False,
                             sanity=False)
    except AssertionError as e:
        return ("out-of-class", None, None, str(e)[:60])
    U1 = res["U1"]
    margin = 1 - U1
    status = "certified" if U1 < 1 else "failed"
    return (status, U1, margin, "")


def neighborhood_study(K):
    Q0, u0, c10, c20, Y0, haz0 = stress_params()
    names = ["Q", "u", "c1", "c2", "Y", "a1", "a2", "a3", "a4", "a5", "a6"]
    base = [Q0, u0, c10, c20, Y0] + list(haz0)
    deltas = [F(1, 10**6), F(1, 10**5), F(1, 10**4), F(1, 10**3),
              F(5, 10**3), F(1, 10**2), F(5, 10**2)]
    print("\n=== Uniform-neighborhood seek: exact pointwise certificates ===")
    print(f"K = {diagnostic(K)}; single-parameter perturbations +/- delta")
    summary = []
    for d in deltas:
        n_cert = 0
        n_total = 0
        n_class = 0
        n_failed = 0
        min_margin = None
        worst = None
        for pi in range(len(base)):
            for sign in (1, -1):
                params = list(base)
                params[pi] = params[pi] + sign * d
                Q, u, c1, c2, Y = params[:5]
                hazards = params[5:]
                status, U1, margin, info = try_certify(Q, u, c1, c2, Y,
                                                       hazards, K)
                n_total += 1
                if status in ("certified", "failed"):
                    n_class += 1
                if status == "failed":
                    n_failed += 1
                if status == "certified":
                    n_cert += 1
                    if min_margin is None or margin < min_margin:
                        min_margin = margin
                        worst = f"{names[pi]}{'+' if sign > 0 else '-'}"
        summary.append((d, n_cert, n_class, n_total, min_margin, worst))
        mm = diagnostic(min_margin) if min_margin is not None else "n/a"
        print(f"  delta={diagnostic(d)}: in-class {n_class}/{n_total}, "
              f"certified {n_cert}/{n_total}, failed {n_failed}, "
              f"min margin={mm}, worst={worst}")
    # joint (all-parameter) seeded random perturbations
    import random
    rng = random.Random(20261219)
    print("  joint all-parameter perturbations (seeded rng, 24 trials each):")
    for d in (F(1, 10**4), F(5, 10**4), F(1, 10**3)):
        n_cert = 0
        n_class = 0
        n_failed = 0
        min_margin = None
        trials = 24
        for _ in range(trials):
            params = [b0 + F(rng.randint(-10**6, 10**6), 10**6) * d
                      for b0 in base]
            Q, u, c1, c2, Y = params[:5]
            hazards = params[5:]
            status, U1, margin, info = try_certify(Q, u, c1, c2, Y,
                                                   hazards, K)
            if status in ("certified", "failed"):
                n_class += 1
            if status == "failed":
                n_failed += 1
            if status == "certified":
                n_cert += 1
                if min_margin is None or margin < min_margin:
                    min_margin = margin
        mm = diagnostic(min_margin) if min_margin is not None else "n/a"
        print(f"  joint delta={diagnostic(d)}: in-class {n_class}/{trials}, "
              f"certified {n_cert}/{trials}, failed {n_failed}, "
              f"min margin={mm}")
    return summary


def k_grid_study():
    Q0, u0, c10, c20, Y0, haz0 = stress_params()
    print("\n=== K-neighborhood: exact U^(1) on a K grid (fixed seller) ===")
    rows = []
    for j in range(-8, 15):
        K = K_LO + F(j, 100)
        status, U1, margin, info = try_certify(Q0, u0, c10, c20, Y0, haz0, K)
        rows.append((K, status, U1, margin))
        u1s = diagnostic(U1) if U1 is not None else "n/a"
        ms = diagnostic(margin) if margin is not None else "n/a"
        print(f"  K={diagnostic(K)}: {status:12s} U1={u1s} margin={ms} {info}")
    certified = [r for r in rows if r[1] == "certified"]
    if certified:
        monos = all(certified[i][2] <= certified[i + 1][2]
                    for i in range(len(certified) - 1))
        print(f"  U^(1)(K) monotone nondecreasing on the certified grid: {monos}")
    return rows


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main():
    print("=== Plateau tighten: monotone Bellman tightening of phi_pw ===")
    Q0, u0, c10, c20, Y0, haz0 = stress_params()
    seller = build_seller(Q0, u0, c10, c20, Y0, haz0)
    results = {}
    for label, K in (("K_LO", K_LO), ("K_HI", K_HI), ("T1", T1)):
        res = compute_seller(seller, K, label, sanity=True)
        results[label] = res
        S = res["S"]
        print(f"\nPASS {label}: K={diagnostic(K)}")
        print(f"  N=[{diagnostic(res['N_lo'])},{diagnostic(res['N_hi'])}] "
              f"(zero-width: {res['N_lo'] == res['N_hi']})")
        print(f"  S={diagnostic(S)} (exact engine, zero-width)")
        print(f"  U^(0)=Upw={diagnostic(res['U0'])}  "
              f"U^(0)-1={diagnostic(res['U0'] - 1)}")
        print(f"  U^(1)={diagnostic(res['U1'])}  "
              f"U^(1)-1={diagnostic(res['U1'] - 1)}")
        if "U2" in res:
            print(f"  U^(2)={diagnostic(res['U2'])}  "
                  f"U^(2)-1={diagnostic(res['U2'] - 1)}")
        print(f"  slacks: U0-S={diagnostic(res['U0'] - S)} "
              f"U1-S={diagnostic(res['U1'] - S)}"
              + (f" U2-S={diagnostic(res['U2'] - S)}" if "U2" in res else ""))
        print(f"  elementary knots depth1={len(res['knots1'])}"
              + (f" depth2={len(res['knots2'])}" if "knots2" in res else ""))
        print(f"  grid dominance checks passed: {res['grid_ok']}")
        print(f"  Lemma-1 sample probes passed: {res['lemma1_probes']}")
        print(f"  sha256 U0={digest(res['U0'])}")
        print(f"  sha256 U1={digest(res['U1'])}"
              + (f" U2={digest(res['U2'])}" if "U2" in res else ""))
        assert res["U0"] > 1
        assert res["U1"] < 1
        assert res["U1"] <= res["U0"]
        if "U2" in res:
            assert res["U2"] < 1
        print("  per-rank (i, t_i, gain, phi^(1), true Y, term1):")
        for (i, t, g, phi, term) in res["per1"]:
            ty = res["trueY"].get(i)
            phis = diagnostic(phi) if phi is not None else "na"
            tys = diagnostic(ty) if ty is not None else "na"
            print(f"    i={i} t={diagnostic(t)} g={diagnostic(g)} "
                  f"phi1={phis} trueY={tys} term={diagnostic(term)}")

    print("\n=== Depth quantification (K_LO) ===")
    r = results["K_LO"]
    print(f"  depth 0 (phi_pw):         U={diagnostic(r['U0'])}  (>1: fails)")
    print(f"  depth 1 (one expansion):  U={diagnostic(r['U1'])}  (<1: certified)")
    if "U2" in r:
        print(f"  depth 2 (two expansions): U={diagnostic(r['U2'])}"
              f"  (<= U1: {r['U2'] <= r['U1']})")
    print(f"  exact score:              S={diagnostic(r['S'])}")
    print("  minimal depth needed for U<1 on this seller: 1")

    neighborhood_study(K_LO)
    k_grid_study()
    print("\nALL EXACT CHECKS PASSED")
    print("Scope: inherited low-two/high-contact hypotheses replayed exactly;")
    print("neighborhood entries are pointwise-exact certificates on a grid,")
    print("not a continuum interval proof.")


if __name__ == "__main__":
    main()
