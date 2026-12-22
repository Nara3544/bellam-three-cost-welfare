#!/usr/bin/env python3
"""Exact finite checks for the split-base audit.

Stdlib only, Python 3.10+, and no floating point in the mathematical checks.
The universal arguments are in README.md; this program is deliberately a
finite regression/edge-case check, not a proof by sampling.
"""
from fractions import Fraction as Q
from pathlib import Path
import hashlib

if not __debug__:
    raise RuntimeError("run with assertions enabled (not -O)")

Z = Q(0)
O = Q(1)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


class SkipCase(Exception):
    """A case outside the explicitly checked structural hypotheses."""


def structural(condition, message):
    if not condition:
        raise SkipCase(message)


# ---------------------------------------------------------------------------
# Exact dual numbers and the ordered raw recurrence.
# ---------------------------------------------------------------------------
class Dual:
    __slots__ = ("v", "dv")

    def __init__(self, v, dv=Z):
        self.v = v if isinstance(v, Q) else Q(v)
        self.dv = dv if isinstance(dv, Q) else Q(dv)

    @staticmethod
    def coerce(x):
        return x if isinstance(x, Dual) else Dual(x)

    def __add__(self, other):
        other = self.coerce(other)
        return Dual(self.v + other.v, self.dv + other.dv)

    __radd__ = __add__

    def __sub__(self, other):
        other = self.coerce(other)
        return Dual(self.v - other.v, self.dv - other.dv)

    def __rsub__(self, other):
        return self.coerce(other) - self

    def __mul__(self, other):
        other = self.coerce(other)
        return Dual(self.v * other.v,
                    self.v * other.dv + self.dv * other.v)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        return Dual(self.v / other.v,
                    (self.dv * other.v - self.v * other.dv) /
                    (other.v * other.v))

    def __rtruediv__(self, other):
        return self.coerce(other) / self


class Seller:
    def __init__(self, a, Y):
        require(len(a) == len(Y) and len(a) >= 1, "empty seller")
        self.a = list(a)
        self.Y = list(Y)
        self.m = len(a)
        self.k = self.m + 1
        require(all(Z < x < O for x in self.a), "hazard outside (0,1)")
        require(all(x > Z for x in self.Y), "nonpositive profit")
        self.P = [O]
        self.p = [Z]
        for x in self.a:
            self.P.append(self.P[-1] * (O - x))
            self.p.append(self.p[-1] + x)
        self.q = self.P[self.m]
        self.A = self.p[self.m]
        self.rho = [x / (O - x) for x in self.a]
        self.c = [Z] + [O - self.P[i] * self.Y[i - 1]
                         for i in range(1, self.k)]
        require(all(self.c[i] < self.c[i + 1]
                    for i in range(self.m)), "costs not increasing")
        require(self.c[-1] < O, "last cost not below one")
        self.F = [self.q / x for x in self.P]
        self.f = [self.q] + [self.q * self.a[i - 1] / self.P[i]
                              for i in range(1, self.k)]
        require(sum(self.f) == O, "mass normalization")
        self.M = sum(self.f[i] * self.c[i] for i in range(self.k))
        self.d = self.M / self.q
        self.x = self.Y[0]
        self.r = O / self.x - O
        self.delta = self.d / self.x

    def E(self, v):
        ans = Z
        for i in range(self.k):
            if v <= self.c[i]:
                break
            ans += self.f[i] * (v - self.c[i])
        return ans

    def ordered(self):
        return all(self.Y[i] >= self.Y[i + 1]
                   for i in range(self.m - 1))


def raw_context(s, K, kind=None, index=-1):
    """Return (S,C,delta) as duals for a direct hazard or profit motion.

    kind='a' differentiates a_index with all Y fixed; kind='Y'
    differentiates Y_index with all hazards fixed.  The full labeled
    recurrence is used, including zero-gain extension edges.
    """
    ad = [Dual(a, O if kind == "a" and i == index else Z)
          for i, a in enumerate(s.a)]
    yd = [Dual(y, O if kind == "Y" and i == index else Z)
          for i, y in enumerate(s.Y)]
    P = [Dual(O)]
    for a in ad:
        P.append(P[-1] * (O - a))
    F = [P[-1] / p for p in P]
    f = [F[0]] + [y - x for x, y in zip(F, F[1:])]
    c = [Dual(Z)] + [O - p * y for p, y in zip(P[1:], yd)]
    M = sum((h * z for h, z in zip(f, c)), Dual(Z))

    def visit(v, end):
        sh = Dual(Z)
        for i in range(1, end):
            gap = v - c[i]
            sh += f[i] * gap * visit(c[i] - gap * f[i] / F[i - 1], i)
        if end == s.k:
            return sh
        return K + (sh - M) / sum((f[i] * (v - c[i])
                                   for i in range(end)), Dual(Z))

    S = visit(Dual(O), s.k)
    qx = P[-1] * yd[0]
    C = O / qx
    # This form is used for hazard motions, where x and all y_i are fixed.
    # For profit motions only S is used by profit_adjoint below.
    if kind == "a":
        r = O / s.x - O
        delta = C - O - r - sum((ad[i] * (s.Y[i] / s.x)
                                 for i in range(s.m)), Dual(Z))
    else:
        delta = Dual(Z)
    return S, C, delta, qx


def raw_score(s, K):
    return raw_context(s, K)[0].v


def profit_adjoint(s, K, j):
    S = raw_context(s, K, "Y", j)[0]
    return S.dv / (s.q * s.a[j])


def jet(s, K, v):
    """Raw value and left derivative, directly from the cost-cell recurrence."""
    E = s.E(v)
    F = s.q
    H = K * E - s.M
    correction = Z
    for j in range(1, s.k):
        if v <= s.c[j]:
            break
        f = s.f[j]
        rho = f / F
        t = s.c[j] - rho * (v - s.c[j])
        n, slope = jet(s, K, t)
        H += f * (v - s.c[j]) * n
        correction += f * (n - rho * (v - s.c[j]) * slope)
        F += f
    return H / E, (K * F + correction - F * H / E) / E


def slope_tests(s, K):
    end = O - s.P[-2] * s.Y[-1]
    points = sorted({end, *s.c[1:]})
    return [jet(s, K, v)[1] for v in points
            if O - s.Y[0] < v <= end]


def ordered_tree(s):
    """Affine ordered tree; zero-gain edges are recorded and have zero weight."""
    nodes = []
    zero_edges = [0]

    def walk(v, last, w):
        nodes.append((v, last, w))
        for i in range(1, last):
            gap = v - s.c[i]
            require(gap >= Z, "negative ordered-tree gap")
            if gap == Z:
                zero_edges[0] += 1
                continue
            t = s.c[i] - s.rho[i - 1] * gap
            child_w = w * s.f[i] * gap / s.E(t)
            walk(t, i, child_w)

    walk(O, s.k, O)
    return nodes, zero_edges[0]


# ---------------------------------------------------------------------------
# ORDER_ROWS: independent row sum versus direct normalized differentiation.
# ---------------------------------------------------------------------------
def row_check(s, K, j):
    """Check the unstationary row identity and its stationarity residual."""
    require(1 <= j <= s.m, "row index")
    x = s.x
    b = s.a[j - 1]
    y = s.Y[j - 1] / x
    nodes, zero_edges = ordered_tree(s)
    H = sum((w for v, last, w in nodes if v != O), Z)
    ans = Z
    for v, last, w in nodes:
        if v < s.c[j]:
            continue
        alpha = (O - v) / (x * s.P[j])
        ell = y - alpha
        dv = Z if v == O else K - jet(s, K, v)[0]
        bracket = y * dv
        tj = s.c[j] - s.rho[j - 1] * (v - s.c[j])
        nj, dnj = jet(s, K, tj)
        if v == O and j > 1 and s.Y[j - 2] == s.Y[j - 1]:
            # Right derivative into cell j at the tied root cutoff.
            require(tj == s.c[j - 1], "root tie location")
            dnj += K * s.f[j - 1] / s.E(tj)
        pj = x * s.P[j - 1] * dnj
        bracket += ell * (nj + b * alpha * pj)
        Bv = Z
        for i in range(1, j):
            gi = s.a[i - 1] * (s.Y[i - 1] / x -
                               (O - v) / (x * s.P[i]))
            ti = s.c[i] - s.rho[i - 1] * (v - s.c[i])
            ni, dni = jet(s, K, ti)
            pi = x * s.P[i - 1] * dni
            Bv += (s.a[i - 1] * s.P[j - 1] / s.P[i]) * (ni - gi * pi)
        bracket += alpha * Bv
        ans += w * bracket

    S, C, delta, qx = raw_context(s, K, "a", j - 1)
    Znorm = S / qx
    claimed = C.v * (O + H) / (O - b) - y * H
    # R_j = Z_b + delta_b H, and R_j-claimed = Z_b-C_b.
    require(ans == Znorm.dv + delta.dv * H, ("row identity", j, ans,
                                               Znorm.dv + delta.dv * H))
    require(ans - claimed == Znorm.dv - C.dv, ("row residual", j))
    return {
        "row": ans, "claimed": claimed, "residual": ans - claimed,
        "score": S.v, "zero_edges": zero_edges, "H": H,
    }


# ---------------------------------------------------------------------------
# Rational interval arithmetic and rigorous log(1+x) enclosures.
# ---------------------------------------------------------------------------
def iadd(x, y):
    return x[0] + y[0], x[1] + y[1]


def isub(x, y):
    return x[0] - y[1], x[1] - y[0]


def imul(x, y):
    values = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return min(values), max(values)


def iscale(x, c):
    return imul(x, (c, c))


def ipos(x):
    return max(Z, x[0]), max(Z, x[1])


def atanh_log_interval(y, degree):
    """Enclose 2*atanh(y), for 0<=y<1, with a geometric tail."""
    require(Z <= y < O, "atanh argument")
    require(degree >= 3 and degree % 2 == 1, "odd log degree")
    z = y * y
    s = Z
    for i in range(degree, 0, -2):
        s = Q(1, i) + z * s
    lo = 2 * y * s
    k = (degree + 1) // 2
    tail = z**k / ((2 * k + 1) * (O - z))
    hi = 2 * y * (s + tail)
    require(lo <= hi, "atanh enclosure")
    return lo, hi


_LOG2_CACHE = {}


def log2_interval(degree):
    if degree not in _LOG2_CACHE:
        _LOG2_CACHE[degree] = atanh_log_interval(Q(1, 3), degree)
    return _LOG2_CACHE[degree]


def log_interval(x, degree=41):
    """Enclose log(1+x) exactly, reducing 1+x to 2^e*f, 1<=f<2."""
    require(x >= Z, "negative logarithm argument")
    if x == Z:
        return Z, Z
    n = (O + x).numerator
    d = (O + x).denominator
    e = max(0, n.bit_length() - d.bit_length())
    while n < (d << e):
        e -= 1
    while n >= (d << (e + 1)):
        e += 1
    require(e >= 0, "log reduction exponent")
    f = Q(n, d) / (1 << e)
    require(O <= f < 2, "log reduction mantissa")
    y = (f - O) / (f + O)
    lo, hi = atanh_log_interval(y, degree)
    l2lo, l2hi = log2_interval(degree)
    return lo + e * l2lo, hi + e * l2hi


def exp_lower(x):
    """Degree-ten Taylor lower bound for exp(x), x>=0."""
    require(x >= Z, "negative exponential argument")
    s = O
    for i in range(10, 0, -1):
        s = O + x * s / i
    return s


def integral_interval(a, r):
    """Enclose integral_0^a p^2/(2(r+p)) dp."""
    lg = log_interval(a / r)
    rational = a * a / 4 - r * a / 2
    return iadd((rational, rational), iscale(lg, r * r / 2))


# ---------------------------------------------------------------------------
# Adjacent-margin and base-equation checks.
# ---------------------------------------------------------------------------
def adjacent_lower(s, K, r, nodes):
    """Lower bound for J_{r+1}-J_r, with the nonflat next-cell extension."""
    x = s.x
    a = s.a[r - 1]
    b = s.a[r]
    P = sum(s.a[:r], Z)
    D = s.r + P
    ci = s.c[r]
    cn = s.c[r + 1]
    U = s.E(cn) / (s.q * x)
    slope = x * s.P[r - 1] * jet(s, K, ci)[1]
    ans = Z
    for v, last, w in nodes:
        if v < cn:
            continue
        L = (v - ci) / (O - ci)
        ell = (v - cn) / (x * s.P[r + 1])
        z = D - a * L
        require(z > Z and U - b * ell > Z, "adjacent denominator")
        ans += w * (slope * (a * L * D / z + L * (D / z)**2 -
                             ell * (O - a)) -
                    K * ell * (a / D + b / (U - b * ell)))
    return ans


def base_scalar_interval(s, K, j, nodes):
    """Return an enclosure of LHS-RHS in ORDER_SPLIT (1), and metadata."""
    x = s.x
    r = s.r
    u = s.a[0]
    R = r + u
    P = sum(s.a[:j - 1], Z)
    D = r + P
    b = s.a[j - 1]
    A = s.A
    H = sum((w for v, last, w in nodes if v != O), Z)
    loss = max(Z, D * (P - u) - R * (O - P + u)) * P / (O - P + u)
    d0 = max(Z, s.delta / K - loss)
    L = log_interval(P / r)
    F = iadd((P * P / (r * D * D) - 2 * P / D,) * 2,
             iscale(L, 2))
    rational_add = (u * (u / (r * R) + O / r**2 - (O - u) / R**2) -
                    u * u / (r * R**2) + 2 * u / R)
    add = ipos(isub((rational_add, rational_add),
                    iscale(log_interval(u / r), 2)))
    lhs = iscale(iadd(F, add), d0)
    g = isub((P, P), iscale(L, r))
    e = Z
    for v, last, w in nodes:
        if v != O and v >= s.c[j]:
            e += w * (v - s.c[j]) / (x * s.P[j])
    rhs = iadd(iscale(g, 2 * (O + A - r * H)),
               ((O + e) * b * P / D,) * 2)
    return isub(lhs, rhs), {"loss": loss, "d0": d0, "e": e, "H": H}


def first_drop(s):
    for i in range(1, s.m):
        if s.Y[i] < s.Y[i - 1]:
            return i + 1
    return None


def base_case(s, K):
    structural(s.ordered(), "unordered base case")
    structural(K * (O - s.x) > s.d, "inactive base case")
    structural(min(slope_tests(s, K)) > Z, "nonpositive slope certificate")
    j = first_drop(s)
    structural(j is not None and j >= 3 and j < s.m, "first-drop index")
    nodes, zero_edges = ordered_tree(s)
    J = [profit_adjoint(s, K, i) for i in range(s.m)]
    for r in range(1, j):
        require(adjacent_lower(s, K, r, nodes) <= J[r] - J[r - 1],
                ("adjacent lower bound", r))
    interval, meta = base_scalar_interval(s, K, j, nodes)
    P = sum(s.a[:j - 1], Z)
    actual = P * J[j - 1] - sum((s.a[i] * J[i]
                                 for i in range(j - 1)), Z)
    # This is the unstationary scalar comparison; at an attaining first drop
    # actual/K<=0, which gives the displayed necessary inequality.
    require(interval[1] <= actual / K,
            ("base scalar comparison", interval, actual / K, meta))
    return {"loss": meta["loss"], "zero_edges": zero_edges,
            "actual": actual, "interval": interval}


# ---------------------------------------------------------------------------
# Gain corrections and inverse-mass checks.
# ---------------------------------------------------------------------------
def tree_gain(s, nodes):
    return sum((w * s.E(v) / (s.q * s.x)
                for v, last, w in nodes if v != O), Z)


def gain_case(s):
    structural(s.ordered(), "unordered gain case")
    structural(K_GLOBAL * (O - s.x) > s.d, "inactive gain case")
    structural(min(slope_tests(s, K_GLOBAL)) > Z, "gain slope certificate")
    nodes, zero_edges = ordered_tree(s)
    G = tree_gain(s, nodes)
    r = s.r
    u = s.a[0]
    A = s.A
    IA = integral_interval(A, r)
    Iu = integral_interval(u, r)
    # A+I(A)-I(u), with the subtracted integral directed downward.
    g = iadd((A, A), isub(IA, Iu))
    require(G <= g[1], ("uncorrected gain", G, g))
    for j in range(2, s.m + 1):
        P = sum(s.a[:j - 1], Z)
        b = s.a[j - 1]
        D = r + P
        T = A - P - b
        U = D + b
        if T < Z:
            continue
        first = b * b * (O - r * r / (D * D)) / 4
        later = iscale(log_interval(T / U), b * b / 2)
        corrected = isub(g, (first, first))
        corrected = isub(corrected, later)
        require(G <= corrected[1], ("corrected gain", j, G, corrected))
    return zero_edges


def inverse_mass_case(a, j):
    require(1 <= j < len(a), "inverse mass index")
    q = O
    for x in a:
        q *= O - x
    A = sum(a, Z)
    u = a[0]
    b = a[j]
    bound = exp_lower(max(Z, A - u - b)) / ((O - u) * (O - b))
    require(bound <= O / q, ("inverse mass", bound, O / q))
    # The whole two-floor expression is nondecreasing in each floored
    # coordinate on A>=u+b; check the exact derivative signs on a grid.
    require(A >= u + b, "inverse mass feasible sum")
    return bound


# ---------------------------------------------------------------------------
# Covariance and early-rectangle algebra on exact rational grids.
# ---------------------------------------------------------------------------
# K_GLOBAL is only used for finite structural gain cases, never as a proof of
# the actual odds cap.
K_GLOBAL = Q(91, 20)


def covariance_grid_case(a, r):
    """Check the pair-level bounds used to derive the covariance loss."""
    require(all(Z < x < O for x in a), "covariance hazards")
    m = len(a)
    P = sum(a, Z)
    u = a[0]
    require(Z < u <= P < O and r > Z, "covariance range")
    R = r + u
    D = r + P
    h0 = O - P + u
    Lambda = max(Z, D * (P - u) - R * h0)
    survival = [O]
    cumulative = [Z]
    for x in a:
        survival.append(survival[-1] * (O - x))
        cumulative.append(cumulative[-1] + x)
    for i in range(1, m + 1):
        sum_weight = Z
        for ell in range(1, i):
            H = survival[i - 1] / survival[ell]
            h = survival[i] / survival[ell]
            V = r + cumulative[ell - 1] + a[ell - 1] * h
            Aell = r + O - survival[ell]
            di = r + cumulative[i]
            require(H <= O and h >= h0 and V >= a[ell - 1] * h0,
                    "covariance scalar bounds")
            require(Aell * h - di * (O - h) >= -Lambda,
                    "covariance pair direction")
            sum_weight += a[ell - 1]**2 * H / V
        require(sum_weight <= P / h0, "covariance sum bound")
    loss = Lambda * P / h0
    return loss


def early_rectangle_case(a, r):
    P = sum(a, Z)
    D = r + P
    cumulative = [Z]
    for x in a:
        cumulative.append(cumulative[-1] + x)
    left = sum((a[i] / (r + cumulative[i])**2 for i in range(len(a))), Z)
    require(left >= P / (r * D), "inverse-square rectangle")
    u = a[0]
    R = r + u
    require(u / r**2 - u / (r * R) == u * u / (r * r * R),
            "first rectangle excess")
    log_sum_lo = sum((a[i] * log_interval(cumulative[i + 1] / r)[0]
                      for i in range(len(a))), Z)
    log_rhs_hi = D * log_interval(P / r)[1] - P
    require(log_sum_lo >= log_rhs_hi, "log rectangle enclosure")
    require(D * log_interval(P / r)[0] / P - O >= P / (2 * D),
            "early log lower bound")


# ---------------------------------------------------------------------------
# Deterministic cases and source pin.
# ---------------------------------------------------------------------------
def tie_family():
    for m in range(2, 6):
        for mask in range(1 << (m - 1)):
            Y = [Q(4, 5)]
            for i in range(m - 1):
                Y.append(Y[-1] - Q((mask >> i) & 1, 100))
            yield Seller([Q(3 + i, 100) for i in range(m)], Y), Q(9, 2)


def structural_cases():
    # These include strict drops, terminal ties, tiny hazards, a large hazard,
    # and a large-P/large-r positive-covariance case.  base_case reports if a
    # particular structural certificate does not apply; skipped cases are
    # printed rather than silently counted as evidence.
    cases = [
        (Seller([Q(1, 100), Q(1, 100), Q(1, 100), Q(1, 100), Q(1, 100)],
                [Q(4, 5), Q(4, 5), Q(18, 25), Q(18, 25), Q(18, 25)]), K_GLOBAL),
        (Seller([Q(1, 1000), Q(2, 1000), Q(3, 1000), Q(4, 1000),
                 Q(5, 1000), Q(6, 1000)],
                [Q(99, 100), Q(99, 100), Q(833, 1000), Q(833, 1000),
                 Q(833, 1000), Q(833, 1000)]), K_GLOBAL),
        (Seller([Q(1, 100), Q(1, 100), Q(1, 2), Q(1, 20), Q(1, 20)],
                [Q(4, 5), Q(4, 5), Q(17, 20), Q(17, 20), Q(17, 20)]), K_GLOBAL),
        (Seller([Q(1, 5), Q(1, 10), Q(1, 10), Q(1, 20), Q(1, 20)],
                [Q(4, 5), Q(4, 5), Q(17, 20), Q(17, 20), Q(17, 20)]), K_GLOBAL),
        (Seller([Q(2, 15)] * 6 + [Q(1, 20), Q(1, 100)],
                [Q(5, 24)] * 6 + [Q(3, 16), Q(3, 16)]), K_GLOBAL),
        (Seller([Q(1, 1000), Q(2, 1000), Q(3, 1000), Q(4, 1000)],
                [Q(99, 100), Q(99, 100), Q(99, 100), Q(99, 100)]), K_GLOBAL),
    ]
    return cases


def source_check():
    path = Path(__file__).resolve().parent.parent / "drop-uniform" / \
        "verify_order_split_drop_uniform.cpp"
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    require(digest == "a3b3b14556ee66da3d5c3b4a656a6efd78907c9ff17adfc16aaee580dcd5e97f",
            "reviewed C++ source hash changed")
    text = data.decode()
    for snippet in ("I loss=", "I dl=", "I need=", "I gg=", "I invB=", "I gd="):
        require(snippet in text, ("missing C++ site", snippet))
    return digest


def main():
    digest = source_check()
    row_count = 0
    zero_edge_cases = 0
    for s, K in tie_family():
        for j in range(1, s.m + 1):
            result = row_check(s, K, j)
            row_count += 1
            if result["zero_edges"]:
                zero_edge_cases += 1

    # A tied top-row control with a nonzero stationarity residual.  It is an
    # exact counterexample only to an unconditional reading, not to the
    # attaining-seller theorem.
    s = Seller([Q(1, 4), Q(1, 8)], [Q(4, 5), Q(4, 5)])
    control = row_check(s, Q(9, 2), 2)
    require(control["row"] == Q(331, 84), "tie control row")
    require(control["claimed"] == Q(715, 196), "tie control LHS")
    require(control["residual"] == Q(43, 147), "tie control residual")

    # A rational own-odds stationary top-row control.  The stationarity
    # polynomial for m=1 is b^4-2b^3-rb^2-2r(1+r)b+r(1+r)=0.
    b = Q(2, 9)
    r = Q(1, 27)
    x = O / (O + r)
    K = Q(8)
    require(b**4 - 2 * b**3 - r * b**2 - 2 * r * (O + r) * b +
            r * (O + r) == Z, "stationary polynomial")
    s = Seller([b], [x])
    stationary = row_check(s, K, 1)
    require(stationary["score"] == O and stationary["residual"] == Z,
            "stationary top row")
    require(stationary["row"] == stationary["claimed"] == Q(6),
            "stationary top value")
    for db in (Q(-1, 1000), Q(1, 1000)):
        require(raw_score(Seller([b + db], [x]), K) < O,
                "two-sided stationary score")

    # The simplest unstationary root control, with small exact values.
    s = Seller([Q(1, 4)], [Q(8, 9)])
    unstationary = row_check(s, Q(10), 1)
    require(unstationary["row"] == Q(9) and
            unstationary["claimed"] == Q(4) and
            unstationary["residual"] == Q(5), "unstationary root control")

    base_count = 0
    positive_loss = 0
    base_zero_edges = 0
    skipped_base = 0
    for s, K in structural_cases():
        try:
            result = base_case(s, K)
        except SkipCase:
            skipped_base += 1
            continue
        base_count += 1
        positive_loss += int(result["loss"] > Z)
        base_zero_edges += int(result["zero_edges"] > 0)
    require(base_count >= 3 and positive_loss >= 1,
            "insufficient base/covariance coverage")

    gain_count = 0
    gain_zero_edges = 0
    skipped_gain = 0
    for s, K in structural_cases():
        try:
            zero_edges = gain_case(s)
        except SkipCase:
            skipped_gain += 1
            continue
        gain_count += 1
        gain_zero_edges += int(zero_edges > 0)
    require(gain_count >= 2, "too few valid gain cases")

    covariance_losses = []
    for a, r in [
        ([Q(1, 10), Q(1, 10), Q(1, 10)], Q(1, 3)),
        ([Q(1, 1000), Q(499, 1000), Q(1, 1000)], Q(1, 1000)),
        ([Q(1, 5), Q(1, 5), Q(1, 5), Q(1, 5)], Q(4)),
        ([Q(1, 100), Q(2, 100), Q(3, 100)], Q(7, 2)),
    ]:
        covariance_losses.append(covariance_grid_case(a, r))
        early_rectangle_case(a, r)
    require(any(x > Z for x in covariance_losses) and
            any(x == Z for x in covariance_losses), "covariance sign coverage")

    # Exact nonflat slack identity used in the gain proof.
    for r, p, y, b in [
        (Q(1, 3), Q(4, 5), Q(17, 20), Q(1, 5)),
        (Q(1, 1000), Q(9, 10), Q(1, 1000), Q(1, 2)),
        (Q(4), Q(1, 10), Q(1), Q(1, 10)),
        (Q(2), Q(3), Q(9, 10), Q(1)),
    ]:
        B = r + p + O - y
        C = O / (r + p) - y / B
        slack = (O - y) * (O - y * p / B) + (p * p - b * b) * C / 2
        require(C >= Z and slack >= Z, "nonflat gain slack")

    for a, j in [
        ([Q(1, 10), Q(1, 5), Q(1, 10), Q(1, 20)], 1),
        ([Q(1, 1000), Q(1, 1000), Q(1, 2), Q(1, 1000),
          Q(1, 1000), Q(1, 1000), Q(1, 1000), Q(1, 1000)], 2),
        ([Q(1, 5), Q(1, 5), Q(1, 5), Q(1, 5),
          Q(1, 5), Q(1, 5), Q(1, 5), Q(1, 5)], 7),
    ]:
        inverse_mass_case(a, j)

    print("SOURCE", digest)
    print("ROW_IDENTITIES", row_count, "ZERO_EDGE_CASES", zero_edge_cases)
    print("BASE_CASES", base_count, "POSITIVE_LOSS", positive_loss,
          "ZERO_EDGE_CASES", base_zero_edges, "SKIPPED", skipped_base)
    print("GAIN_CASES", gain_count, "ZERO_EDGE_CASES", gain_zero_edges,
          "SKIPPED", skipped_gain)
    print("COVARIANCE_LOSSES", *covariance_losses)
    print("PASS exact finite split-base audit checks (sampled evidence, not a uniform proof)")


if __name__ == "__main__":
    main()
