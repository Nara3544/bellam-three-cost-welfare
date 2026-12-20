#!/usr/bin/env python3
"""Common fixed-hazard radial-minimum brackets on seven-hazard boxes.

Proof paths use exact Fraction interval arithmetic and assertions.  The
canonical 65-node word tree is fixed on the open cube.  Shared edge flows
compute both K=B/L and its radial derivative without residue expansions.
This is a complementary stationarity restriction, not global coverage.
"""
import argparse
import json
import resource
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions; never run this checker with -O")
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from a2_hessian import CENTER, SCALE
from diag_stationary_pilot import components, check_identity, eval_box, wave_modules

M = 7
MEMORY_LIMIT = 2 * 1024 ** 3


class I:
    """Closed exact-rational interval; every operation is outward."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        if isinstance(lo, I):
            self.lo, self.hi = lo.lo, lo.hi
        elif hi is None:
            self.lo = self.hi = Q(lo)
        else:
            self.lo, self.hi = Q(lo), Q(hi)
            assert self.lo <= self.hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        other = I(other)
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + -I(other)

    def __rsub__(self, other):
        return I(other) + -self

    def __mul__(self, other):
        other = I(other)
        values = (self.lo * other.lo, self.lo * other.hi,
                  self.hi * other.lo, self.hi * other.hi)
        return I(min(values), max(values))

    __rmul__ = __mul__

    def inv(self):
        if self.lo <= 0:
            raise ArithmeticError("nonpositive interval denominator")
        return I(1 / self.hi, 1 / self.lo)

    def __truediv__(self, other):
        return self * I(other).inv()

    def __rtruediv__(self, other):
        return I(other) * self.inv()

    def intersect(self, other):
        other = I(other)
        answer = I(max(self.lo, other.lo), min(self.hi, other.hi))
        assert answer.lo <= answer.hi
        return answer

    def __repr__(self):
        return f"I({self.lo}, {self.hi})"


class D:
    """Value and d/dr, with exact outward intervals for both."""
    __slots__ = ("v", "d")

    def __init__(self, v, d=None):
        if isinstance(v, D):
            self.v, self.d = v.v, v.d
        else:
            self.v = I(v)
            self.d = I(0) if d is None else I(d)

    def __neg__(self):
        return D(-self.v, -self.d)

    def __add__(self, other):
        other = D(other)
        return D(self.v + other.v, self.d + other.d)

    __radd__ = __add__

    def __sub__(self, other):
        return self + -D(other)

    def __rsub__(self, other):
        return D(other) + -self

    def __mul__(self, other):
        other = D(other)
        return D(self.v * other.v,
                 self.v * other.d + other.v * self.d)

    __rmul__ = __mul__

    def inv(self):
        value = self.v.inv()
        return D(value, -self.d * value * value)

    def __truediv__(self, other):
        return self * D(other).inv()

    def __rtruediv__(self, other):
        return D(other) * self.inv()


class HJ:
    """Interval value and seven hazard gradients."""
    __slots__ = ("v", "g")

    def __init__(self, v, g=None):
        if isinstance(v, HJ):
            self.v, self.g = v.v, v.g
        else:
            self.v = I(v)
            self.g = [I(0)] * M if g is None else g

    @classmethod
    def var(cls, j, interval):
        return cls(interval, [I(int(i == j)) for i in range(M)])

    def tighten(self, bounds):
        # Value tightening preserves the separately enclosed true gradient.
        return HJ(self.v.intersect(bounds), self.g)

    def __neg__(self):
        return HJ(-self.v, [-a for a in self.g])

    def __add__(self, other):
        other = HJ(other)
        return HJ(self.v + other.v, [a + b for a, b in zip(self.g, other.g)])

    __radd__ = __add__

    def __sub__(self, other):
        return self + -HJ(other)

    def __rsub__(self, other):
        return HJ(other) + -self

    def __mul__(self, other):
        other = HJ(other)
        return HJ(self.v * other.v,
                  [self.v * b + other.v * a
                   for a, b in zip(self.g, other.g)])

    __rmul__ = __mul__

    def inv(self):
        value = self.v.inv()
        return HJ(value, [-value * value * a for a in self.g])

    def __truediv__(self, other):
        return self * HJ(other).inv()

    def __rtruediv__(self, other):
        return HJ(other) * self.inv()


class RJ:
    """Radial value/derivative whose coefficients are hazard jets."""
    __slots__ = ("v", "d")

    def __init__(self, v, d=None):
        if isinstance(v, RJ):
            self.v, self.d = v.v, v.d
        else:
            self.v = HJ(v)
            self.d = HJ(0) if d is None else HJ(d)

    def __neg__(self):
        return RJ(-self.v, -self.d)

    def __add__(self, other):
        other = RJ(other)
        return RJ(self.v + other.v, self.d + other.d)

    __radd__ = __add__

    def __sub__(self, other):
        return self + -RJ(other)

    def __rsub__(self, other):
        return RJ(other) + -self

    def __mul__(self, other):
        other = RJ(other)
        return RJ(self.v * other.v,
                  self.v * other.d + other.v * self.d)

    __rmul__ = __mul__

    def inv(self):
        value = self.v.inv()
        return RJ(value, -self.d * value * value)

    def __truediv__(self, other):
        return self * RJ(other).inv()

    def __rtruediv__(self, other):
        return RJ(other) * self.inv()


class FD:
    """Exact point value and radial derivative for independent replay."""
    __slots__ = ("v", "d")

    def __init__(self, v, d=None):
        if isinstance(v, FD):
            self.v, self.d = v.v, v.d
        else:
            self.v = Q(v)
            self.d = Q(0) if d is None else Q(d)

    def __neg__(self):
        return FD(-self.v, -self.d)

    def __add__(self, other):
        other = FD(other)
        return FD(self.v + other.v, self.d + other.d)

    __radd__ = __add__

    def __sub__(self, other):
        return self + -FD(other)

    def __rsub__(self, other):
        return FD(other) + -self

    def __mul__(self, other):
        other = FD(other)
        return FD(self.v * other.v,
                  self.v * other.d + other.v * self.d)

    __rmul__ = __mul__

    def inv(self):
        value = 1 / self.v
        return FD(value, -self.d * value * value)

    def __truediv__(self, other):
        return self * FD(other).inv()

    def __rtruediv__(self, other):
        return FD(other) * self.inv()


def word_nodes(m=M):
    """Canonical words from DIAGONAL_TELESCOPING Theorem 1."""
    nodes = [((), -1, 0)]

    def visit(parent):
        word, _, last = nodes[parent]
        if parent == 0:
            ranks = range(1, m + 1)
        elif len(word) == 1:
            ranks = range(1, last - 1)
        else:
            ranks = range(1, last)
        for j in ranks:
            index = len(nodes)
            nodes.append((word + (j,), parent, j))
            visit(index)

    visit(0)
    assert len(nodes) == 1 + (1 << (m - 1))
    return nodes


NODES = word_nodes()


def point_flow(a, r):
    """Exact point evaluation of mathcal B, G, and X=G^2 K'."""
    assert len(a) == M and r > 0 and all(0 < v < 1 for v in a)
    a = [FD(v) for v in a]
    r = FD(r, 1)
    one = FD(1)
    P = [one]
    p = [FD(0)]
    for ai in a:
        P.append(P[-1] * (one - ai))
        p.append(p[-1] + ai)
    q = P[M]
    d1 = one / q - one
    d0 = d1 - p[M]
    count = len(NODES)
    h = [None] * count
    b = [None] * count
    g = [None] * count
    w = [None] * count
    h[0] = FD(0)
    w[0] = one
    G = FD(0)
    H = FD(0)
    for index in range(1, count):
        word, parent, j = NODES[index]
        hp = h[parent]
        rho = a[j - 1] / (one - a[j - 1])
        h[index] = P[j - 1] - rho * hp
        b[index] = one + p[j - 1] - h[index] / P[j - 1]
        g[index] = a[j - 1] * (one - hp / P[j])
        assert h[index].v > 0 and b[index].v >= 0 and g[index].v > 0
        edge = w[parent] * g[index]
        denominator = r + b[index]
        assert denominator.v > 0
        w[index] = edge / denominator
        G += edge
        H += w[index]
    delta = d0 + d1 * r
    N = (one + r) / q + delta * H
    X = N.d * G.v - N.v * G.d
    assert G.v > 0
    return {"N": N.v, "G": G.v, "H": H.v, "X": X,
            "K": N.v / G.v, "Kp": X / (G.v * G.v)}


def box_flow(lo, hi, r):
    """Outward interval evaluation over lo<=a<=hi at one exact radius."""
    assert len(lo) == len(hi) == M and r > 0
    assert all(0 < l <= u < 1 for l, u in zip(lo, hi))
    a = [D(I(l, u)) for l, u in zip(lo, hi)]
    r = D(I(r), I(1))
    one = D(1)
    P = [one]
    p = [D(0)]
    for ai in a:
        P.append(P[-1] * (one - ai))
        p.append(p[-1] + ai)
    q = P[M]
    d1 = one / q - one
    d0 = d1 - p[M]
    count = len(NODES)
    h = [None] * count
    b = [None] * count
    g = [None] * count
    w = [None] * count
    h[0] = D(0)
    w[0] = one
    G = D(0)
    H = D(0)
    for index in range(1, count):
        word, parent, j = NODES[index]
        hp = h[parent]
        rho = a[j - 1] / (one - a[j - 1])
        hc = P[j - 1] - rho * hp
        if len(word) >= 2:
            # Theorem 1: P_j < h_word < P_{j-1} at depth >=2.
            hc = D(hc.v.intersect(I(P[j].v.lo, P[j - 1].v.hi)), hc.d)
        h[index] = hc
        bc = one + p[j - 1] - hc / P[j - 1]
        # Theorem 1 also gives p_{j-1} <= b_word <= p_j.
        bc = D(bc.v.intersect(I(p[j - 1].v.lo, p[j].v.hi)), bc.d)
        b[index] = bc
        gc = a[j - 1] * (one - hp / P[j])
        # Every valid edge has 0 < g <= a_j (equality at the root).
        gc = D(gc.v.intersect(I(Q(0), a[j - 1].v.hi)), gc.d)
        g[index] = gc
        edge = w[parent] * gc
        denominator = r + bc
        if denominator.v.lo <= 0:
            raise ArithmeticError("nonpositive radial flow denominator")
        w[index] = edge / denominator
        G += edge
        H += w[index]
    delta = d0 + d1 * r
    N = (one + r) / q + delta * H
    X = N.d * G.v - N.v * G.d
    if G.v.lo <= 0:
        raise ArithmeticError("nonpositive interval G")
    return {"N": N, "G": G, "H": H, "X": X,
            "K": N.v / G.v, "Kp": X / (G.v * G.v)}


def box_flow_mean(lo, hi, r):
    """Direct and centered mean-value outward bounds for X at fixed r."""
    assert len(lo) == len(hi) == M and r > 0
    assert all(0 < l <= u < 1 for l, u in zip(lo, hi))
    r_exact = Q(r)
    a = [RJ(HJ.var(i, I(l, u))) for i, (l, u) in enumerate(zip(lo, hi))]
    r = RJ(HJ(I(r_exact)), HJ(I(1)))
    one = RJ(1)
    P = [one]
    p = [RJ(0)]
    for ai in a:
        P.append(P[-1] * (one - ai))
        p.append(p[-1] + ai)
    q = P[M]
    d1 = one / q - one
    d0 = d1 - p[M]
    count = len(NODES)
    h = [None] * count
    b = [None] * count
    g = [None] * count
    w = [None] * count
    h[0] = RJ(0)
    w[0] = one
    G = RJ(0)
    H = RJ(0)
    for index in range(1, count):
        word, parent, j = NODES[index]
        hp = h[parent]
        rho = a[j - 1] / (one - a[j - 1])
        hc = P[j - 1] - rho * hp
        if len(word) >= 2:
            bounds = I(P[j].v.v.lo, P[j - 1].v.v.hi)
            hc = RJ(hc.v.tighten(bounds), hc.d)
        h[index] = hc
        bc = one + p[j - 1] - hc / P[j - 1]
        bounds = I(p[j - 1].v.v.lo, p[j].v.v.hi)
        bc = RJ(bc.v.tighten(bounds), bc.d)
        b[index] = bc
        gc = a[j - 1] * (one - hp / P[j])
        bounds = I(Q(0), a[j - 1].v.v.hi)
        gc = RJ(gc.v.tighten(bounds), gc.d)
        g[index] = gc
        edge = w[parent] * gc
        denominator = r + bc
        if denominator.v.v.lo <= 0:
            raise ArithmeticError("nonpositive radial flow denominator")
        w[index] = edge / denominator
        G += edge
        H += w[index]
    delta = d0 + d1 * r
    N = (one + r) / q + delta * H
    X = N.d * G.v - N.v * G.d
    direct = X.v
    if G.v.v.lo <= 0:
        raise ArithmeticError("nonpositive interval G")
    center = tuple((l + u) / 2 for l, u in zip(lo, hi))
    center_value = point_flow(center, r_exact)["X"]
    mean = I(center_value)
    for j in range(M):
        radius = (hi[j] - lo[j]) / 2
        mean = mean + X.g[j] * I(-radius, radius)
    bound = direct.intersect(mean)
    K = N.v / G.v
    return {"N": N, "G": G, "H": H, "X": bound,
            "X_center": I(center_value), "X_direct": direct,
            "X_mean": mean, "X_gradient": X.g,
            "K": K.v, "Kp": bound / (G.v.v * G.v.v)}


def exact_sign(value):
    return (value > 0) - (value < 0)


def interval_sign(value):
    """Certified sign of K', or zero when the outward interval straddles."""
    if value.hi < 0:
        return -1
    if value.lo > 0:
        return 1
    return 0


def fixed_interval(value):
    return I(Q(value.lo, SCALE), Q(value.hi, SCALE))


def interval_data(value):
    data = {"float_lo": float(value.lo), "float_hi": float(value.hi),
            "float_width": float(value.hi - value.lo)}
    for name, item in (("lo", value.lo), ("hi", value.hi),
                       ("width", value.hi - value.lo)):
        text = str(item)
        data[name + "_chars"] = len(text)
        if len(text) <= 240:
            data[name] = text
    return data


def naive_at(lo, hi, r):
    """The earlier first-order full-gradient gate on a degenerate x slab."""
    x = 1 / (1 + r)
    try:
        result = eval_box(tuple(lo) + (x,), tuple(hi) + (x,))
    except ArithmeticError as error:
        return {"error": str(error)}
    scale = fixed_interval(result.g[7])
    scale_sign = interval_sign(scale)
    signs = [interval_sign(fixed_interval(g)) for g in result.g]
    return {"x": str(x), "scale_F_x": interval_data(scale),
            "scale_sign_F_x": scale_sign,
            "any_gradient_excluded": any(signs),
            "gradient_signs_F": signs}


def naive_slab(lo, hi, r_lo, r_hi):
    """Earlier naive gate on the whole x slab equivalent to [r_lo,r_hi]."""
    x_lo = 1 / (1 + r_hi)
    x_hi = 1 / (1 + r_lo)
    try:
        result = eval_box(tuple(lo) + (x_lo,), tuple(hi) + (x_hi,))
    except ArithmeticError as error:
        return {"error": str(error)}
    scale = fixed_interval(result.g[7])
    signs = [interval_sign(fixed_interval(g)) for g in result.g]
    return {"x_lo": str(x_lo), "x_hi": str(x_hi),
            "scale_F_x": interval_data(scale),
            "scale_sign_F_x": interval_sign(scale),
            "any_gradient_excluded": any(signs),
            "gradient_signs_F": signs}


def rounded_center():
    return tuple(Q(round(v * 10000), 10000) for v in CENTER)


def mixed_probe():
    return tuple(Q(v, 10 ** 8) for v in (
        4628405, 5774758, 6655780, 7304271, 7801693, 8212345,
        11112145, 91693281))


def hessian_gradient_check():
    """Independent value/gradient check using the older full Hessian AD."""
    from a2_hessian import AD, I as FixedI
    from math import prod
    a = [Q(1, 8)] * M
    x = Q(3, 4)
    r = (1 - x) / x
    variables = [AD.var(i, FixedI(v)) for i, v in enumerate(a + [x])]
    q = prod(1 - v for v in variables[:M])
    B, L = components(variables[:M], variables[M])
    F = B / (B + L)
    C = (B + L) / q
    # X=-C^2 F_x; differentiate this identity in each hazard.
    x_value = -C.v * C.v * F.g[M]
    x_gradient = [-2 * C.v * C.g[j] * F.g[M]
                  - C.v * C.v * F.H[M][j] for j in range(M)]
    pf = point_flow(a, r)
    bf = box_flow_mean(a, a, r)
    enclosed_value = fixed_interval(x_value)
    assert enclosed_value.lo <= pf["X"] <= enclosed_value.hi
    assert bf["X"].lo == bf["X"].hi == pf["X"]
    for j in range(M):
        exact = bf["X_gradient"][j]
        enclosed = fixed_interval(x_gradient[j])
        assert exact.lo == exact.hi
        assert enclosed.lo <= exact.lo <= enclosed.hi
    print("IDENTITY PASS independent Hessian AD for X and seven hazard gradients",
          flush=True)


def identities():
    """Cross-check flow arithmetic against the older tree and E_r."""
    Dual, Seller, ordered_tree, jet, radial = wave_modules()
    points = [("small", [Q(1, 10)] * 7 + [Q(4, 5)]),
              ("rounded", list(rounded_center())),
              ("mixed", list(mixed_probe()))]
    for label, point in points:
        a = point[:7]
        x = point[7]
        r = (1 - x) / x
        pf = point_flow(a, r)
        bf = box_flow(a, a, r)
        for key in ("N", "G", "H"):
            assert bf[key].v.lo == bf[key].v.hi == pf[key], (label, key)
        for key in ("X", "K", "Kp"):
            assert bf[key].lo == bf[key].hi == pf[key], (label, key)
        mf = box_flow_mean(a, a, r)
        for key in ("X", "X_center", "X_direct", "X_mean"):
            assert mf[key].lo == mf[key].hi == pf["X"], (label, key)
        for key in ("K", "Kp"):
            assert mf[key].lo == mf[key].hi == pf[key], (label, key)
        B, L = components(a, x)
        assert pf["K"] == B / L
        ar = [FD(v) for v in a]
        rr = FD(r, 1)
        xx = FD(1) / (FD(1) + rr)
        Bd, Ld = components(ar, xx)
        Kd = Bd / Ld
        assert Kd.v == pf["K"] and Kd.d == pf["Kp"]
        assert pf["X"] == pf["G"] ** 2 * pf["Kp"]
        s, B0, L0, K0, E7, Er = check_identity(
            a, x, "radial-" + label, Dual, Seller, ordered_tree, jet, radial)
        assert K0 == pf["K"]
        # At own odds E_r=-D'_kappa=-G K'=-X/G.
        assert Er == -pf["X"] / pf["G"]
        print("IDENTITY PASS", label, "nodes", len(NODES),
              "r", r, "K", float(pf["K"]),
              "Kprime", float(pf["Kp"]), "E_r", float(Er), flush=True)
    hessian_gradient_check()
    print("IDENTITY SUMMARY PASS components, radial/hazard AD, centered bounds, and E_r=-X/G",
          flush=True)


def initial_bracket(lo, hi, guess):
    """Expand a point guess until outward signs certify a common bracket."""
    lower = guess / 2
    upper = guess * 2
    history = []
    for _ in range(16):
        flow = box_flow_mean(lo, hi, lower)
        sign = interval_sign(flow["X"])
        history.append({"r": str(lower), "side": "lower",
                        "sign": sign, "X": interval_data(flow["X"]),
                        "X_direct": interval_data(flow["X_direct"]),
                        "X_mean": interval_data(flow["X_mean"])})
        if sign == -1:
            break
        lower /= 2
    else:
        raise RuntimeError("could not certify lower radial sign")
    for _ in range(16):
        flow = box_flow_mean(lo, hi, upper)
        sign = interval_sign(flow["X"])
        history.append({"r": str(upper), "side": "upper",
                        "sign": sign, "X": interval_data(flow["X"]),
                        "X_direct": interval_data(flow["X_direct"]),
                        "X_mean": interval_data(flow["X_mean"])})
        if sign == 1:
            break
        upper *= 2
    else:
        raise RuntimeError("could not certify upper radial sign")
    assert lower < upper
    return lower, upper, history


def point_root_bracket(a, r, iterations=32):
    """Exact sign-bisection bracket for one fixed hazard vector."""
    initial = point_flow(a, r)["X"]
    sign = exact_sign(initial)
    assert sign != 0
    if sign < 0:
        lo, lo_value = r, initial
        hi = 2 * r
        hi_value = point_flow(a, hi)["X"]
        for _ in range(64):
            if hi_value > 0:
                break
            if hi_value == 0:
                return hi, hi
            lo, lo_value = hi, hi_value
            hi *= 2
            hi_value = point_flow(a, hi)["X"]
        else:
            raise RuntimeError("could not bracket point root above r")
    else:
        hi, hi_value = r, initial
        lo = r / 2
        lo_value = point_flow(a, lo)["X"]
        for _ in range(64):
            if lo_value < 0:
                break
            if lo_value == 0:
                return lo, lo
            hi, hi_value = lo, lo_value
            lo /= 2
            lo_value = point_flow(a, lo)["X"]
        else:
            raise RuntimeError("could not bracket point root below r")
    for _ in range(iterations):
        mid = (lo + hi) / 2
        value = point_flow(a, mid)["X"]
        if value < 0:
            lo, lo_value = mid, value
        elif value > 0:
            hi, hi_value = mid, value
        else:
            return mid, mid
    assert lo_value < 0 < hi_value
    return lo, hi


def corner_diagnosis(lo, hi, r, bound):
    """Exact corner signs, containment, and two-point spread lower bound."""
    counts = {-1: 0, 0: 0, 1: 0}
    examples = {}
    for mask in range(1 << M):
        point = tuple(hi[i] if (mask >> i) & 1 else lo[i]
                      for i in range(M))
        value = point_flow(point, r)["X"]
        assert bound.lo <= value <= bound.hi
        sign = exact_sign(value)
        counts[sign] += 1
        examples.setdefault(sign, point)
    center = tuple((l + u) / 2 for l, u in zip(lo, hi))
    center_value = point_flow(center, r)["X"]
    assert bound.lo <= center_value <= bound.hi
    center_sign = exact_sign(center_value)
    result = {"r": str(r), "corner_counts": {str(k): v for k, v in counts.items()},
              "center_sign": center_sign, "bound": interval_data(bound),
              "examples": {str(k): [str(v) for v in point]
                           for k, point in examples.items()}}
    if -1 in examples and 1 in examples:
        negative_root = point_root_bracket(examples[-1], r)
        positive_root = point_root_bracket(examples[1], r)
        spread = negative_root[0] - positive_root[1]
        assert spread > 0
        result.update({"negative_root_bracket": [str(v) for v in negative_root],
                       "positive_root_bracket": [str(v) for v in positive_root],
                       "spread_lower_bound": str(spread),
                       "spread_lower_bound_float": float(spread),
                       "root_probe_iterations": 32})
    return result


def comparison_summary(records):
    summary = {"radial_mids": len(records), "radial_certified": 0,
               "naive_scale_certified": 0, "both_scale": 0,
               "radial_only": 0, "naive_scale_only": 0,
               "neither_scale": 0, "naive_any_gradient": 0}
    for record in records:
        radial = record["radial_sign"]
        naive = record.get("naive", {})
        scale = naive.get("scale_sign_F_x", 0)
        # F_x and K_r have opposite signs because x=1/(1+r).
        naive_radial_equivalent = -scale
        summary["radial_certified"] += radial != 0
        summary["naive_scale_certified"] += scale != 0
        summary["naive_any_gradient"] += bool(naive.get("any_gradient_excluded"))
        if radial and scale:
            summary["both_scale"] += 1
            assert naive_radial_equivalent == radial
        elif radial:
            summary["radial_only"] += 1
        elif scale:
            summary["naive_scale_only"] += 1
        else:
            summary["neither_scale"] += 1
    return summary


def run_box(label, center, radius, max_steps, target, use_naive, use_corners):
    lo = tuple(v - radius for v in center[:7])
    hi = tuple(v + radius for v in center[:7])
    assert all(0 < l < u < 1 for l, u in zip(lo, hi))
    guess = (1 - center[7]) / center[7]
    start = time.time()
    lower, upper, history = initial_bracket(lo, hi, guess)
    initial = (lower, upper)
    records = []
    unknown = []
    stall = None
    stall_flow = None
    for step in range(max_steps):
        if upper - lower <= target:
            break
        points = [lower] + unknown + [upper]
        gap_index = max(range(len(points) - 1),
                        key=lambda i: points[i + 1] - points[i])
        gap = (points[gap_index], points[gap_index + 1])
        mid = (gap[0] + gap[1]) / 2
        flow = box_flow_mean(lo, hi, mid)
        sign = interval_sign(flow["X"])
        record = {"step": step, "r": str(mid), "radial_sign": sign,
                  "X": interval_data(flow["X"]),
                  "X_center": interval_data(flow["X_center"]),
                  "X_direct": interval_data(flow["X_direct"]),
                  "X_mean": interval_data(flow["X_mean"]),
                  "gradient_max_float": max(
                      float(max(abs(g.lo), abs(g.hi))) for g in flow["X_gradient"]),
                  "K": interval_data(flow["K"]),
                  "gap": [str(gap[0]), str(gap[1])],
                  "unknown_before": len(unknown),
                  "bracket_before": [str(lower), str(upper)]}
        if use_naive:
            record["naive"] = naive_at(lo, hi, mid)
        records.append(record)
        if sign == 0:
            unknown.append(mid)
            if stall is None:
                stall = record
                stall_flow = flow
        elif sign < 0:
            lower = mid
        else:
            upper = mid
        unknown = sorted(set(u for u in unknown if lower < u < upper))
    points = [lower] + unknown + [upper]
    max_gap = max(points[i + 1] - points[i] for i in range(len(points) - 1))
    result = {"label": label, "radius": str(radius),
              "center": [str(v) for v in center],
              "hazard_lo": [str(v) for v in lo],
              "hazard_hi": [str(v) for v in hi],
              "guess": str(guess), "initial_bracket": [str(v) for v in initial],
              "initial_history": history,
              "final_bracket": [str(lower), str(upper)],
              "initial_width": str(initial[1] - initial[0]),
              "final_width": str(upper - lower),
              "width_float": float(upper - lower),
              "contraction_factor": float((initial[1] - initial[0]) / (upper - lower)),
              "steps": len(records), "stall": stall, "records": records,
              "unknown_radii": [str(u) for u in unknown],
              "unresolved_count": len(unknown),
              "max_gap_after": str(max_gap), "max_gap_float": float(max_gap),
              "target_reached": upper - lower <= target,
              "comparison": comparison_summary(records)}
    if use_naive:
        result["naive_final_slab"] = naive_slab(lo, hi, lower, upper)
    if use_corners and unknown:
        diagnosis_r = min(unknown, key=lambda u: abs(u - (lower + upper) / 2))
        diagnosis_flow = box_flow_mean(lo, hi, diagnosis_r)
        result["corner_diagnosis"] = corner_diagnosis(
            lo, hi, diagnosis_r, diagnosis_flow["X"])
    elif use_corners and stall is not None:
        result["corner_diagnosis"] = corner_diagnosis(
            lo, hi, Q(stall["r"]), stall_flow["X"])
    diagnosis = result.get("corner_diagnosis", {})
    if "spread_lower_bound" in diagnosis:
        result["width_over_spread_lower_bound"] = float(
            (upper - lower) / Q(diagnosis["spread_lower_bound"]))
    result["seconds"] = time.time() - start
    print("BOX", label, "radius", radius,
          "initial", tuple(float(v) for v in initial),
          "final", tuple(float(v) for v in (lower, upper)),
          "width", float(upper - lower),
          "factor", result["contraction_factor"],
          "steps", len(records), "unknown", len(unknown),
          "target", result["target_reached"],
          "comparison", result["comparison"],
          "seconds", round(result["seconds"], 3), flush=True)
    if stall is not None:
        print("STALL X", stall["X"], flush=True)
        if "corner_diagnosis" in result:
            print("STALL CORNERS", result["corner_diagnosis"]["corner_counts"],
                  "center", result["corner_diagnosis"]["center_sign"],
                  "spread_lb", diagnosis.get("spread_lower_bound_float"),
                  "width/spread", result.get("width_over_spread_lower_bound"),
                  flush=True)
    return result


def boxes(max_steps, target, radii, use_naive, use_corners):
    results = []
    for label, center in (("rounded", rounded_center()), ("mixed", mixed_probe())):
        for radius in radii:
            results.append(run_box(label, center, radius, max_steps, target,
                                   use_naive, use_corners))
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("identities", "boxes", "all"), nargs="?", default="all")
    parser.add_argument("--max-steps", type=int, default=16)
    parser.add_argument("--target", type=Q, default=Q(1, 1000000))
    parser.add_argument("--radii", type=Q, nargs="+",
                        default=[Q(1, 1000), Q(1, 10000), Q(1, 100000)])
    parser.add_argument("--no-naive", action="store_true")
    parser.add_argument("--no-corners", action="store_true")
    args = parser.parse_args()
    try:
        resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT, MEMORY_LIMIT))
        print("MEMORY LIMIT 2 GiB address space requested", flush=True)
    except (ValueError, OSError) as error:
        print("MEMORY LIMIT unavailable", str(error), flush=True)
    start = time.time()
    payload = {"mode": args.mode, "max_steps": args.max_steps,
               "target": str(args.target), "radii": [str(v) for v in args.radii]}
    if args.mode in ("identities", "all"):
        identities()
    if args.mode in ("boxes", "all"):
        payload["boxes"] = boxes(args.max_steps, args.target, args.radii,
                                 not args.no_naive, not args.no_corners)
    payload["seconds"] = time.time() - start
    payload["maxrss_bytes"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print("JSON_BEGIN", flush=True)
    print(json.dumps(payload, indent=2, sort_keys=True), flush=True)
    print("JSON_END seconds", payload["seconds"],
          "maxrss_bytes", payload["maxrss_bytes"], flush=True)


if __name__ == "__main__":
    main()
