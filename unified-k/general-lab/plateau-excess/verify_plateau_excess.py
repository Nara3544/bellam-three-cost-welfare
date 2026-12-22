#!/usr/bin/env python3
"""Exact replay for aggregate-low-two §9 and the plateau-excess certificate.

Run without -O:
    python3 -B verify_plateau_excess.py

The canonical engine and all seller inputs are read-only. Proof assertions use
Fraction arithmetic and integer-square-root enclosures. The nine-sign tree is
an algebraic recursive replay, not a claim that its intractable live-region
engine intervals were evaluated. Float values are diagnostics only.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("run without -O")

ROOT = Path(__file__).resolve().parents[3]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "unified-k" / "breaker"))
import canonical_k as ck  # noqa: E402

T1 = F(448146, 100000)
SCALE = 10**30


def diagnostic(x):
    return f"{float(x):.15g}"


def sqrt_bracket(x, scale=SCALE):
    """Return rational lo,hi with lo <= sqrt(x) <= hi, exactly checked."""
    assert x >= 0
    root = isqrt((x.numerator * scale * scale) // x.denominator)
    lo, hi = F(root, scale), F(root + 1, scale)
    assert lo * lo <= x <= hi * hi
    return lo, hi


# ---------------------------------------------------------------------------
# Exact sellers and low-prefix algebra (definitions replicated read-only).
# ---------------------------------------------------------------------------


def build_pair_nine():
    costs = [
        F(0), F(1, 10), F(1, 5), F(19, 64), F(349, 1024),
        F(6259, 16384), F(110269, 262144), F(1916179, 4194304),
        F(32936989, 67108864),
    ]
    masses = [
        F(2278125, 4194304), F(455625, 67108864), F(8656875, 67108864),
        F(759375, 16777216), F(50625, 1048576), F(3375, 65536),
        F(225, 4096), F(15, 256), F(1, 16),
    ]
    return ck.ExactSeller.from_cf(costs, masses)


def build_capped_nine_peak():
    d, live_mass = F(1, 9), F(1, 40000)
    costs = [F(0), F(3, 55), F(1, 11)] + [
        d + F(j, 10000) for j in [-3, -2, -1, 1, 2, 3]
    ]
    masses = [F(4, 11), F(1, 2), F(59989, 440000)] + [live_mass / 6] * 6
    seller = ck.ExactSeller.from_cf(costs, masses)
    assert seller.M == F(864011, 21780000)
    return seller


def build_nine_sign():
    third = F(2, 3)
    costs = [F(0), F(1, 3), F(9, 20)] + [third + F(j, 100) for j in [-3, -2, -1, 1, 2, 3]]
    masses = [F(1, 2), F(1, 1000), F(449, 1000)] + [F(1, 120)] * 6
    seller = ck.ExactSeller.from_cf(costs, masses)
    assert seller.M == F(14143, 60000)
    assert seller.F[2] == F(19, 20)
    return seller


def build_rational_plateau():
    return ck.ExactSeller.from_cf(
        [F(0), F(1, 4), F(1, 2), F(63, 100)],
        [F(1, 8), F(1, 8), F(1, 2), F(1, 4)],
    )


def build_gap_example():
    return ck.ExactSeller.from_cf(
        [F(0), F(1, 4), F(1, 2), F(3, 4)],
        [F(1, 8), F(1, 8), F(1, 2), F(1, 4)],
    )


def params(seller, K):
    q, p, s = seller.f[:3]
    c, b = seller.c[1:3]
    M = seller.M
    F1, FF = seller.F[1], seller.F[2]
    r = p / q
    h = M / (q * K)
    W = p * c + s * b
    H = p + s
    A = b * FF - W
    assert H == FF - q
    assert A == q * b + p * (b - c)
    assert A - q * c == F1 * (b - c) > 0
    vstar = (b * FF - c * F1) / s
    return {
        "q": q, "p": p, "s": s, "c": c, "b": b, "M": M, "K": K,
        "F1": F1, "F": FF, "r": r, "h": h, "W": W, "H": H, "A": A,
        "vstar": vstar, "MoK": M / K, "X": b - c,
    }


def low_raw(par, x):
    """Raw low source on 0<=x<=X, with the zero-score clip."""
    q, p, c, M, K, r = (par[z] for z in ("q", "p", "c", "M", "K", "r"))
    assert 0 <= x <= par["X"]
    xh = (c - par["h"]) / r
    E = q * c + (q + p) * x
    if x <= xh:
        theta = c - r * x
        assert theta > 0
        return K + K * p * x / E - M * c / (E * theta)
    return K - M / E


def low_Q(par, x):
    q, p, c, M, K, r = (par[z] for z in ("q", "p", "c", "M", "K", "r"))
    A = K * p * q * c * r**2
    B = -2 * r * c * (K * p * q * c + M * (q + p))
    C = q * c**2 * (K * p * c + M)
    return A * x**2 + B * x + C


def classify_parent(seller, par, v):
    """Exact low-two regime split, without calling the envelope engine."""
    q, p, c, b = (par[z] for z in ("q", "p", "c", "b"))
    F1, FF, r = (par[z] for z in ("F1", "F", "r"))
    assert b < v <= 1
    Ac, Ab = (v - c) * F1, (v - b) * FF
    for i in range(3, seller.k):
        if seller.c[i] < v:
            gap = (1 - b) * FF - (1 - seller.c[i]) * seller.F[i]
            assert gap >= 0
            assert Ab - (v - seller.c[i]) * seller.F[i] == gap + (1 - v) * (seller.F[i] - FF) >= 0
    actual = seller.theta_at(v)
    assert len(actual) >= 2
    if Ac >= Ab:
        theta_c = max(F(0), c - r * (v - c))
        theta_b = v - Ab / F1
        assert c <= theta_b <= b
        D1 = q * theta_c
        assert D1 == max(F(0), q * c - p * (v - c))
        out = {"regime": "c", "theta_c": theta_c, "theta_b": theta_b, "D1": D1,
               "branch1": "positive" if D1 > par["MoK"] else "zero", "v": v}
    else:
        theta = max(F(0), v - Ab / q)
        if theta > 0:
            assert theta < c
        D = q * theta
        assert D == max(F(0), b * FF - par["H"] * v)
        out = {"regime": "b", "theta_c": theta, "theta_b": theta, "D": D,
               "branch": "positive" if D > par["MoK"] else "zero", "v": v}
    assert actual[0][0] == out["theta_c"] and actual[1][0] == out["theta_b"]
    return out


def live_G(seller, b, x):
    return sum((seller.f[i] * max(F(0), x - (seller.c[i] - b))
                for i in range(3, seller.k)), F(0))


# ---------------------------------------------------------------------------
# Exact recursive algebraic replay (not a running-max engine substitute).
# ---------------------------------------------------------------------------


class RecEnv:
    """Raw recursive score; it is used only for labeled algebraic replays."""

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
        if self.count > self.cap:
            raise RuntimeError("recursion cap")
        if v <= s.c[1]:
            val = max(F(0), self.K - s.d / v)
            self.cache[v] = val
            return val
        th = s.theta_at(v)
        num = -s.M
        for idx, (t, mi, ri) in enumerate(th):
            i = idx + 1
            if ri < 0 or t <= 0 or s.c[i] >= v:
                continue
            gain = s.f[i] * (v - s.c[i])
            if gain > 0:
                num += gain * self.n(t)
        val = max(F(0), self.K + num / s.E(v))
        self.cache[v] = val
        return val


def root_score_rec(seller, rec):
    total = F(0)
    for idx, (t, mi, ri) in enumerate(seller.theta_at(F(1))):
        i = idx + 1
        if ri < 0 or t <= 0:
            continue
        total += seller.f[i] * (1 - seller.c[i]) * rec.n(t)
    return total


# ---------------------------------------------------------------------------
# Section 9 retained-tree identities.
# ---------------------------------------------------------------------------


def tree_replay(seller, par, rec, N, engine=None):
    """Replay placement-A nodes, or exact engine nodes when engine is supplied.

    With engine=None this is only an algebraic recursive fixture. With an
    engine, every nonroot node is also asserted to have zero running-max gap.
    """
    K, h = par["K"], par["h"]
    tol, splits = F(1, 10**8), 1500

    def score(t, ri):
        if ri < 0 or t <= 0:
            return F(0)
        if t <= seller.c[1]:
            return max(F(0), K - seller.d / t)
        if engine is None:
            return rec.n(t)
        lo, hi = engine.n_interval(t, tol=tol, max_splits=splits)
        assert lo == hi, (t, lo, hi)
        return lo

    nodes = [{"v": F(1), "w": F(1), "parent": None, "rank": None,
              "G": F(0), "P": F(0), "L": F(0), "plateau": [], "zero": []}]
    queue = [0]
    while queue:
        ix = queue.pop(0)
        nd = nodes[ix]
        v = nd["v"]
        assert len(nodes) <= 600
        for idx, (t, mi, ri) in enumerate(seller.theta_at(v)):
            rank = idx + 1
            if rank >= seller.k or seller.c[rank] >= v:
                continue
            gain = seller.f[rank] * (v - seller.c[rank])
            if gain <= 0:
                continue
            if rank <= 2:
                nd["L"] += gain * score(t, ri)
                continue
            nd["G"] += gain
            if ri < 0 or t <= 0 or t <= h:
                nd["zero"].append((rank, t, gain))
                continue
            n = score(t, ri)
            if n == N:
                nd["P"] += gain
                nd["plateau"].append((rank, t, gain))
            else:
                assert n > N, (v, rank, t, n, N)
                w = nd["w"] * gain / seller.E(t)
                nodes.append({"v": t, "w": w, "parent": ix, "rank": rank,
                              "G": F(0), "P": F(0), "L": F(0),
                              "plateau": [], "zero": []})
                queue.append(len(nodes) - 1)

    nonroot = nodes[1:]
    if engine is not None:
        for nd in nonroot:
            v = nd["v"]
            lo, hi = engine.n_interval(v, tol=tol, max_splits=splits)
            plo, phi = engine.psi_interval_at(v, tol=tol, max_splits=splits)
            assert lo == hi == plo == phi, (v, lo, hi, plo, phi)
            assert rec.n(v) == lo, (v, rec.n(v), lo)

    S = F(0)
    for idx, (t, mi, ri) in enumerate(seller.theta_at(F(1))):
        rank = idx + 1
        if seller.c[rank] >= 1:
            continue
        gain = seller.f[rank] * (1 - seller.c[rank])
        S += gain * score(t, ri)

    first = sum((nd["w"] * (nd["L"] + N * nd["P"]) for nd in nodes), F(0))
    first += sum((nd["w"] * (K * seller.E(nd["v"]) - seller.M) for nd in nonroot), F(0))
    flow = sum((nd["w"] * (nd["G"] - nd["P"]) for nd in nodes), F(0))
    esum = sum((nd["w"] * seller.E(nd["v"]) for nd in nonroot), F(0))
    second = sum((nd["w"] * (nd["L"] + N * nd["G"]) for nd in nodes), F(0))
    second += sum((nd["w"] * ((K - N) * seller.E(nd["v"]) - seller.M)
                   for nd in nonroot), F(0))
    hform = nodes[0]["w"] * (nodes[0]["L"] + N * nodes[0]["G"])
    for nd in nonroot:
        B = par["F"] * nd["v"] - par["W"]
        hform += nd["w"] * (nd["L"] + K * nd["G"]
                            + (K - N) * B - seller.M)
    assert flow == esum, (flow, esum)
    assert S == first == second == hform, (S, first, second, hform)
    return {
        "S": S, "nodes": len(nodes), "nonroot": len(nonroot),
        "plateau": sum(len(nd["plateau"]) for nd in nodes),
        "zero": sum(len(nd["zero"]) for nd in nodes),
        "flow": flow, "first": first, "second": second, "hform": hform,
    }


def check_synthetic_fixture(K, N):
    """Exact nonroot-P cancellation fixture; not a seller or engine test."""
    M = F(1)
    E = F(4)
    w = F(3, 4)
    Lr, Gr, Pr = F(7, 2), F(5), F(2)
    Lc, Gc, Pc = F(5, 2), F(3), F(3)
    # The child has only plateau live edges. Its node equation determines n.
    n = (K * E - M + Lc + N * Pc) / E
    assert n > 0
    # Root expanded gain is 3 = w*E; root plateau gain is Pr=2.
    S = Lr + N * Pr + 3 * n
    first = Lr + N * Pr + w * (Lc + N * Pc) + w * (K * E - M)
    flow = (Gr - Pr) + w * (Gc - Pc)
    assert flow == w * E
    second = Lr + N * Gr + w * (Lc + N * Gc + (K - N) * E - M)
    B = E - Gc
    hform = Lr + N * Gr + w * (Lc + K * Gc + (K - N) * B - M)
    assert S == first == second == hform, (K, N, S, first, second, hform)
    print(f"PASS synthetic nonroot-P fixture (not a seller): K={K} N={N} "
          f"S={diagnostic(S)}; root and nonroot plateau terms cancel exactly")


# ---------------------------------------------------------------------------
# Rational plateau and nonmaximizing-gap edge cases.
# ---------------------------------------------------------------------------


def check_rational_plateau(K, x0, expected_N):
    seller = build_rational_plateau()
    par = params(seller, K)
    q, p, s, c, b, M = (par[z] for z in ("q", "p", "s", "c", "b", "M"))
    FF, A, W = par["F"], par["A"], par["W"]
    assert seller.M == F(351, 800)
    assert par["h"] < c
    assert (1 - b) * FF >= (1 - seller.c[3]) * seller.F[3]
    Y = min(par["X"], (c - par["h"]) / par["r"])
    assert x0 < Y < c / par["r"]
    assert low_Q(par, x0) == 0
    assert low_Q(par, Y) < 0
    # The low-two root ordering identifies this root as x_-, not x_+.
    N = low_raw(par, x0)
    assert N == expected_N
    assert N >= K
    root = seller.theta_at(F(1))
    t = F(38, 75)
    assert root[0][0] == 0 and root[1][0] == 0
    assert root[2][0] == t and root[2][2] >= 2
    gain = seller.f[3] * (1 - seller.c[3])
    assert gain == F(37, 400)
    # On (b,t], only the two low gains occur. The b-child is on the
    # already-proved low plateau, and the c-child has zero score.
    xt = t - b
    coef = (N - K) * FF - N * s
    z0 = (N - K) * A + M
    zend = z0 + coef * xt
    assert coef <= 0 and zend >= 0
    for v in [b + xt / 3, b + xt / 2, t]:
        th = seller.theta_at(v)
        assert len(th) == 2
        assert th[0][0] == 0
        assert th[1][0] == F(3, 2) - 2 * v
        assert c + x0 <= th[1][0] <= b
        x = v - b
        E = FF * v - W
        assert seller.E(v) == E
        raw = K + (-M + N * s * x) / E
        Z = (N - K) * (A + FF * x) + M - N * s * x
        assert Z >= 0
        assert raw <= N
        assert Z == (N - raw) * E
    # The running maximum is already N at b, and no later raw value through
    # t exceeds N. Thus the root live edge is exactly a plateau edge.
    S = gain * N
    first = N * gain
    second = N * gain
    assert S == first == second
    print(f"PASS rational plateau: K={K} x0={x0} N={N} N-K={N-K} "
          f"t={t} S={S} ({diagnostic(S)}); root P=G={gain}, nonroot sum empty")
    if K == F(1404, 25):
        vc = F(33, 64)
        assert vc > t and vc < seller.c[3]
        th = seller.theta_at(vc)
        assert th[0][0] == 0 and th[1][0] == F(3, 2) - 2 * vc
        assert c + x0 <= th[1][0] <= b
        x = vc - b
        raw = K + (-M + N * s * x) / (A + FF * x)
        assert raw == N
        print(f"PASS rational catch-up endpoint: v={vc}, raw=n=N={N}; t=b equality also stops")


def check_gap_example():
    seller = build_gap_example()
    K = F(60)
    par = params(seller, K)
    assert par["h"] < par["c"]
    assert (1 - par["b"]) * par["F"] >= (1 - seller.c[3]) * seller.F[3]
    root = seller.theta_at(F(1))
    assert root[0][0] == 0 and root[1][0] == 0
    assert root[2][0] >= par["b"] and root[2][2] >= 2
    x0 = F(1, 8)
    Y = min(par["X"], (par["c"] - par["h"]) / par["r"])
    assert low_Q(par, x0) == 0 and low_Q(par, Y) < 0 and x0 < Y < par["c"] / par["r"]
    N = low_raw(par, x0)
    assert N == K == 60
    v = F(7, 16)
    x = v - par["c"]
    raw = low_raw(par, x)
    E = seller.E(v)
    assert raw == 54 and E == F(5, 64)
    gap = E * (N - raw)
    assert gap == F(15, 32)
    # At 17/32 the raw value is exactly 64, so n_K >= 64 > K+1=61.
    # This is an exact witness that the optional K+1 ceiling is not universal.
    v2 = F(17, 32)
    th2 = seller.theta_at(v2)
    assert th2[0][0] == 0 and th2[1][0] == F(7, 16)
    assert seller.E(v2) == F(15, 128)
    raw2 = K + (-seller.M + N * seller.f[2] * (v2 - seller.c[2])) / seller.E(v2)
    assert raw2 == 64 and raw2 > K + 1
    print(f"PASS nonmaximizing cutoff obstruction: v={v}, raw={raw}, n={N}, "
          f"E={E}, omitted gap={gap}; §9 correctly excludes this placement")
    print(f"PASS exact non-universal K+1 ceiling witness: v={v2}, raw={raw2} > K+1={K+1}")


# ---------------------------------------------------------------------------
# Affine and piecewise-affine excess certificates.
# ---------------------------------------------------------------------------


def piecewise_certificate(seller, par, N, Lmax):
    """Directed local certificates on live-cost knots.

    The returned function is left-continuous at internal knots. Propagating
    the required intercept makes it nondecreasing, including any upward jump.
    """
    K, s, b, M, FF, A = (par[z] for z in ("K", "s", "b", "M", "F", "A"))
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
        for x in [xl, mid, xr]:
            assert live_G(seller, b, x) == Gxl + Gamma * (x - xl)
        B = A + FF * xl
        R0 = Lmax - M + s * N * xl + K * Gxl
        R1 = s * N + K * Gamma
        u = max(required, R0 / B)
        lam = max(F(0), (R1 - FF * u) / B)
        width = xr - xl
        assert B * u >= R0
        assert B * lam + FF * u >= R1
        assert FF * lam >= 0
        for y in [F(0), width / 2, width]:
            diff = ((B * u - R0) + (B * lam + FF * u - R1) * y
                    + FF * lam * y**2)
            assert diff >= 0
        pieces.append({"xl": xl, "xr": xr, "u": u, "lam": lam,
                       "G": Gxl, "Gamma": Gamma, "R0": R0, "R1": R1,
                       "B": B, "required": required})
        new_required = u + lam * width
        assert new_required >= required
        required = new_required
    return pieces


def eval_piecewise(pieces, x):
    assert 0 <= x <= pieces[-1]["xr"]
    for piece in pieces:
        if x <= piece["xr"]:
            return piece["u"] + piece["lam"] * (x - piece["xl"])
    raise AssertionError(x)


def certificate(seller, par, Nlo, Nhi):
    K, q, p, s, c, b, M = (par[z] for z in ("K", "q", "p", "s", "c", "b", "M"))
    FF, A = par["F"], par["A"]
    loA, hiA = sqrt_bracket(K * M * A)
    lo1, hi1 = sqrt_bracket(K * M * q * c)
    Lmax_hi = K * A + M - 2 * loA
    Lmax_lo = K * A + M - 2 * hiA
    L1max_hi = K * q * c + M - 2 * lo1
    assert 0 <= Lmax_lo <= Lmax_hi
    assert L1max_hi <= Lmax_hi
    G1 = sum((seller.f[i] * (1 - seller.c[i]) for i in range(3, seller.k)), F(0))
    gamma = G1 / (1 - b)
    R0 = Lmax_hi - M
    R1 = s * Nhi + K * gamma
    u = max(Nhi - K, R0 / A)
    lam = max(F(0), (R1 - FF * u) / A)
    assert u >= Nhi - K and A * u >= R0
    assert A * lam + FF * u >= R1 and lam >= 0
    for x in [F(0), (1 - b) / 3, (1 - b) / 2, 1 - b]:
        diff = ((A * u - R0) + (A * lam + FF * u - R1) * x
                + FF * lam * x**2)
        assert diff >= 0
    pieces = piecewise_certificate(seller, par, Nhi, Lmax_hi)

    # Exact regime and gain checks on a grid, including every live cost knot.
    points = {b, F(1), par["vstar"]}
    points.update(seller.c[3:])
    points.update(b + (1 - b) * F(j, 16) for j in range(17))
    for v in sorted(points):
        if v <= b or v > 1:
            continue
        x = v - b
        B = FF * v - par["W"]
        G = live_G(seller, b, x)
        assert seller.E(v) == B + G
        assert G <= gamma * x
        cls = classify_parent(seller, par, v)
        if cls["regime"] == "c":
            D1 = cls["D1"]
            if cls["branch1"] == "positive":
                G1low = p * (v - c)
                assert D1 == q * c - G1low
                L1 = (q * c - D1) * (K - M / D1)
                assert 0 <= L1 <= L1max_hi
            upper = L1max_hi + s * Nhi * x
        elif cls["branch"] == "positive":
            D = cls["D"]
            assert D == b * FF - par["H"] * v
            L = (A - D) * (K - M / D)
            assert 0 <= L <= Lmax_hi
            upper = Lmax_hi
        else:
            upper = F(0)
        assert upper <= Lmax_hi + s * Nhi * x
    assert seller.E(b) == A and live_G(seller, b, F(0)) == 0

    # Root bounds. All three displayed sellers have zero direct low root term.
    root = seller.theta_at(F(1))
    assert root[0][0] == 0 and root[1][0] == 0
    Lroot = F(0)
    Upw = Lroot
    Uglob = Lroot
    Uceil = Lroot
    Umin = Lroot
    for idx, (t, mi, ri) in enumerate(root):
        i = idx + 1
        if i < 3 or seller.c[i] >= 1:
            continue
        gain = seller.f[i] * (1 - seller.c[i])
        x = t - b
        phi_pw = eval_piecewise(pieces, x)
        phi_glob = u + lam * x
        Upw += gain * (K + phi_pw)
        Uglob += gain * (K + phi_glob)
        Uceil += gain * (K + 1)
        Umin += gain * (K + min(phi_pw, F(1)))
    Z = G1 / q
    E1 = seller.E(F(1))
    source_old = max(F(0), K * E1 - M) * Z
    Uold = source_old + (Z / b) * (L1max_hi + s * Nhi * (1 - b) + Lmax_hi)
    return {
        "Nlo": Nlo, "Nhi": Nhi, "Lmax_hi": Lmax_hi, "L1max_hi": L1max_hi,
        "u": u, "lam": lam, "pieces": pieces, "gamma": gamma,
        "Upw": Upw, "Uglob": Uglob, "Uold": Uold,
        "Uceil": Uceil, "Umin": Umin, "G1": G1,
    }


# ---------------------------------------------------------------------------
# Top-level checks.
# ---------------------------------------------------------------------------


def check_seller(label, builder):
    seller = builder()
    par = params(seller, T1)
    env = ck.ExactCanonicalEnv(seller, T1)
    Nlo, Nhi = env.n_interval(par["b"], tol=F(1, 10**8), max_splits=3000)
    assert Nlo == Nhi
    N = Nlo
    rec = RecEnv(seller, T1)
    cert = certificate(seller, par, Nlo, Nhi)
    engine = env if label in ("pair-nine", "capped-nine-peak") else None
    replay = tree_replay(seller, par, rec, N, engine=engine)
    Srec = root_score_rec(seller, rec)
    assert replay["S"] == Srec
    assert cert["Upw"] >= Srec
    assert cert["Uglob"] >= Srec
    assert cert["Uold"] >= Srec
    if engine is not None:
        assert replay["plateau"] == 0 and replay["zero"] == 0
        mode = "EXACT engine + zero-gap"
    else:
        mode = "ALGEBRAIC recursive only"
    print(f"PASS {label} §9 replay [{mode}]: nodes={replay['nodes']} "
          f"plateau={replay['plateau']} zero-live={replay['zero']} "
          f"S={diagnostic(replay['S'])}; first=second=Hform exact")
    print(f"  certificate {label}: N={diagnostic(N)} u={diagnostic(cert['u'])} "
          f"lambda={diagnostic(cert['lam'])} pieces={len(cert['pieces'])}")
    print(f"  bounds {label}: S={diagnostic(replay['S'])} "
          f"Upw={diagnostic(cert['Upw'])} Uglob={diagnostic(cert['Uglob'])} "
          f"Uold={diagnostic(cert['Uold'])} old-Upw={diagnostic(cert['Uold']-cert['Upw'])} "
          f"Upw/Uold={diagnostic(cert['Upw']/cert['Uold'])} "
          f"Uglob-Upw={diagnostic(cert['Uglob']-cert['Upw'])}")
    print(f"  conditional ceiling arithmetic {label}: Uceil={diagnostic(cert['Uceil'])} "
          f"Umin={diagnostic(cert['Umin'])} (Umin is conditional on n<=K+1)")
    return replay, cert


def main():
    print("=== Plateau excess: §9 audit and affine supersolution ===")
    for label, builder in [("pair-nine", build_pair_nine),
                           ("capped-nine-peak", build_capped_nine_peak),
                           ("nine-sign", build_nine_sign)]:
        check_seller(label, builder)
    check_rational_plateau(F(1404, 25), F(1, 8), F(1404, 25))
    check_rational_plateau(F(3744, 25), F(5, 32), F(4368, 25))
    check_gap_example()
    check_synthetic_fixture(F(5), F(2))
    check_synthetic_fixture(F(2), F(3))
    print("ALL EXACT CHECKS PASSED (nine-sign tree is algebraic only; floats are diagnostics)")


if __name__ == "__main__":
    main()
