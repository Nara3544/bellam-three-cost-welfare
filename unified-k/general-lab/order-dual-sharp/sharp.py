#!/usr/bin/env python3
"""Floating experiments for sharper order duals (j=2).

The mathematical majorants are described in README.md.  All numbers printed by
this file are floating evidence, not a certified cover.  Only this directory is
used for outputs.
"""
import argparse
import math
import time
import numpy as np

CAPS = {9: 4.48146, 10: 4.433, 11: 4.396}
NEG = -1.0e100


def mlow(s, w, q, N):
    return 1.0 / q - 1.0 + w - (1.0 - s) * N * (1.0 - q ** (1.0 / N))


def slack(o, T, N):
    """Necessary outer constraints; nonnegative means admissible."""
    s, w, t, q, m = o[:5]
    if not (0 < s < 1 and 0 <= w < s and 0 < q < 1 and m > 0 and t >= 1):
        return -1.0e3
    R = 1.0 / q - 1.0 + w - m
    vals = (
        T * (s - w) - m,
        q * (1.0 - w / s) - 0.345,
        1.0 / q - (T + 1.0) / T,
        (T + 1.0) * R - 1.0 / q,
        T * (s - w) / m - t,
        m - mlow(s, w, q, N),
        w,
        t - 1.0,
        R,
    )
    return float(min(vals))


def path_value(o, T, a, Y):
    """Exact floating F on an ordered path, including its terminal relation."""
    s, w, t, q, m = o[:5]
    a = np.asarray(a, dtype=float)
    Y = np.asarray(Y, dtype=float)
    N = len(a)
    P = np.r_[1.0, np.cumprod(1.0 - a)]
    W = a * Y
    S = np.r_[0.0, np.cumsum(W)]
    U = 1.0 - P[:-1] * Y
    A = 1.0 - w / s
    kap = 2.0 * (1.0 - t ** -0.5)
    z = T * A * U / m
    phi = np.maximum(0.0, z - t) * kap / t
    beta = (T * (1.0 - Y + S[:-1] - w) - m + T * w * phi) / (U - w)
    return float(q * np.dot(W, beta))


def path_details(o, T, a, Y):
    s, w, t, q, m = o[:5]
    a = np.asarray(a, dtype=float)
    Y = np.asarray(Y, dtype=float)
    P = np.r_[1.0, np.cumprod(1.0 - a)]
    W = a * Y
    S = np.r_[0.0, np.cumsum(W)]
    U = 1.0 - P[:-1] * Y
    A = 1.0 - w / s
    kap = 2.0 * (1.0 - t ** -0.5)
    z = T * A * U / m
    phi = np.maximum(0.0, z - t) * kap / t
    beta = (T * (1.0 - Y + S[:-1] - w) - m + T * w * phi) / (U - w)
    return {
        "F": float(q * np.dot(W, beta)), "P": P, "W": W, "S": S,
        "U": U, "R": float(S[-1]), "q_path": float(P[-1]),
        "m_path": float(1.0 / P[-1] - 1.0 - S[-1] + w),
        "min_z_minus_t": float(np.min(z - t)),
    }


def _old_sigma(P, Y1, i):
    # i is the one-based live rank; P=P_{i-1}.
    if i <= 1:
        return np.zeros_like(P)
    r = i - 1
    return Y1 * r * (1.0 - np.maximum(P, 1.0e-300) ** (1.0 / r))


def _split_sigma(P, P1, Y1, y2, x, i):
    """First-rank majorant, before taking the min with the old one."""
    if i <= 1:
        return np.zeros_like(P)
    if i == 2:
        return np.full_like(P, x * Y1)
    r = i - 2
    ratio = np.clip(P / P1, 0.0, 1.0)
    return x * Y1 + y2 * r * (1.0 - ratio ** (1.0 / r))


def dual_split(o, T, N, x, y2, n=40, ny=30, its=12, lo=0.0, hi=8.0,
               use_min=True, return_path=False):
    """Dual with a1=x and Y2=y2 fixed as additional outer coordinates.

    Stages 1 and 2 are evaluated directly.  Stages 3..N use a (P,cap) DP;
    the prefix majorant is min(old AM-GM, first-rank AM-GM) when use_min=True.
    The continuous-control DP is an upper bound; a finite grid is only a
    floating restriction and is refined by the caller.
    """
    s, w, t, q, m = o[:5]
    Y1 = 1.0 - s
    if not (0 < x < 1 and 0 < y2 <= Y1 and 0 < q <= 1.0 - x):
        return (1.0e6, 0.0, None) if return_path else (1.0e6, 0.0)
    P1 = 1.0 - x
    # Descending P grid from P1 to q.  The first two stages use this same grid.
    P = np.exp(np.linspace(math.log(P1), math.log(q), n + 1))
    Y = y2 * (1.0 - np.linspace(0.0, 1.0, ny) ** 1.7)
    Rt = 1.0 / q - 1.0 + w - m
    kap = 2.0 * (1.0 - t ** -0.5)
    A = 1.0 - w / s

    # Stage 1, with S_1=0 and U_1=s.
    U1 = s
    phi1 = max(0.0, T * A * U1 / m - t) * kap / t
    r1 = q * x * Y1 * (T * (1.0 - Y1 - w) - m + T * w * phi1) / (U1 - w)

    # Stage 2, with Y2=y2 and S_2=x*Y1 exactly.  Columns are target P2.
    a2 = np.clip(1.0 - P / P1, 0.0, 1.0)
    U2 = 1.0 - P1 * y2
    phi2 = max(0.0, T * A * U2 / m - t) * kap / t
    r2 = q * a2 * y2 * (T * (1.0 - y2 + x * Y1 - w) - m + T * w * phi2) / (U2 - w)

    # Store the stage rewards once; the multiplier bisection reuses them.
    # V[u,c] will be the value at source P[u] and previous-profit cap Y[c].
    stage = {}
    for i in range(3, N + 1):
        Pu = P[:, None, None]
        Pv = P[None, :, None]
        yy = Y[None, None, :]
        aa = np.clip(1.0 - Pv / Pu, 0.0, 1.0)
        U = 1.0 - Pu * yy
        phi = np.maximum(0.0, T * A * U / m - t) * kap / t
        old = _old_sigma(P, Y1, i)[:, None, None]
        new = _split_sigma(P, P1, Y1, y2, x, i)[:, None, None]
        SB = np.minimum(old, new) if use_min else new
        r = q * aa * yy * (T * (1.0 - yy + SB - w) - m + T * w * phi) / (U - w)
        r = np.broadcast_to(r, (n + 1, n + 1, ny)).copy()
        r[np.tril_indices(n + 1, -1)] = NEG
        stage[i] = (r, aa * yy)

    def at_nu(nu):
        V = np.full((n + 1, ny), NEG)
        V[n, :] = 0.0
        back = []
        for i in range(N, 2, -1):
            r, ay = stage[i]
            c = r + nu * ay + V[None, :, :]
            g = c.max(axis=1)
            v = c.argmax(axis=1)
            b = np.zeros((n + 1, ny), dtype=int)
            cur = np.full(n + 1, ny - 1, dtype=int)
            # Allowed current-profit indices are j>=cap (Y is descending).
            for j in range(ny - 1, -1, -1):
                cur = np.where(g[:, j] >= g[np.arange(n + 1), cur], j, cur)
                b[:, j] = cur
            V = np.take_along_axis(g, b, axis=1)
            back.append((v, b))
        vals = r2 + nu * a2 * y2 + V[:, 0]
        v2 = int(np.argmax(vals))
        value = r1 + nu * x * Y1 + vals[v2] - nu * Rt
        # Backtrack for the multiplier sign test and for diagnostics.  The
        # path is grid-restricted; this does not affect the continuous claim.
        path = [(1.0, Y1), (float(P[v2]), y2)]
        u, cap = v2, 0
        R = x * Y1 + a2[v2] * y2
        for v, b in back[::-1]:
            j = int(b[u, cap])
            target = int(v[u, j])
            # Recover the stage's a from the grid indices.
            R += (1.0 - P[target] / P[u]) * Y[j]
            path.append((float(P[target]), float(Y[j])))
            u, cap = target, j
        return float(value), float(R - Rt), path

    best = (float("inf"), 0.0, None)
    l, h = lo, hi
    for _ in range(its):
        nu = (l + h) / 2.0
        val, gap, path = at_nu(nu)
        if val < best[0]:
            best = (val, nu, path)
        # This is a floating subgradient-bisection heuristic.  Candidate
        # values are re-evaluated on refined grids and with a wider nu interval.
        if gap > 0:
            h = nu
        else:
            l = nu
    if return_path:
        return best
    return best[0], best[1]


def dual_multiplier(o, T, N, lam, n=40, ny=30, its=12, lo=0.0, hi=8.0,
                    return_path=False):
    """Two-state DP obtained by dualizing the exact prefix-sum updates.

    ``lam`` contains lambda_1,...,lambda_{N-1}; lambda_0=lambda_N=0.
    The identity and the positive-part majorant are proved in README.md.
    """
    s, w, t, q, m = o[:5]
    Y1 = 1.0 - s
    la = np.r_[0.0, np.asarray(lam, dtype=float), 0.0]
    if len(la) != N + 1:
        raise ValueError("lam must have N-1 entries")
    P = np.exp(np.linspace(0.0, math.log(q), n + 1))
    Y = Y1 * (1.0 - np.linspace(0.0, 1.0, ny) ** 1.7)
    Rt = 1.0 / q - 1.0 + w - m
    A = 1.0 - w / s
    kap = 2.0 * (1.0 - t ** -0.5)
    stage = {}
    for i in range(1, N + 1):
        Pu = P[:, None, None]
        Pv = P[None, :, None]
        yy = Y[None, None, :]
        aa = np.clip(1.0 - Pv / Pu, 0.0, 1.0)
        W = aa * yy
        U = 1.0 - Pu * yy
        phi = np.maximum(0.0, T * A * U / m - t) * kap / t
        c = q * T * W / (U - w)
        b = q * W * (T * (1.0 - yy - w) - m + T * w * phi) / (U - w)
        sigma = _old_sigma(P, Y1, i)[:, None, None]
        d = c - la[i] + la[i - 1]
        r = b - la[i] * W + np.maximum(d, 0.0) * sigma
        r = np.broadcast_to(r, (n + 1, n + 1, ny)).copy()
        r[np.tril_indices(n + 1, -1)] = NEG
        if i == 1:
            r[:, :, 1:] = NEG
        stage[i] = (r, np.broadcast_to(W, r.shape).copy())

    def at_nu(nu):
        V = np.full((n + 1, ny), NEG)
        V[n, :] = 0.0
        back = []
        for i in range(N, 0, -1):
            r, W = stage[i]
            c = r + nu * W + V[None, :, :]
            g = c.max(axis=1)
            v = c.argmax(axis=1)
            b = np.zeros((n + 1, ny), dtype=int)
            cur = np.full(n + 1, ny - 1, dtype=int)
            for j in range(ny - 1, -1, -1):
                cur = np.where(g[:, j] >= g[np.arange(n + 1), cur], j, cur)
                b[:, j] = cur
            V = np.take_along_axis(g, b, axis=1)
            back.append((v, b))
        value = float(V[0, 0] - nu * Rt)
        u, cap = 0, 0
        R = 0.0
        path = []
        for v, b in back[::-1]:
            j = int(b[u, cap])
            target = int(v[u, j])
            R += (1.0 - P[target] / P[u]) * Y[j]
            path.append((float(P[target]), float(Y[j])))
            u, cap = target, j
        return value, float(R - Rt), path

    best = (float("inf"), 0.0, None)
    l, h = lo, hi
    for _ in range(its):
        nu = (l + h) / 2.0
        val, gap, path = at_nu(nu)
        if val < best[0]:
            best = (val, nu, path)
        if gap > 0:
            h = nu
        else:
            l = nu
    if return_path:
        return best
    return best[0], best[1]


def _sigmoid(x):
    return 1.0 / (1.0 + np.exp(-x))


def _decode_outer(z, N):
    s = float(_sigmoid(-z[0]))
    w = float(s * _sigmoid(z[1]))
    t = float(1.0 + np.exp(z[2]))
    q = float(_sigmoid(z[3]))
    m = float(mlow(s, w, q, N) + z[4] ** 2)
    x = float(_sigmoid(z[5]))
    r = float(_sigmoid(z[6]))
    return (s, w, t, q, m), x, (1.0 - s) * r, r


def _encode_outer(o, x, r, N):
    s, w, t, q, m = o
    x = min(max(float(x), 1.0e-12), 1.0 - 1.0e-12)
    r = min(max(float(r), 1.0e-12), 1.0 - 1.0e-12)
    return np.array([
        math.log(1.0 / s - 1.0), math.log(w / (s - w) + 1.0e-12),
        math.log(max(t - 1.0, 1.0e-12)), math.log(q / (1.0 - q)),
        math.sqrt(max(0.0, m - mlow(s, w, q, N))),
        math.log(x / (1.0 - x)), math.log(r / (1.0 - r)),
    ])


def search_split(k, seed, seconds, n=16, ny=12, its=9, starts_max=1000000,
                 min_a1=0.0):
    """Multi-start floating outer search; no repository writes."""
    from scipy.optimize import minimize
    T = CAPS[k]
    N = k - 3
    rng = np.random.default_rng(seed)
    begin = time.time()
    best = (-float("inf"), None, None, None)
    starts = 0

    def draw():
        while True:
            s = float(np.exp(rng.uniform(math.log(0.0056), 0.0)))
            w = float(s * rng.uniform() ** rng.choice([1, 3, 8]))
            q = float(rng.uniform(0.345, T / (T + 1.0)))
            ml = mlow(s, w, q, N)
            mu = T * (s - w)
            if mu <= ml:
                continue
            m = float(ml + (mu - ml) * rng.uniform() ** rng.choice([1, 3]))
            t = float((mu / m) ** rng.uniform()) if m > 0 else 1.0
            o = (s, w, t, q, m)
            if slack(o, T, N) < 0:
                continue
            # Include both boundary-heavy and genuinely non-small first hazards.
            if rng.random() < 0.55:
                x = float(np.exp(rng.uniform(math.log(1.0e-6), math.log(0.08))))
            else:
                x = float(rng.uniform(0.02, min(0.85, 1.0 - q)))
            if x < min_a1:
                x = float(rng.uniform(min_a1, min(0.85, 1.0 - q)))
            if not (0 < x < 1.0 - q):
                continue
            r = float(rng.uniform() ** rng.choice([1, 2, 5]))
            if rng.random() < 0.35:
                r = float(1.0 - 10.0 ** rng.uniform(-5.0, -0.3))
            return o, x, r

    def objective(z):
        o, x, y, r = _decode_outer(z, N)
        c = slack(o, T, N)
        if 1.0 - x < o[3]:
            c = min(c, 1.0 - x - o[3])
        if x < min_a1:
            c = min(c, x - min_a1)
        if c < -1.0e-9 or not (0 < y <= 1.0 - o[0]):
            return 5.0 + min(50.0, -c)
        value = dual_split(o, T, N, x, y, n=n, ny=ny, its=its)[0]
        return -value if np.isfinite(value) else 1.0e6

    while starts < starts_max and time.time() - begin < seconds:
        candidates = [draw() for _ in range(10)]
        scored = []
        for o, x, r in candidates:
            y = (1.0 - o[0]) * r
            v = dual_split(o, T, N, x, y, n=max(10, n // 2), ny=max(8, ny // 2), its=6)[0]
            scored.append((v, o, x, r))
        _, o, x, r = max(scored, key=lambda v: v[0])
        z = _encode_outer(o, x, r, N)
        result = minimize(objective, z, method="Nelder-Mead",
                          options={"maxfev": 260, "fatol": 2.0e-5, "xatol": 2.0e-3})
        oo, xx, yy, rr = _decode_outer(result.x, N)
        cc = slack(oo, T, N)
        if 1.0 - xx >= oo[3] and xx >= min_a1 and cc >= -1.0e-8:
            vv = -float(result.fun)
            if vv > best[0]:
                best = (vv, oo, xx, rr)
        starts += 1
        print("start", starts, "elapsed", round(time.time() - begin, 2),
              "best", best[0], "o", best[1], "a1", best[2], "r", best[3], flush=True)
    if best[1] is None:
        raise RuntimeError("no feasible point")
    o, x, r = best[1], best[2], best[3]
    y = (1.0 - o[0]) * r
    print("FINAL k", k, "seed", seed, "starts", starts, "coarse", best[0],
          "o", o, "a1", x, "Y2", y, "r", r, flush=True)
    for nn, nyy in ((40, 30), (80, 50), (160, 70)):
        b = dual_split(o, T, N, x, y, n=nn, ny=nyy, its=16)
        print("REFINE", k, nn, nyy, b, flush=True)
    return best


KNOWN_PATHS = {
    9: {
        "o": (0.08631701308331163, 0.002670939746382219, 1.6243853335064211,
              0.5942635222905124, 0.23076821555259325),
        "a": (0.05397613704665086, 0.07048254792895142, 0.08250066329759002,
              0.09096720820617019, 0.09725234599549133, 0.10243118367462886),
        "Y": (0.9136829869166884,) * 6,
    },
    10: {
        "o": (0.07951215747945506, 7.1468883942508005e-09, 1.0115893746448268,
              0.5820979598419346, 0.2394325413137288),
        "a": (0.04592849692119176, 0.05968722763139374, 0.07046424116593351,
              0.07827026146880384, 0.0840982669336959, 0.08873536453112649,
              0.09263981340099495),
        "Y": (0.9204878425205449,) * 7,
    },
    11: {
        "o": (0.07620124365941772, 9.261951867517112e-09, 1.0540299773801731,
              0.5771294657036102, 0.24276219114441894),
        "a": (0.03948330306001089, 0.05082482218684256, 0.06019906230302147,
              0.0672336586455285, 0.07254461186284945, 0.07671751465399423,
              0.08018991060654367, 0.08317294209469037),
        "Y": (0.9237987563405823, 0.9237987558810012, 0.9237987557582493,
              0.9237987557429854, 0.9237987556307331, 0.923798755541118,
              0.9237987555300222, 0.9237987554920739),
    },
}

# Additional local outer-search candidates.  The pinned path is always included
# separately; these coordinates are floating optimiser output, not certificates.
LOCAL_CANDIDATES = {
    9: ((0.08629105173684307, 0.0026381621145071064, 1.6266482111945477,
         0.5944645821330471, 0.2304539309435725),
        0.05481775300729294, 0.9137089482627098),
    10: ((0.07898292866568017, 5.7115945237432284e-09, 1.0183224282795675,
          0.5820016174685066, 0.2394964164477658),
         0.04510226069491739, 0.9210170713332434),
    11: ((0.07610896367038837, 2.0576502436177357e-09, 1.0569441921967317,
          0.5770019340858492, 0.24289447610192946),
         0.03934518499265072, 0.9238910357320799),
}

BAD_CANDIDATES = {
    9: ((0.0544, 0.0003, 1.0195, 0.601, 0.2372), 0.014356775525, 0.9455999282),
    10: ((0.0617, 0.0, 1.0, 0.5795, 0.2729), 0.0006479708010627241, 0.9383),
    11: ((0.0658, 0.0, 1.0, 0.5687, 0.2891), 1.0e-12, 0.9342),
}


def majorant_value(o, T, a, Y, x, y2):
    """Evaluate the pathwise first-rank majorant, independently of any DP."""
    s, w, t, q, m = o[:5]
    a = np.asarray(a, dtype=float)
    Y = np.asarray(Y, dtype=float)
    N = len(a)
    Y1 = 1.0 - s
    P1 = 1.0 - x
    P = np.r_[1.0, np.cumprod(1.0 - a)]
    W = a * Y
    U = 1.0 - P[:-1] * Y
    SB = []
    for i in range(1, N + 1):
        old = _old_sigma(np.array(P[i - 1]), Y1, i).item()
        new = _split_sigma(np.array(P[i - 1]), P1, Y1, y2, x, i).item()
        SB.append(min(old, new))
    SB = np.asarray(SB)
    A = 1.0 - w / s
    kap = 2.0 * (1.0 - t ** -0.5)
    phi = np.maximum(0.0, T * A * U / m - t) * kap / t
    return float(q * np.dot(W, (T * (1.0 - Y + SB - w) - m + T * w * phi) / (U - w)))


def candidate_rows(k, include_bad=False):
    item = KNOWN_PATHS[k]
    o = item["o"]
    rows = [("pinned", o, item["a"][0], item["Y"][1])]
    o, x, y = LOCAL_CANDIDATES[k]
    rows.append(("local", o, x, y))
    if include_bad:
        o, x, y = BAD_CANDIDATES[k]
        rows.append(("bad", o, x, y))
    return rows


def evaluate_candidates(include_bad=False, refinements=((40, 30), (80, 50), (160, 70), (240, 90))):
    best = {}
    for k in sorted(CAPS):
        T = CAPS[k]
        N = k - 3
        item = KNOWN_PATHS[k]
        F = path_value(item["o"], T, item["a"], item["Y"])
        print("KNOWN", k, "F", format(F, ".15g"), "slack",
              format(slack(item["o"], T, N), ".6g"), flush=True)
        for label, o, x, y in candidate_rows(k, include_bad=include_bad):
            print("CANDIDATE", k, label, "o", o, "a1", x, "Y2", y,
                  "slack", slack(o, T, N), flush=True)
            for n, ny in refinements:
                value, nu = dual_split(o, T, N, x, y, n=n, ny=ny, its=24, hi=32.0)
                print("VALUE", k, label, n, ny, format(value, ".15g"), "nu", nu, flush=True)
                if label != "bad" and (k not in best or value > best[k][0]):
                    best[k] = (value, label, n, nu, o, x, y)
        if k in best:
            print("BEST", k, best[k], flush=True)
    return best


def draw_random_path(k, rng):
    """Draw a strict ordered path and its original and relaxed outer data."""
    T = CAPS[k]
    N = k - 3
    b = float(np.exp(rng.uniform(math.log(0.0056), math.log(0.3))))
    z = np.abs(rng.normal(0.0, 0.35, N))
    Y = (1.0 - b) * np.exp(-0.1 * np.cumsum(z * z))
    s = 1.0 - Y[0]
    regime = rng.random()
    a = 1.0 / (1.0 + np.exp(-(math.log(0.55 / N) + rng.normal(0.0, 0.5, N))))
    if regime < 0.25:
        a[0] = float(np.exp(rng.uniform(math.log(1.0e-6), math.log(0.02))))
    elif regime < 0.5:
        a[0] = float(rng.uniform(0.15, 0.6))
    r = float(rng.uniform() ** 3)
    w = b * r
    t = float(1.0 + np.exp(rng.uniform(-5.0, 0.0)))
    P = np.r_[1.0, np.cumprod(1.0 - a)]
    q = float(P[-1])
    R = float(np.dot(a, Y))
    m = float(1.0 / q - 1.0 - R + w)
    o = (s, w, t, q, m)
    if slack(o, T, N) < -1.0e-9:
        return None
    A = 1.0 - w / s
    original = min(T * (b - w) - m, q * (1.0 - r) - 0.345,
                   1.0 / q - (T + 1.0) / T, (T + 1.0) * R - 1.0 / q,
                   T * A * b - t * m, w, m, 1.0 - q, s - b)
    if original < -1.0e-9:
        return None
    return o, a, Y


def random_path_set(k, count, seed):
    rng = np.random.default_rng(seed)
    paths = []
    attempts = 0
    limit = max(10000, count * 100)
    while len(paths) < count and attempts < limit:
        item = draw_random_path(k, rng)
        attempts += 1
        if item is not None:
            paths.append(item)
    if len(paths) < count:
        raise RuntimeError("random admissible-path sampler did not fill its quota")
    return paths, attempts


def check_random_paths(k, count=2000, seed=7700):
    T = CAPS[k]
    N = k - 3
    paths, attempts = random_path_set(k, count, seed + k)
    rows = []
    major_worst = float("inf")
    for o, a, Y in paths:
        F = path_value(o, T, a, Y)
        FM = majorant_value(o, T, a, Y, a[0], Y[1])
        major_worst = min(major_worst, FM - F)
        B = dual_split(o, T, N, a[0], Y[1], n=20, ny=15, its=10)[0]
        rows.append((F - B, F, B, o, a, Y))
    rows.sort(key=lambda row: row[0], reverse=True)
    initial_violations = [row for row in rows if row[0] > 1.0e-8]
    check = rows[:20] + initial_violations
    refined_violations = []
    refined_worst = -float("inf")
    for initial, F, B, o, a, Y in check:
        for n, ny in ((40, 30), (80, 50), (160, 70)):
            value = dual_split(o, T, N, a[0], Y[1], n=n, ny=ny, its=20, hi=32.0)[0]
            deficit = F - value
            refined_worst = max(refined_worst, deficit)
            if deficit > 1.0e-8:
                refined_violations.append((k, n, deficit, F, value, o, a, Y))
    print("RANDOM", k, "paths", len(paths), "attempts", attempts,
          "initial_violations", len(initial_violations),
          "refined_violations", len(refined_violations),
          "worst_initial_deficit", rows[0][0],
          "worst_refined_deficit", refined_worst,
          "minimum_majorant_slack", major_worst, flush=True)
    if major_worst < -1.0e-8:
        refined_violations.append((k, "majorant", major_worst))
    return refined_violations


def check_known_paths():
    failures = []
    for k in sorted(CAPS):
        T = CAPS[k]
        N = k - 3
        item = KNOWN_PATHS[k]
        o, a, Y = item["o"], item["a"], item["Y"]
        F = path_value(o, T, a, Y)
        FM = majorant_value(o, T, a, Y, a[0], Y[1])
        B = dual_split(o, T, N, a[0], Y[1], n=240, ny=90, its=24, hi=32.0)[0]
        print("KNOWN_CHECK", k, "F", F, "majorant", FM, "dual", B,
              "F_minus_dual", F - B, "majorant_minus_F", FM - F, flush=True)
        if F > B + 1.0e-8 or FM < F - 1.0e-8:
            failures.append((k, F, FM, B))
    return failures


def self_test():
    failures = []
    # Encoder/decoder round trips include the boundary-heavy known points.
    for k, item in KNOWN_PATHS.items():
        o = item["o"]
        x = item["a"][0]
        y = item["Y"][1]
        z = _encode_outer(o, x, y / (1.0 - o[0]), k - 3)
        oo, xx, yy, _ = _decode_outer(z, k - 3)
        if max(abs(oo[j] - o[j]) for j in range(5)) > 1.0e-7 or abs(xx - x) > 1.0e-8 or abs(yy - y) > 1.0e-7:
            failures.append(("roundtrip", k, oo, o, xx, x, yy, y))
        o5 = _decode_outer5(_encode_outer5(o, k - 3), k - 3)
        if max(abs(o5[j] - o[j]) for j in range(5)) > 1.0e-7:
            failures.append(("roundtrip5", k, o5, o))
    # The prefix inequality is algebraic and does not need outer feasibility.
    rng = np.random.default_rng(12345)
    minimum = float("inf")
    for _ in range(5000):
        N = 6
        Y1 = 0.93
        x = float(rng.uniform(1.0e-5, 0.5))
        y2 = Y1 * float(rng.uniform(0.2, 1.0))
        a = rng.uniform(0.0001, 0.5, N)
        a[0] = x
        Y = np.r_[Y1, y2, np.sort(rng.uniform(0.05, y2, N - 2))[::-1]]
        P = np.r_[1.0, np.cumprod(1.0 - a)]
        S = np.r_[0.0, np.cumsum(a * Y)]
        for i in range(1, N + 1):
            old = _old_sigma(np.array(P[i - 1]), Y1, i).item()
            new = _split_sigma(np.array(P[i - 1]), 1.0 - x, Y1, y2, x, i).item()
            minimum = min(minimum, min(old, new) - S[i - 1])
    print("SELF_PREFIX minimum_slack", minimum, flush=True)
    if minimum < -1.0e-10:
        failures.append(("prefix", minimum))
    # Exact multiplier identity before taking the positive-part majorant.
    identity_worst = 0.0
    for _ in range(1000):
        N = 6
        T = CAPS[9]
        a = rng.uniform(0.01, 0.3, N)
        Y = np.sort(rng.uniform(0.2, 0.92, N))[::-1]
        Y[0] = 0.92
        P = np.r_[1.0, np.cumprod(1.0 - a)]
        q = P[-1]
        R = float(np.dot(a, Y))
        o = (0.08, 0.001, 1.2, q, 1.0 / q - 1.0 - R + 0.001)
        W = a * Y
        S = np.r_[0.0, np.cumsum(W)]
        U = 1.0 - P[:-1] * Y
        A = 1.0 - o[1] / o[0]
        kap = 2.0 * (1.0 - o[2] ** -0.5)
        phi = np.maximum(0.0, T * A * U / o[4] - o[2]) * kap / o[2]
        c = o[3] * T * W / (U - o[1])
        b = o[3] * W * (T * (1.0 - Y - o[1]) - o[4] + T * o[1] * phi) / (U - o[1])
        original = float(np.sum(b + c * S[:-1]))
        lam = np.r_[0.0, rng.normal(0.0, 2.0, N - 1), 0.0]
        transformed = float(np.sum(b - lam[1:] * W + (c - lam[1:] + lam[:-1]) * S[:-1]))
        identity_worst = max(identity_worst, abs(original - transformed))
    print("SELF_MULTIPLIER identity_max_error", identity_worst, flush=True)
    if identity_worst > 1.0e-10:
        failures.append(("multiplier_identity", identity_worst))
    # Brute-force N=3 grid check of the split Bellman recursion at fixed nu.
    o = (0.08, 0.001, 1.2, 0.55, 0.25)
    T = CAPS[9]
    N = 3
    x = 0.07
    y2 = 0.88
    n = 3
    ny = 4
    nu = 0.73
    s, w, t, q, m = o
    Y1 = 1.0 - s
    P1 = 1.0 - x
    P = np.exp(np.linspace(math.log(P1), math.log(q), n + 1))
    Y = y2 * (1.0 - np.linspace(0.0, 1.0, ny) ** 1.7)
    Rt = 1.0 / q - 1.0 + w - m
    A = 1.0 - w / s
    kap = 2.0 * (1.0 - t ** -0.5)
    U1 = s
    phi1 = max(0.0, T * A * U1 / m - t) * kap / t
    r1 = q * x * Y1 * (T * (1.0 - Y1 - w) - m + T * w * phi1) / (U1 - w)
    a2 = 1.0 - P / P1
    U2 = 1.0 - P1 * y2
    phi2 = max(0.0, T * A * U2 / m - t) * kap / t
    r2 = q * a2 * y2 * (T * (1.0 - y2 + x * Y1 - w) - m + T * w * phi2) / (U2 - w)
    brute = -float("inf")
    for v2 in range(n + 1):
        for v3 in range(v2, n + 1):
            for j in range(ny):
                aa = 1.0 - P[v3] / P[v2]
                yy = Y[j]
                U = 1.0 - P[v2] * yy
                phi = max(0.0, T * A * U / m - t) * kap / t
                SB = min(_old_sigma(np.array(P[v2]), Y1, 3).item(),
                         _split_sigma(np.array(P[v2]), P1, Y1, y2, x, 3).item())
                r3 = q * aa * yy * (T * (1.0 - yy + SB - w) - m + T * w * phi) / (U - w)
                R = x * Y1 + a2[v2] * y2 + aa * yy
                brute = max(brute, r1 + r2[v2] + r3 + nu * (R - Rt))
    dp = dual_split(o, T, N, x, y2, n=n, ny=ny, its=1, lo=nu, hi=nu)[0]
    print("SELF_BRUTE force", brute, "dp", dp, "error", dp - brute, flush=True)
    if abs(dp - brute) > 1.0e-9:
        failures.append(("brute_force", brute, dp))
    print("SELF_TEST_FAILURES", len(failures), flush=True)
    return failures


def counterexamples():
    """Print strict-interior counterexamples for the two rejected shortcuts."""
    T = CAPS[9]
    N = 6
    eps = 1.0e-6
    b = 0.07
    w = 1.0e-8
    failures = []
    old_values = []
    for s in (0.08, 0.10):
        a = np.array([eps, 0.06, 0.08, 0.10, 0.12, 0.14])
        Y = np.r_[1.0 - s, np.full(N - 1, 0.89)]
        P = np.r_[1.0, np.cumprod(1.0 - a)]
        q = float(P[-1])
        W = a * Y
        R = float(np.sum(W))
        m = float(1.0 / q - 1.0 - R + w)
        o = (s, w, 1.0, q, m)
        S = np.r_[0.0, np.cumsum(W)]
        U = 1.0 - P[:-1] * Y
        H = U - w
        G = S[:-1] - Y * (1.0 - P[:-1])
        beta = T + (T * G - m) / H
        beta_drop = T - m / H
        F = path_value(o, T, a, Y)
        F_drop = float(q * np.dot(W, beta_drop))
        original = min(T * (b - w) - m, q * (1.0 - w / b) - 0.345,
                       1.0 / q - (T + 1.0) / T, (T + 1.0) * R - 1.0 / q,
                       T * (1.0 - w / s) * b - m, w, m, 1.0 - q, s - b)
        old = dual_multiplier(o, T, N, np.zeros(N - 1), n=80, ny=50, its=20, hi=32.0)[0]
        old_values.append(old)
        print("COUNTEREXAMPLE s", s, "b", b, "w", w, "q", q, "m", m,
              "original_margin", original, "F", F, "F_drop_G", F_drop,
              "gap", F - F_drop, "old_dual", old, "G", G, flush=True)
        if original < -1.0e-9 or F <= F_drop:
            failures.append(("reverse_order", s, original, F, F_drop))
    # In the a1=w=0 limit actual F is independent of s, but the old dual
    # decreases; hence larger-s exclusion does not dominate the smaller-s dual.
    print("COUNTEREXAMPLE dual_direction old_s_0.08", old_values[0],
          "old_s_0.10", old_values[1], "difference", old_values[0] - old_values[1], flush=True)
    if not old_values[0] > old_values[1]:
        failures.append(("dual_direction", old_values))
    print("COUNTEREXAMPLE_FAILURES", len(failures), flush=True)
    return failures


def fixed_path_set(k, count, seed):
    """Continuous paths with fixed outer q,R and fixed first two ranks."""
    item = KNOWN_PATHS[k]
    o = item["o"]
    base = np.asarray(item["a"], dtype=float)
    x = float(base[0])
    y = float(item["Y"][1])
    T = CAPS[k]
    N = k - 3
    Y1 = 1.0 - o[0]
    q = o[3]
    Rt = 1.0 / q - 1.0 + o[1] - o[4]
    P1 = 1.0 - x
    rng = np.random.default_rng(seed)
    paths = []
    attempts = 0
    limit = max(10000, count * 100)
    while len(paths) < count and attempts < limit:
        attempts += 1
        scale = 10.0 ** rng.uniform(-3.2, -1.3)
        lb = np.log1p(-base[1:]) + rng.normal(0.0, scale, N - 1)
        lb = np.clip(lb, -50.0, -1.0e-12)
        lb *= math.log(q / P1) / np.sum(lb)
        a = np.r_[x, 1.0 - np.exp(lb)]
        if np.any(a <= 0.0) or np.any(a >= 1.0):
            continue
        drops = np.abs(rng.normal(0.0, scale * (0.02 if rng.random() < 0.8 else 0.3), N - 2))
        ratios = np.exp(-np.r_[0.0, np.cumsum(drops[:-1])])
        H = float(np.dot(a[2:], ratios))
        d = (Rt - (x * Y1 + a[1] * y)) / (y * H)
        if not (1.0e-8 < d <= 1.0):
            continue
        Y = np.r_[Y1, y, d * y * ratios]
        if np.any(np.diff(Y) > 1.0e-10) or np.any(Y <= 0.0):
            continue
        details = path_details(o, T, a, Y)
        if (abs(details["q_path"] - q) > 1.0e-9 or
                abs(details["R"] - Rt) > 1.0e-8 or
                details["min_z_minus_t"] < -1.0e-8):
            continue
        paths.append((a, Y))
    if len(paths) < count:
        raise RuntimeError("fixed-terminal sampler did not fill its quota")
    return paths, attempts


def check_fixed_paths(k, count=1000, seed=2000):
    item = KNOWN_PATHS[k]
    o = item["o"]
    T = CAPS[k]
    N = k - 3
    x = item["a"][0]
    y = item["Y"][1]
    paths, attempts = fixed_path_set(k, count, seed + k)
    B = dual_split(o, T, N, x, y, n=160, ny=70, its=20, hi=32.0)[0]
    worst = -float("inf")
    major_worst = float("inf")
    failures = []
    for a, Y in paths:
        F = path_value(o, T, a, Y)
        FM = majorant_value(o, T, a, Y, x, y)
        worst = max(worst, F - B)
        major_worst = min(major_worst, FM - F)
        if F > B + 1.0e-8 or FM < F - 1.0e-8:
            failures.append((k, F, FM, B, a, Y))
    print("FIXED", k, "paths", len(paths), "attempts", attempts,
          "dual", B, "worst_F_minus_dual", worst,
          "minimum_majorant_slack", major_worst,
          "failures", len(failures), flush=True)
    return failures


def _decode_outer5(z, N):
    s = float(_sigmoid(-z[0]))
    w = float(s * _sigmoid(z[1]))
    t = float(1.0 + np.exp(z[2]))
    q = float(_sigmoid(z[3]))
    m = float(mlow(s, w, q, N) + z[4] ** 2)
    return s, w, t, q, m


def _encode_outer5(o, N):
    s, w, t, q, m = o
    return np.array([
        math.log(1.0 / s - 1.0), math.log(w / (s - w) + 1.0e-12),
        math.log(max(t - 1.0, 1.0e-12)), math.log(q / (1.0 - q)),
        math.sqrt(max(0.0, m - mlow(s, w, q, N))),
    ])


def search_multiplier(k, seed, seconds, lam, n=16, ny=12, its=10):
    """Time-limited outer search for one fixed constant multiplier vector."""
    from scipy.optimize import minimize
    T = CAPS[k]
    N = k - 3
    lam = np.asarray(lam, dtype=float)
    rng = np.random.default_rng(seed)
    begin = time.time()
    best = (-float("inf"), None)

    def draw():
        while True:
            s = float(np.exp(rng.uniform(math.log(0.0056), 0.0)))
            w = float(s * rng.uniform() ** rng.choice([1, 3, 8]))
            q = float(rng.uniform(0.345, T / (T + 1.0)))
            ml = mlow(s, w, q, N)
            mu = T * (s - w)
            if mu <= ml:
                continue
            m = float(ml + (mu - ml) * rng.uniform() ** rng.choice([1, 3]))
            t = float((mu / m) ** rng.uniform()) if m > 0 else 1.0
            o = (s, w, t, q, m)
            if slack(o, T, N) >= 0:
                return o

    def value(o, nn, nyy, ii, hi=16.0):
        return dual_multiplier(o, T, N, lam, n=nn, ny=nyy, its=ii, hi=hi)[0]

    def objective(z):
        o = _decode_outer5(z, N)
        c = slack(o, T, N)
        if c < -1.0e-9:
            return 5.0 + min(50.0, -c)
        v = value(o, n, ny, its)
        return -v if np.isfinite(v) else 1.0e6

    # Pin the direct maximiser and bad region before random starts.
    initial = [KNOWN_PATHS[k]["o"], BAD_CANDIDATES[k][0]]
    initial.extend(draw() for _ in range(10))
    o = max(initial, key=lambda z: value(z, max(8, n // 2), max(8, ny // 2), 6))
    best = (value(o, n, ny, its), o)
    starts = 0
    while time.time() - begin < seconds:
        candidates = [draw() for _ in range(10)]
        o = max(candidates, key=lambda z: value(z, max(8, n // 2), max(8, ny // 2), 6))
        result = minimize(objective, _encode_outer5(o, N), method="Nelder-Mead",
                          options={"maxfev": 260, "fatol": 2.0e-5, "xatol": 2.0e-3})
        oo = _decode_outer5(result.x, N)
        if slack(oo, T, N) >= -1.0e-8:
            vv = value(oo, n, ny, its)
            if vv > best[0]:
                best = (vv, oo)
        starts += 1
        print("MULTIPLIER_START", k, starts, "best", best[0], "o", best[1], flush=True)
    print("MULTIPLIER_FINAL", k, "seed", seed, "lambda", lam,
          "coarse", best[0], "o", best[1], flush=True)
    for nn, nyy in ((40, 30), (80, 50), (160, 70)):
        print("MULTIPLIER_REFINE", k, nn, value(best[1], nn, nyy, 20, hi=32.0), flush=True)
    return best


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("point")
    p.add_argument("--n", type=int, default=40)
    p.add_argument("--ny", type=int, default=30)
    p = sub.add_parser("search")
    p.add_argument("k", type=int, choices=sorted(CAPS))
    p.add_argument("seed", type=int)
    p.add_argument("seconds", type=float)
    p.add_argument("--n", type=int, default=16)
    p.add_argument("--ny", type=int, default=12)
    p.add_argument("--its", type=int, default=9)
    p.add_argument("--min-a1", type=float, default=0.0)
    p = sub.add_parser("search-multiplier")
    p.add_argument("k", type=int, choices=sorted(CAPS))
    p.add_argument("seed", type=int)
    p.add_argument("seconds", type=float)
    p.add_argument("--n", type=int, default=16)
    p.add_argument("--ny", type=int, default=12)
    p.add_argument("--its", type=int, default=10)
    p = sub.add_parser("candidates")
    p.add_argument("--bad", action="store_true")
    p.add_argument("--quick", action="store_true")
    p = sub.add_parser("known")
    p = sub.add_parser("validate")
    p.add_argument("--count", type=int, default=2000)
    p.add_argument("--seed", type=int, default=7700)
    p = sub.add_parser("self-test")
    p = sub.add_parser("counterexamples")
    p = sub.add_parser("fixed")
    p.add_argument("--count", type=int, default=1000)
    p.add_argument("--seed", type=int, default=2000)
    p.add_argument("--k", type=int, choices=sorted(CAPS), default=0)
    args = ap.parse_args()
    if args.cmd == "search":
        search_split(args.k, args.seed, args.seconds, n=args.n, ny=args.ny,
                     its=args.its, min_a1=args.min_a1)
        return 0
    if args.cmd == "search-multiplier":
        lam = np.linspace(-0.35, 0.25, args.k - 4)
        search_multiplier(args.k, args.seed, args.seconds, lam,
                          n=args.n, ny=args.ny, its=args.its)
        return 0
    if args.cmd == "candidates":
        refinements = ((40, 30), (80, 50), (160, 70)) if args.quick else ((40, 30), (80, 50), (160, 70), (240, 90))
        evaluate_candidates(include_bad=args.bad, refinements=refinements)
        return 0
    if args.cmd == "known":
        return 1 if check_known_paths() else 0
    if args.cmd == "validate":
        failures = []
        for k in sorted(CAPS):
            failures.extend(check_random_paths(k, count=args.count, seed=args.seed))
        failures.extend(check_known_paths())
        print("VALIDATION_FAILURES", len(failures), flush=True)
        return 1 if failures else 0
    if args.cmd == "self-test":
        return 1 if self_test() else 0
    if args.cmd == "counterexamples":
        return 1 if counterexamples() else 0
    if args.cmd == "fixed":
        failures = []
        for k in ((10, 11) if args.k == 0 else (args.k,)):
            failures.extend(check_fixed_paths(k, count=args.count, seed=args.seed))
        print("FIXED_FAILURES", len(failures), flush=True)
        return 1 if failures else 0
    if args.cmd == "point":
        o = (0.0544, 0.0003, 1.0195, 0.601, 0.2372)
        for x in (0.0001, 0.01, 0.05, 0.15):
            for y in (0.80, 0.89, 0.9456):
                if y > 1 - o[0]:
                    continue
                b = dual_split(o, CAPS[9], 6, x, y, n=args.n, ny=args.ny, its=10)
                print("x", x, "y", y, "bound", b, flush=True)
        return 0
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
