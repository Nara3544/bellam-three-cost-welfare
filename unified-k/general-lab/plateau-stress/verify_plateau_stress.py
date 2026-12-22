#!/usr/bin/env python3
"""Independent exact audit and k=9, l=2 stress test for plateau-excess.

Run without -O:
    python3 -B verify_plateau_stress.py

Only the read-only canonical engine is imported. Every proof assertion uses
Fraction or integer-square-root arithmetic; floats are used only in diagnostics.
"""
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("run without -O")

ROOT = Path(__file__).resolve().parents[3]
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "unified-k" / "breaker"))
import canonical_k as ck  # noqa: E402

T0 = F(454362, 100000)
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


def exp_upper(x, terms=24):
    """Exact upper bound for exp(x), 0<=x<terms+2, via Taylor remainder."""
    assert 0 <= x < terms + 2
    total = F(0)
    factorial = F(1)
    power = F(1)
    for n in range(terms + 1):
        if n:
            factorial *= n
            power *= x
        total += power / factorial
    # The tail terms after n=terms have ratios at most x/(terms+2).
    next_term = power * x / (factorial * (terms + 1))
    remainder = next_term / (1 - x / (terms + 2))
    return total + remainder


def build_candidate():
    """Exact rational k=9 seller with two inactive and six live root ranks."""
    den = 10**6
    Q = F(828498, den)
    u = F(6415, den)
    v = 1 - Q - u
    c1 = F(84476, den)
    c2 = F(89887, den)
    hazards = [F(x, den) for x in (51364, 65364, 76494, 85070, 91910, 97607)]
    Y = F(900691, den)
    profits = [Y] * 6

    P = [F(1)]
    for a in hazards:
        P.append(P[-1] * (1 - a))
    q = P[-1]
    costs = [F(0), c1, c2] + [1 - P[i] * profits[i - 1] for i in range(1, 7)]
    masses = [Q * q, u * q, v * q] + [
        q * hazards[i - 1] / P[i] for i in range(1, 7)
    ]
    seller = ck.ExactSeller.from_cf(costs, masses)
    assert seller.F[2] == q
    assert sum(masses) == 1

    w = u * c1 + v * c2
    s = 1 - Y
    rows = []
    profit_sum = F(0)
    for i, (a, Yi) in enumerate(zip(hazards, profits)):
        W = a * Yi
        U = 1 - P[i] * Yi
        D = 1 - Yi + profit_sum - w
        G = profit_sum - Yi + P[i] * Yi
        rows.append({"W": W, "D": D, "U": U, "G": G})
        profit_sum += W
    mp = seller.M / q
    assert mp == 1 / q - 1 - profit_sum + w
    A = 1 - w / s
    return {
        "seller": seller, "Q": Q, "u": u, "v": v, "c1": c1, "c2": c2,
        "hazards": hazards, "profits": profits, "Y": Y, "P": P, "q": q,
        "w": w, "s": s, "rows": rows, "profit_sum": profit_sum,
        "mp": mp, "A": A,
    }


def aligned_majorant(data, T=T1):
    """Inherited B(T,2), recomputed from the aligned physical rows."""
    q, w, mp, A = (data[z] for z in ("q", "w", "mp", "A"))
    eta2 = F(8, 27)
    total = F(0)
    for row in data["rows"]:
        W, D, U, G = (row[z] for z in ("W", "D", "U", "G"))
        ell = eta2 * T * w * (T * A * U / mp - 1)
        total += q * W * (T + ((T + 1) * G - mp + ell) / D)
    return total


def check_static_constraints(data):
    """Exact R1-R3, high-contact, and K-independent scalar screens."""
    s = data["seller"]
    Q, q, w, mp, A = (data[z] for z in ("Q", "q", "w", "mp", "A"))
    c1, c2, Y = data["c1"], data["c2"], data["Y"]
    assert Q > F(57, 100)
    assert 1 - Q > F(1, 24)
    assert Q * q > F(69, 200)
    assert mp > 0 and A > 0 and data["s"] > w
    assert data["v"] > 0 and c1 < c2 < data["s"]

    for row in data["rows"]:
        W, D, U, G = (row[z] for z in ("W", "D", "U", "G"))
        assert D > 0 and G >= 0 and U >= data["s"]
        assert G == D - U + w
        assert s.E(U) == q * D
        rho = w * A * U / (mp * D)
        assert 0 <= rho <= 1
        assert A * U / mp > 1 / T1

    # Sufficient record-block inequalities, followed by an exact root replay.
    raw1 = (Q + data["u"]) * (1 - c1)
    raw2 = 1 - c2
    assert raw2 >= Y and raw2 >= Q and raw2 >= raw1
    root = s.theta_at(F(1))
    expected = [F(0), F(0)] + [1 - data["P"][i] * Y for i in range(6)]
    assert [row[0] for row in root] == expected

    gaps = [(1 - c2) * s.F[2] - (1 - s.c[i]) * s.F[i]
            for i in range(3, s.k)]
    assert all(gap >= 0 for gap in gaps)
    for i in range(3, s.k):
        for v in (c2, data["s"], s.c[i], F(1)):
            if v <= c2 or v > 1:
                continue
            Ab = (v - c2) * s.F[2]
            live = (v - s.c[i]) * s.F[i]
            assert Ab - live == gaps[i - 3] + (1 - v) * (s.F[i] - s.F[2]) >= 0

    C = 1 / q
    z = data["profit_sum"]
    asum = sum(data["hazards"], F(0))
    assert C >= 1 + asum
    # This directed Taylor upper bound proves C >= exp(asum) exactly.
    assert C >= exp_upper(asum)
    assert z <= (1 - c2) * asum
    return {"B": aligned_majorant(data), "gaps": gaps, "C": C, "z": z,
            "asum": asum, "G1": q * z}


def check_k_constraints(data, static, K):
    s = data["seller"]
    Q, q, w, mp = (data[z] for z in ("Q", "q", "w", "mp"))
    c1, c2 = data["c1"], data["c2"]
    C, z = static["C"], static["z"]
    h = mp / (Q * K)
    assert h < c1
    assert data["s"] > h
    assert w >= (1 - Q) * h
    assert w <= (1 - Q) * c2
    assert mp < K * Q * c1
    assert C <= (K + 1) * z
    assert C >= (K + 1) / K
    assert Q * q * (K + 1) > 1
    r4_margin = static["B"] - (1 + (T1 - K) * static["G1"])
    assert static["B"] > 1 and r4_margin > 0
    return {"h": h, "r4_margin": r4_margin}


class RawRecursion:
    """Independent raw recursive replay; not a running-max substitute."""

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


def engine_replay(data, K):
    """Zero-width engine scores plus an independent raw recursive identity."""
    s = data["seller"]
    env = ck.ExactCanonicalEnv(s, K)
    rec = RawRecursion(s, K)
    lo, hi, terms = env.score_interval(tol=TOL, max_splits=5000)
    assert lo == hi
    root = s.theta_at(F(1))
    nvalues = {}
    for idx, (t, _mi, ri) in enumerate(root):
        i = idx + 1
        if ri < 0 or t <= 0:
            assert terms[idx][1] == terms[idx][2] == 0
            nvalues[i] = F(0)
            continue
        assert t <= s.c[-1]
        nlo, nhi = env.n_interval(t, tol=TOL, max_splits=5000)
        plo, phi = env.psi_interval_at(t, tol=TOL, max_splits=5000)
        raw = rec.n(t)
        assert nlo == nhi == plo == phi == raw
        gain = s.f[i] * (1 - s.c[i])
        assert terms[idx][1] == terms[idx][2] == gain * raw
        assert raw <= K + 1
        nvalues[i] = raw
    assert terms[0][1] == terms[1][1] == 0
    assert all(terms[i][1] > 0 for i in range(2, 8))

    recursive_score = F(0)
    for idx, (t, _mi, ri) in enumerate(root):
        i = idx + 1
        if ri < 0 or t <= 0 or s.c[i] >= 1:
            continue
        recursive_score += s.f[i] * (1 - s.c[i]) * rec.n(t)
    assert recursive_score == lo

    Nlo, Nhi = env.n_interval(data["c2"], tol=TOL, max_splits=5000)
    assert Nlo == Nhi
    raw_b_lo, raw_b_hi = env.psi_interval_at(data["c2"], tol=TOL, max_splits=5000)
    assert raw_b_lo == raw_b_hi == rec.n(data["c2"])
    return {"env": env, "rec": rec, "S": lo, "N": Nlo, "nvalues": nvalues,
            "root_raw_gap_max": F(0), "b_raw_gap": Nlo - rec.n(data["c2"]),
            "max_live_n": max(nvalues[i] for i in range(3, 9))}


def parameters(data, K, N, Lmax_hi, L1max_hi):
    s = data["seller"]
    q, p, sr = s.f[:3]
    c, b = s.c[1:3]
    F1, FF = s.F[1], s.F[2]
    M = s.M
    W = p * c + sr * b
    A = b * FF - W
    assert A == q * b + p * (b - c)
    assert A > q * c > M / K
    assert L1max_hi <= Lmax_hi
    return {"q": q, "p": p, "s": sr, "c": c, "b": b, "F1": F1, "F": FF,
            "M": M, "K": K, "N": N, "W": W, "A": A, "H": p + sr,
            "Lmax": Lmax_hi, "L1max": L1max_hi, "MoK": M / K,
            "vstar": (b * FF - c * F1) / sr}


def live_G(seller, b, x):
    return sum((seller.f[i] * max(F(0), x - (seller.c[i] - b))
                for i in range(3, seller.k)), F(0))


def piecewise_certificate(seller, par):
    """Independently construct and verify every affine polynomial piece."""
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
        pieces.append({"xl": xl, "xr": xr, "u": u, "lam": lam,
                       "right": right, "required": required})
        required = right
    for left, right in zip(pieces, pieces[1:]):
        assert left["xr"] == right["xl"]
        assert right["u"] >= left["right"]
    return pieces


def eval_piecewise(pieces, x):
    """Left-continuous evaluation: the left piece owns each internal knot."""
    assert 0 <= x <= pieces[-1]["xr"]
    for piece in pieces:
        if x <= piece["xr"]:
            return piece["u"] + piece["lam"] * (x - piece["xl"])
    raise AssertionError(x)


def global_certificate(seller, par):
    K, sr, b, M, FF, A = (par[z] for z in ("K", "s", "b", "M", "F", "A"))
    N, Lmax = par["N"], par["Lmax"]
    G1 = live_G(seller, b, 1 - b)
    gamma = G1 / (1 - b)
    R0 = Lmax - M
    R1 = sr * N + K * gamma
    u = max(N - K, R0 / A)
    lam = max(F(0), (R1 - FF * u) / A)
    assert A * u >= R0 and A * lam + FF * u >= R1 and lam >= 0
    return u, lam


def check_low_regime_grid(seller, par):
    """Replay both low-charge regimes and the affine allowance on a grid."""
    q, p, sr, c, b = (par[z] for z in ("q", "p", "s", "c", "b"))
    F1, FF, M, K, N = (par[z] for z in ("F1", "F", "M", "K", "N"))
    A, H, W = par["A"], par["H"], par["W"]
    Lmax, L1max, MoK = par["Lmax"], par["L1max"], par["MoK"]
    r = p / q
    points = {b + (1 - b) * F(j, 16) for j in range(1, 17)}
    points.update(seller.c[3:])
    points.add(par["vstar"])
    for v in sorted(points):
        if v <= b or v > 1:
            continue
        x = v - b
        Ac, Ab = (v - c) * F1, (v - b) * FF
        actual = seller.theta_at(v)
        if Ac >= Ab:
            theta_c = max(F(0), c - r * (v - c))
            theta_b = v - Ab / F1
            assert actual[0][0] == theta_c and actual[1][0] == theta_b
            D1 = q * theta_c
            assert D1 == max(F(0), q * c - p * (v - c))
            if D1 > MoK:
                L1 = (q * c - D1) * (K - M / D1)
                assert 0 <= L1 <= L1max
            upper = L1max + sr * N * x
        else:
            theta = max(F(0), v - Ab / q)
            assert actual[0][0] == theta and actual[1][0] == theta
            D = max(F(0), b * FF - H * v)
            if D > MoK:
                L = (A - D) * (K - M / D)
                assert 0 <= L <= Lmax
                upper = Lmax
            else:
                upper = F(0)
        assert upper <= Lmax + sr * N * x
        G = live_G(seller, b, x)
        assert seller.E(v) == FF * v - W + G


def root_certificate_bounds(data, par, pieces, replay):
    s = data["seller"]
    K, b = par["K"], par["b"]
    root = s.theta_at(F(1))
    Lroot = F(0)
    for i in (1, 2):
        t = root[i - 1][0]
        gain = s.f[i] * (1 - s.c[i])
        Lroot += gain * replay["nvalues"][i]
    assert Lroot == 0

    Upw = Lroot
    Uceil = Lroot
    Umin = Lroot
    for i in range(3, s.k):
        t = root[i - 1][0]
        gain = s.f[i] * (1 - s.c[i])
        assert gain > 0 and b <= t <= s.c[-1]
        phi = eval_piecewise(pieces, t - b)
        Upw += gain * (K + phi)
        Uceil += gain * (K + 1)
        Umin += gain * (K + min(phi, F(1)))
    u, lam = global_certificate(s, par)
    Uglob = Lroot
    for i in range(3, s.k):
        t = root[i - 1][0]
        gain = s.f[i] * (1 - s.c[i])
        Uglob += gain * (K + u + lam * (t - b))
    assert Upw <= Uglob
    assert Upw >= replay["S"] and Uglob >= replay["S"]
    direct_score = Lroot + sum((s.f[i] * (1 - s.c[i]) * replay["nvalues"][i]
                                for i in range(3, s.k)), F(0))
    assert direct_score == replay["S"]
    return {"Upw": Upw, "Uglob": Uglob, "Uceil": Uceil, "Umin": Umin,
            "Lroot": Lroot}


def run_case(data, static, label, K, print_exact=False):
    kconst = check_k_constraints(data, static, K)
    replay = engine_replay(data, K)
    s = data["seller"]
    q, c, A, M = s.f[0], s.c[1], None, s.M
    b = data["c2"]
    FF = s.F[2]
    Wlow = s.f[1] * c + s.f[2] * b
    A = b * FF - Wlow
    loA, _hiA = sqrt_bracket(K * M * A)
    lo1, _hi1 = sqrt_bracket(K * M * q * c)
    Lmax_hi = K * A + M - 2 * loA
    L1max_hi = K * q * c + M - 2 * lo1
    par = parameters(data, K, replay["N"], Lmax_hi, L1max_hi)
    check_low_regime_grid(s, par)
    pieces = piecewise_certificate(s, par)
    bounds = root_certificate_bounds(data, par, pieces, replay)
    U, S = bounds["Upw"], replay["S"]
    assert U > 1 and S < 1
    assert bounds["Uceil"] > 1

    print(f"PASS {label}: k=9, l=2, high contact, exact R1-R4 and scalar screens")
    print(f"  K={K} ({diagnostic(K)})")
    print(f"  h={diagnostic(kconst['h'])} < c1={diagnostic(data['c1'])}; "
          f"min high-contact gap={diagnostic(min(static['gaps']))}")
    print(f"  N={diagnostic(replay['N'])}; b raw-gap={diagnostic(replay['b_raw_gap'])}; "
          f"all positive root-cutoff gaps=0")
    print(f"  S={diagnostic(S)} [zero-width exact engine + raw recursion]; "
          f"max live n={diagnostic(replay['max_live_n'])} <= K+1={diagnostic(K + 1)}")
    print(f"  Upw={diagnostic(U)}; Uglob={diagnostic(bounds['Uglob'])}; "
          f"Uceil={diagnostic(bounds['Uceil'])}; Umin={diagnostic(bounds['Umin'])}")
    print(f"  lost inequalities: Upw-1={diagnostic(U - 1)}; "
          f"1-S={diagnostic(1 - S)}; Upw-S={diagnostic(U - S)}")
    print(f"  B(T1,2)={diagnostic(static['B'])}; "
          f"R4 margin={diagnostic(kconst['r4_margin'])}")
    print(f"  sha256 Upw={digest(U)} S={digest(S)} Upw-S={digest(U - S)}")
    if print_exact:
        for name, value in (("Upw-1", U - 1), ("1-S", 1 - S),
                            ("Upw-S", U - S), ("R4-margin", kconst["r4_margin"])):
            print(f"  EXACT {name} = {value.numerator}/{value.denominator}")
    return {"U": U, "S": S, "bounds": bounds, "replay": replay,
            "r4_margin": kconst["r4_margin"]}


def main():
    data = build_candidate()
    static = check_static_constraints(data)
    print("=== Independent plateau supersolution audit and exact stress witness ===")
    print(f"candidate Q={data['Q']} u={data['u']} v={data['v']}")
    print(f"candidate c1={data['c1']} c2={data['c2']} Y={data['Y']}")
    print("candidate hazards=", [str(a) for a in data["hazards"]])
    print(f"B(T1,2)={static['B']} ({diagnostic(static['B'])})")
    results = {}
    for label, K in (("K_LO", K_LO), ("K_HI", K_HI), ("T1", T1)):
        results[label] = run_case(data, static, label, K, print_exact=(label == "K_LO"))
    assert K_LO < K_HI < T1
    assert T1 - K_HI == F(8629309333, 10**16)
    print("ALL INDEPENDENT EXACT CHECKS PASSED")
    print("Scope: relaxed necessary inequalities only; high equality and R5 stationarity are not imposed.")


if __name__ == "__main__":
    main()
