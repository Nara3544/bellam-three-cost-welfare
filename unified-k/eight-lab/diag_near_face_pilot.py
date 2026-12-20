#!/usr/bin/env python3
"""Pilot measurements for DIAG_NEAR_FACE (near-face hazard deletion).

Modes: delete, face, deriv, slab, all.  Exact Fraction arithmetic in proof
paths; floats only in reported diagnostics.  Run with -B, assertions on.
"""
import random
import sys
from fractions import Fraction as Q
from math import prod
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

K_STAR = Q(204903, 45097)
K7_FLOOR = Q(231, 50)
# Candidate domain from diag_stationary_finite_gate.py
A_LO, A_HI = Q(647, 2048), Q(959, 1024)
R_LO, R_HI = Q(31, 2000), Q(2, 5)
A_MAX = Q(37, 100)
X_LO = 1 / (1 + R_HI)   # 5/7
X_HI = 1 / (1 + R_LO)   # 2000/2031


def components_m(al, x):
    """Equal-profit diagonal tree B, L=SG for m=len(al) hazards (exact)."""
    m = len(al)
    q = prod(1 - a for a in al)
    M = 1 - q * (1 + x * sum(al))
    SM = Q(0)
    SG = Q(0)

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = prod(1 - al[u] for u in range(i + 1, j)) * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(m, Q(1), Q(1))
    return 1 + M * SM, SG


def residual_rs(al, x):
    """Rs = 45097*B - 204903*L = 45097*(B - K*L); Rs>0 iff B/L>K*."""
    B, L = components_m(al, x)
    return 45097 * B - 204903 * L


class Dual:
    """Exact first-order dual number in one direction."""
    def __init__(self, v, d=Q(0)):
        self.v, self.d = v, d

    def __add__(self, o):
        o = Dual(o)
        return Dual(self.v + o.v, self.d + o.d)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.v, -self.d)

    def __sub__(self, o):
        return self + -Dual(o)

    def __rsub__(self, o):
        return Dual(o) + -self

    def __mul__(self, o):
        o = Dual(o)
        return Dual(self.v * o.v, self.d * o.v + self.v * o.d)

    __rmul__ = __mul__

    def inv(self):
        v = 1 / self.v
        return Dual(v, -self.d * v * v)

    def __truediv__(self, o):
        return self * Dual(o).inv()


def components_m_dual(al, x, dir_index):
    """B, L with derivatives w.r.t. al[dir_index] (dir_index<len(al)) or x."""
    m = len(al)
    al = [Dual(a, Q(1) if i == dir_index else Q(0)) for i, a in enumerate(al)]
    x = Dual(x, Q(1) if dir_index == m else Q(0))
    q = prod(1 - a for a in al)
    M = 1 - q * (1 + x * sum(al))
    SM = Dual(Q(0))
    SG = Dual(Q(0))

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = prod(1 - al[u] for u in range(i + 1, j)) * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(m, Dual(Q(1)), Dual(Q(1)))
    return 1 + M * SM, SG


def residual_rs_dual(al, x, dir_index):
    B, L = components_m_dual(al, x, dir_index)
    R = 45097 * B - 204903 * L
    return R.v, R.d


def sample_domain(rng, near_face_index=None, t=None):
    """Sample a point in the candidate domain D (approximately)."""
    while True:
        A_target = Q(rng.uniform(float(A_LO) + 0.01, float(A_HI) - 0.01)).limit_denominator(10**6)
        us = [rng.random() for _ in range(7)]
        tot = sum(us)
        al = [Q(u / tot) * A_target for u in us]
        al = [a.limit_denominator(10**8) for a in al]
        if all(0 < a < A_MAX for a in al):
            break
    r = Q(rng.uniform(float(R_LO) + 0.001, float(R_HI) - 0.001)).limit_denominator(10**6)
    x = 1 / (1 + r)
    if near_face_index is not None:
        al[near_face_index] = Q(t)
        # keep A in range by nudging another coordinate if needed
        A = sum(al)
        if not (A_LO < A < A_HI):
            j = (near_face_index + 1) % 7
            al[j] = al[j] + (A_LO + A_HI) / 2 - A
            if not (0 < al[j] < A_MAX):
                return sample_domain(rng, near_face_index, t)
    return al, x


def mode_delete(rng, n=8):
    """Verify: setting a_i=0 in the 8-cost tree gives exactly the 7-cost tree
    on the reduced hazard vector, for EVERY index i (arbitrary rank)."""
    from diag_stationary_pilot import components as components8_ref
    # sanity: generalized m=7 matches the reference implementation
    for _ in range(3):
        al, x = sample_domain(rng)
        assert components_m(al, x) == components8_ref(al, x)
    print("DELETE sanity: components_m(m=7) == diag_stationary_pilot.components", flush=True)
    for i in range(7):
        for _ in range(n):
            al, x = sample_domain(rng)
            al0 = list(al)
            al0[i] = Q(0)
            B8, L8 = components_m(al0, x)
            red = al[:i] + al[i + 1:]
            B7, L7 = components_m(red, x)
            assert (B8, L8) == (B7, L7), (i, al, x)
        print(f"DELETE PASS index {i}: a_{i}=0 gives exactly the 6-hazard tree "
              f"on the reduced vector (same x), {n} points", flush=True)
    # seven-cost floor sanity on the reduced tree
    worst = None
    for _ in range(30):
        al, x = sample_domain(rng)
        red = al[:3] + al[4:]
        B7, L7 = components_m(red, x)
        if L7 > 0:
            k = B7 / L7
            if worst is None or k < worst:
                worst = k
    print(f"DELETE seven-cost floor sanity: min sampled B7/L7 = {float(worst):.6f} "
          f"(floor {float(K7_FLOOR)})", flush=True)
    assert worst > K7_FLOOR


def face_margin_bound(eps):
    """Analytic uniform lower bound on Rs at the face a_i=0, for points of D
    with a_i <= eps.  Rs >= (172257/50) * q7 * x * A7 with
    q7 >= (63/100)^6, x > 5/7, A7 >= 647/2048 - eps."""
    gap = 45097 * (K7_FLOOR - K_STAR)   # = 172257/50
    assert gap == Q(172257, 50)
    q7 = (1 - A_MAX) ** 6
    return gap * q7 * X_LO * (A_LO - eps)


def mode_face(rng, n=40):
    """Measure actual face residuals vs the analytic uniform bound."""
    eps = Q(1, 1000)
    bound = face_margin_bound(eps)
    print(f"FACE analytic uniform Rs lower bound (eps=1/1000): {float(bound):.6f}",
          flush=True)
    worst = None
    worst_ratio = None
    for _ in range(n):
        al, x = sample_domain(rng)
        for i in range(7):
            al0 = list(al)
            al0[i] = Q(0)
            rs = residual_rs(al0, x)
            red = al[:i] + al[i + 1:]
            B7, L7 = components_m(red, x)
            q7 = prod(1 - a for a in red)
            A7 = sum(red)
            analytic = 45097 * (K7_FLOOR - K_STAR) * q7 * x * A7
            assert rs >= analytic > 0
            assert rs >= bound, (rs, bound)
            if worst is None or rs < worst:
                worst = rs
            ratio = rs / analytic
            if worst_ratio is None or ratio < worst_ratio:
                worst_ratio = ratio
    print(f"FACE sampled min Rs on faces: {float(worst):.6f} "
          f"(bound {float(bound):.6f}); min actual/analytic ratio {float(worst_ratio):.3f}",
          flush=True)


def components_m_float(al, x, dir_index=None):
    """Float B, L (and derivative w.r.t. coordinate dir_index if given)."""
    m = len(al)
    if dir_index is None:
        al = [float(a) for a in al]
        x = float(x)
        d_al = [0.0] * m
        d_x = 0.0
    else:
        al = [float(a) for a in al]
        x = float(x)
        d_al = [1.0 if i == dir_index else 0.0 for i in range(m)]
        d_x = 1.0 if dir_index == m else 0.0

    def dprod(factors, dfactors):
        # value and derivative of a product
        v = 1.0
        d = 0.0
        for f, df in zip(factors, dfactors):
            d = d * f + v * df
            v = v * f
        return v, d

    qv, qd = dprod([1 - a for a in al], [-da for da in d_al])
    S = sum(al)
    dS = sum(d_al)
    Mv = 1 - qv * (1 + x * S)
    Md = -(qd * (1 + x * S) + qv * (d_x * S + x * dS))
    SMv = SMd = SGv = SGd = 0.0

    def tree(j, zv, zd, wv, wd):
        nonlocal SMv, SMd, SGv, SGd
        for i in range(j):
            factors = [1 - al[u] for u in range(i + 1, j)] + [1 - zv]
            dfactors = [-d_al[u] for u in range(i + 1, j)] + [-zd]
            sv, sd = dprod(factors, dfactors)
            gv = al[i] * x * (1 - sv)
            gd = d_al[i] * x * (1 - sv) + al[i] * d_x * (1 - sv) - al[i] * x * sd
            zzv = al[i] * sv
            zzd = d_al[i] * sv + al[i] * sd
            Su = sum(al[:i])
            dSu = sum(d_al[:i])
            Ev = 1 + x * (Su - 1 + zzv)
            Ed = d_x * (Su - 1 + zzv) + x * (dSu + zzd)
            wgv = wv * gv
            wgd = wd * gv + wv * gd
            Wv = wgv / Ev
            Wd = (wgd * Ev - wgv * Ed) / (Ev * Ev)
            SMv += Wv
            SMd += Wd
            SGv += qv * wgv
            SGd += qd * wgv + qv * wgd
            tree(i, zzv, zzd, Wv, Wd)

    tree(m, 1.0, 0.0, 1.0, 0.0)
    Bv = 1 + Mv * SMv
    Bd = Md * SMv + Mv * SMd
    return (Bv, Bd), (SGv, SGd)


def mode_deriv(rng, n=30):
    """Measure |dRs/da_i| at sampled near-face points (floats), and the
    actual transport loss Rs(z) - Rs(z^0) for small t."""
    for t in (Q(1, 10000), Q(1, 1000), Q(1, 100), Q(1, 10)):
        worst_d = 0.0
        worst_drop = 0.0
        worst_drop_rate = 0.0
        for _ in range(n):
            i = rng.randrange(7)
            al, x = sample_domain(rng, near_face_index=i, t=t)
            (Bv, Bd), (Lv, Ld) = components_m_float(al, x, dir_index=i)
            d = 45097 * Bd - 204903 * Ld
            rs = 45097 * Bv - 204903 * Lv
            al0 = list(al)
            al0[i] = Q(0)
            (B0, _), (L0, _) = components_m_float(al0, x)
            rs0 = 45097 * B0 - 204903 * L0
            drop = rs0 - rs
            worst_d = max(worst_d, abs(d))
            worst_drop = max(worst_drop, drop)
            worst_drop_rate = max(worst_drop_rate, drop / float(t))
        print(f"DERIV t={float(t):.1e}: max|dRs/da_i|={worst_d:.1f} "
              f"max drop={worst_drop:.4f} max drop/t={worst_drop_rate:.1f}",
              flush=True)


def mode_scales(rng, n=60):
    """Measure B, L, F, dF/da_i, dRs/da_i across D, incl. near r lower bound,
    and the correlation between face margin and derivative size."""
    print("SCALES point samples (floats):", flush=True)
    rows = []
    for _ in range(n):
        i = rng.randrange(7)
        # half the samples near the r lower bound, half uniform
        if rng.random() < 0.5:
            r = Q(rng.uniform(float(R_LO), float(R_LO) + 0.02)).limit_denominator(10**6)
            x = 1 / (1 + r)
            al, _ = sample_domain(rng)
            # resample hazards to keep A in range with this x (A indep of x)
        else:
            al, x = sample_domain(rng)
        t = Q(1, 1000)
        al[i] = t
        A = sum(al)
        if not (A_LO < A < A_HI):
            continue
        (Bv, Bd), (Lv, Ld) = components_m_float(al, x, dir_index=i)
        F = Bv / (Bv + Lv)
        dF = (Lv * Bd - Bv * Ld) / (Bv + Lv) ** 2
        dRs = 45097 * Bd - 204903 * Ld
        al0 = list(al)
        al0[i] = Q(0)
        (B0, _), (L0, _) = components_m_float(al0, x)
        F0 = B0 / (B0 + L0)
        Rs0 = 45097 * B0 - 204903 * L0
        q7 = float(prod(1 - a for a in al0))
        A7 = float(sum(al0))
        rows.append((float(x), F, F0, dF, dRs, Rs0, q7 * float(x) * A7, Lv, Bv))
    rows.sort(key=lambda r: r[3] if r[3] == r[3] else 0)
    print(f"{'x':>8} {'F':>8} {'F0':>8} {'dF/da_i':>10} {'dRs/da_i':>12} "
          f"{'Rs0':>10} {'q7xA7':>8} {'L':>10} {'B':>10}", flush=True)
    for r in rows[:5] + rows[-5:]:
        print(f"{r[0]:8.4f} {r[1]:8.4f} {r[2]:8.4f} {r[3]:10.3g} {r[4]:12.6g} "
              f"{r[5]:10.4g} {r[6]:8.4f} {r[7]:10.4g} {r[8]:10.4g}", flush=True)
    maxdF = max(abs(r[3]) for r in rows)
    maxdRs = max(abs(r[4]) for r in rows)
    minF0 = min(r[2] for r in rows)
    minRs0 = min(r[5] for r in rows)
    # worst-case transport ratio in welfare units: (F0 - tau*)/|dF|
    tau = 204903 / 250000
    worst = min((r[2] - tau) / abs(r[3]) for r in rows if abs(r[3]) > 1e-12)
    worstRs = min(r[5] / abs(r[4]) for r in rows if abs(r[4]) > 1e-12)
    print(f"SCALES max|dF/da_i|={maxdF:.4g} max|dRs/da_i|={maxdRs:.4g} "
          f"min F0={minF0:.6f} min Rs0={minRs0:.4g}", flush=True)
    print(f"SCALES worst per-point eps (welfare)={worst:.4g} "
          f"(Rs)={worstRs:.4g}", flush=True)


def mode_treeq(rng, n=400):
    """Empirical maxima of tree quantities over D (floats): H, G, SM, SG,
    max node weight, B, L -- to calibrate analytic bounds."""
    worst = {"H": 0, "G": 0, "SM": 0, "SG": 0, "w": 0, "B": 0, "L": 0,
             "dF": 0, "minE": 1e9}
    arg = {}
    for _ in range(n):
        # adversarial-ish sampling: r near lower bound half the time
        if rng.random() < 0.5:
            r = float(R_LO) + rng.random() * 0.03
        else:
            r = float(R_LO) + rng.random() * (float(R_HI) - float(R_LO))
        x = 1.0 / (1.0 + r)
        while True:
            A_target = float(A_LO) + rng.random() * (float(A_HI) - float(A_LO))
            us = [rng.random() for _ in range(7)]
            tot = sum(us)
            al = [u / tot * A_target for u in us]
            if all(0 < a < float(A_MAX) for a in al):
                break
        i = rng.randrange(7)
        al[i] = rng.random() * 0.01  # near-face
        q = prod(1 - a for a in al)
        A = sum(al)
        M = 1 - q * (1 + x * A)
        SM = SG = 0.0
        maxw = 0.0
        minE = 1e9
        H = 0.0

        def tree(j, z, w):
            nonlocal SM, SG, maxw, minE, H
            for i2 in range(j):
                s = prod(1 - al[u] for u in range(i2 + 1, j)) * (1 - z)
                g = al[i2] * x * (1 - s)
                zz = al[i2] * s
                E = 1 + x * (sum(al[:i2]) - 1 + zz)
                wg = w * g
                W = wg / E
                SM += W
                SG += q * wg
                H += W
                maxw = max(maxw, W)
                minE = min(minE, E)
                tree(i2, zz, W)

        tree(7, 1.0, 1.0)
        B = 1 + M * SM
        L = SG
        G = (1 + r) * L / q
        (Bv, Bd), (Lv, Ld) = components_m_float(al, x, dir_index=i)
        dF = abs((Lv * Bd - Bv * Ld) / (Bv + Lv) ** 2)
        for k, v in (("H", H), ("G", G), ("SM", SM), ("SG", SG), ("w", maxw),
                     ("B", B), ("L", L), ("dF", dF)):
            if v > worst[k]:
                worst[k] = v
                arg[k] = (r, A, al[:], x)
        if minE < worst["minE"]:
            worst["minE"] = minE
    for k in ("H", "G", "SM", "SG", "w", "B", "L", "dF", "minE"):
        print(f"TREEQ max {k} = {worst[k]:.6g}", flush=True)
    r, A, al, x = arg.get("H", (0, 0, [], 0))
    print(f"TREEQ argmax H: r={r:.5f} A={A:.4f} x={x:.4f} "
          f"al={[round(a,4) for a in al]}", flush=True)
    r, A, al, x = arg.get("dF", (0, 0, [], 0))
    print(f"TREEQ argmax dF: r={r:.5f} A={A:.4f} x={x:.4f} "
          f"al={[round(a,4) for a in al]}", flush=True)


def mode_lemmas(rng, n=300):
    """Verify the analytic lemmas exactly at sampled points (floats):
    (L1) L >= q*x*A  (root-edge bound)
    (L2) B >= 1      (M = q*x*delta > 0 since delta >= A^2/2)
    (L3) SM == H     (sum of node weights; B = 1 + M*SM = 1 + q*x*delta*H)
    (L4) every node weight w_v <= 1 + A/r  (telescoping edge bound)
    (L5) E = x*(r + beta_child) with beta = S_j + z decreasing along edges
    """
    worst = {"L1": 1e9, "L2": 1e9, "L3": 0.0, "L4": 0.0, "L5": 0.0}
    for _ in range(n):
        r = float(R_LO) + rng.random() * (float(R_HI) - float(R_LO))
        x = 1.0 / (1.0 + r)
        while True:
            A_target = float(A_LO) + rng.random() * (float(A_HI) - float(A_LO))
            us = [rng.random() for _ in range(7)]
            tot = sum(us)
            al = [u / tot * A_target for u in us]
            if all(0 < a < float(A_MAX) for a in al):
                break
        i = rng.randrange(7)
        al[i] = rng.random() * 0.05
        q = prod(1 - a for a in al)
        A = sum(al)
        M = 1 - q * (1 + x * A)
        SM = SG = 0.0
        H = 0.0
        maxratio = 0.0
        maxbetajump = 0.0
        minLbound = 1e9
        minB = 1e9

        def tree(j, z, w, beta_parent):
            nonlocal SM, SG, H, maxratio, maxbetajump, minLbound, minB
            for i2 in range(j):
                s = prod(1 - al[u] for u in range(i2 + 1, j)) * (1 - z)
                g = al[i2] * x * (1 - s)
                zz = al[i2] * s
                E = 1 + x * (sum(al[:i2]) - 1 + zz)
                wg = w * g
                W = wg / E
                SM += W
                SG += q * wg
                H += W
                beta_child = sum(al[:i2]) + zz
                # L5: E == x*(r + beta_child)
                maxbetajump = max(maxbetajump, abs(E - x * (r + beta_child)))
                # beta decreases along edges
                assert beta_child <= beta_parent + 1e-12
                # L4: node weight W <= 1 + A/r
                maxratio = max(maxratio, W / (1 + A / r))
                tree(i2, zz, W, beta_child)

        tree(7, 1.0, 1.0, A + 1.0)
        B = 1 + M * SM
        L = SG
        minLbound = min(minLbound, L - q * x * A)
        minB = min(minB, B)
        worst["L1"] = min(worst["L1"], minLbound)
        worst["L2"] = min(worst["L2"], minB)
        worst["L3"] = max(worst["L3"], abs(SM - H))
        worst["L4"] = max(worst["L4"], maxratio)
        worst["L5"] = max(worst["L5"], maxbetajump)
    print(f"LEMMA L1 min(L - q*x*A) = {worst['L1']:.3g} (>=0 required)", flush=True)
    print(f"LEMMA L2 min B = {worst['L2']:.6g} (>=1 required)", flush=True)
    print(f"LEMMA L3 max |SM - H| = {worst['L3']:.3g} (==0 required)", flush=True)
    print(f"LEMMA L4 max w_v/(1+A/r) = {worst['L4']:.6g} (<=1 required)", flush=True)
    print(f"LEMMA L5 max |E - x*(r+beta)| = {worst['L5']:.3g} (==0 required)", flush=True)
    assert worst["L1"] >= -1e-12 and worst["L2"] >= 1 - 1e-12
    assert worst["L3"] <= 1e-9 and worst["L4"] <= 1 + 1e-9 and worst["L5"] <= 1e-9
    print("LEMMA PASS all five", flush=True)


def mode_slab(rng):
    """Interval first-order AD (direction i only) of welfare F on slabs
    B x [0,eps]; measure the derivative enclosure vs box size."""
    SC = 1 << 64

    class Idx:
        """Closed dyadic interval, outward exact integers, scale 2^64."""
        __slots__ = ("lo", "hi")

        def __init__(self, lo, hi=None):
            if isinstance(lo, Idx):
                self.lo, self.hi = lo.lo, lo.hi
            elif hi is None:
                self.lo = self.hi = lo * SC
            else:
                assert lo <= hi
                self.lo, self.hi = lo, hi

        @classmethod
        def bounds(cls, lo, hi):
            def fl(v):
                return v.numerator * SC // v.denominator
            return cls(fl(lo), -fl(-hi))

        def __neg__(self):
            return Idx(-self.hi, -self.lo)

        def __add__(self, o):
            o = Idx(o)
            return Idx(self.lo + o.lo, self.hi + o.hi)

        __radd__ = __add__

        def __sub__(self, o):
            return self + -Idx(o)

        def __rsub__(self, o):
            return Idx(o) + -self

        def __mul__(self, o):
            o = Idx(o)
            c = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
            return Idx(min(c) // SC, -(-max(c) // SC))

        __rmul__ = __mul__

        def inv(self):
            if self.lo <= 0:
                raise ArithmeticError("nonpositive denominator")
            return Idx(SC * SC // self.hi, -(-SC * SC // self.lo))

        def __truediv__(self, o):
            return self * Idx(o).inv()

    class Jet1:
        __slots__ = ("v", "d")

        def __init__(self, v, d=None):
            if isinstance(v, Jet1):
                self.v, self.d = v.v, v.d
                return
            self.v = v if isinstance(v, Idx) else Idx(v)
            self.d = d if d is not None else Idx(0)

        def __add__(self, o):
            o = Jet1(o)
            return Jet1(self.v + o.v, self.d + o.d)

        __radd__ = __add__

        def __neg__(self):
            return Jet1(-self.v, -self.d)

        def __sub__(self, o):
            return self + -Jet1(o)

        def __rsub__(self, o):
            return Jet1(o) + -self

        def __mul__(self, o):
            o = Jet1(o)
            return Jet1(self.v * o.v, self.d * o.v + self.v * o.d)

        __rmul__ = __mul__

        def inv(self):
            v = self.v.inv()
            return Jet1(v, -self.d * v * v)

        def __truediv__(self, o):
            return self * Jet1(o).inv()

    def F_slab(lo, hi, i, eps):
        """Enclosure of (F, dF/da_i) on box with coordinate i in [0, eps]."""
        v = []
        for k in range(8):
            if k == i:
                v.append(Jet1(Idx.bounds(Q(0), eps), Idx(1)))
            else:
                v.append(Jet1(Idx.bounds(lo[k], hi[k])))
        al = v[:7]
        x = v[7]
        q = prod(1 - a for a in al)
        M = 1 - q * (1 + x * sum(al))
        SM = Jet1(Idx(0))
        SG = Jet1(Idx(0))

        def tree(j, z, w):
            nonlocal SM, SG
            for i2 in range(j):
                s = prod(1 - al[u] for u in range(i2 + 1, j)) * (1 - z)
                g = al[i2] * x * (1 - s)
                zz = al[i2] * s
                E = 1 + x * (sum(al[:i2]) - 1 + zz)
                wg = w * g
                W = wg / E
                SM += W
                SG += q * wg
                tree(i2, zz, W)

        tree(7, Jet1(Idx(1)), Jet1(Idx(1)))
        B = 1 + M * SM
        return B / (B + SG)

    import itertools
    import time
    eps = Q(1, 1000)
    i = 0
    for divisions in (1, 2, 3):
        t0 = time.time()
        worst_d = None
        worst_vw = None
        fails = 0
        total = 0
        ranges = []
        for k in range(8):
            if k == i:
                ranges.append([(Q(0), eps)])
            elif k < 7:
                lo, hi = Q(0), A_MAX
                step = (hi - lo) / divisions
                ranges.append([(lo + step * d, lo + step * (d + 1))
                               for d in range(divisions)])
            else:
                lo, hi = X_LO, X_HI
                step = (hi - lo) / divisions
                ranges.append([(lo + step * d, lo + step * (d + 1))
                               for d in range(divisions)])
        for combo in itertools.product(*ranges):
            lo = [c[0] for c in combo]
            hi = [c[1] for c in combo]
            total += 1
            try:
                R = F_slab(lo, hi, i, eps)
            except ArithmeticError:
                fails += 1
                continue
            mag = max(-R.d.lo, R.d.hi)
            vw = R.v.hi - R.v.lo
            if worst_d is None or mag > worst_d:
                worst_d = mag
            if worst_vw is None or vw > worst_vw:
                worst_vw = vw
        wd = Q(worst_d, SC) if worst_d is not None else None
        wv = Q(worst_vw, SC) if worst_vw is not None else None
        wds = f"{float(wd):.6g}" if wd is not None else "None"
        wvs = f"{float(wv):.6g}" if wv is not None else "None"
        print(f"SLAB div={divisions}: boxes={total} fails={fails} "
              f"max|dF/da_i| enc={wds} "
              f"max F width={wvs} "
              f"secs={time.time()-t0:.1f}", flush=True)


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    rng = random.Random(20261219)
    if mode in ("delete", "all"):
        mode_delete(rng)
    if mode in ("face", "all"):
        mode_face(rng)
    if mode in ("deriv", "all"):
        mode_deriv(rng)
    if mode in ("lemmas", "all"):
        mode_lemmas(rng)
    if mode in ("treeq", "all"):
        mode_treeq(rng)
    if mode in ("scales", "all"):
        mode_scales(rng)
    if mode in ("slab", "all"):
        mode_slab(rng)


if __name__ == "__main__":
    main()
