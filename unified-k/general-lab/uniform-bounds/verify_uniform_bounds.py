#!/usr/bin/env python3
"""Short exact checks for general-lab/uniform-bounds/README.md.

Stdlib only. All logic checks use exact rational arithmetic (Fraction);
no floats appear in any logic check. Logarithm inequalities are verified
through exact rational series bounds (exp series lower bounds, alternating
log series), never through floating point.

Run:  python3 -B verify_uniform_bounds.py
"""
import hashlib
import random
import re
import sys
from fractions import Fraction as F

FAIL = []


def check(name, ok):
    print(("PASS " if ok else "FAIL ") + name)
    if not ok:
        FAIL.append(name)


# ---------------------------------------------------------------- helpers
def exp_geq(z, terms=14):
    """Exact lower bound on exp(z) for rational z >= 0: partial series."""
    s = F(1)
    term = F(1)
    for k in range(1, terms + 1):
        term = term * z / k
        s += term
    return s


def log_leq(x, z):
    """Exact check: log(1+x) <= z  for rational x >= 0, z >= 0.

    Sufficient condition used: 1+x <= exp(z), verified by the exact
    partial exp series (a lower bound on exp(z) for z >= 0).
    """
    if x < 0 or z < 0:
        return False
    return 1 + x <= exp_geq(z)


def log_ge(x, z):
    """Exact check: log(1+x) >= z for rational 0 <= x <= 1, z >= 0.

    Uses the alternating series log(1+x) >= x - x^2/2 (valid 0<=x<=1)
    and requires z <= x - x^2/2.
    """
    if not (0 <= x <= 1) or z < 0:
        return False
    return z <= x - x * x / 2


def rnd_family(rng, m, ordered=True, first_drop_j=None):
    """Seeded rational family: hazards, profits, x, q.

    Returns dict with a[], y[], x, r, q, f[], P[], c[].
    Masses f_i = q a_i / P_i sum with f_0 = q to exactly 1.
    Costs c_i = 1 - x P_i y_i (the relation derived in the note).
    """
    while True:
        a = [F(rng.randint(1, 9), rng.randint(10, 40)) for _ in range(m)]
        if all(0 < ai < 1 for ai in a):
            break
    P = [F(1)]
    for ai in a:
        P.append(P[-1] * (1 - ai))
    q = P[-1]  # total mass 1 forces q = f_0 = P_m (as in TRUE-RADIAL)
    x = F(rng.randint(1, 9), rng.randint(10, 25))
    r = 1 / x - 1
    if first_drop_j is None:
        y = [F(rng.randint(5, 10), 10) for _ in range(m)]
        if ordered:
            y = sorted(y, reverse=True)
        y[0] = F(1)
    else:
        j = first_drop_j
        y = [F(1)] * j + [F(rng.randint(5, 9), 10) for _ in range(m - j)]
        y[j:] = sorted(y[j:], reverse=True)
        if not (0 < y[j] < 1):
            y[j] = F(4, 5)
    f = [q] + [q * a[i] / P[i + 1] for i in range(m)]
    c = [F(0)] + [1 - x * P[i + 1] * y[i] for i in range(m)]
    return dict(a=a, y=y, x=x, r=r, q=q, f=f, P=P, c=c, m=m)


def b_of(fam, h):
    """b_v = 1 - h + sum_l a_l (y_l - h/P_l)_+  (l over positive ranks)."""
    a, y, P = fam["a"], fam["y"], fam["P"]
    s = 1 - h
    for l in range(fam["m"]):
        t = y[l] - h / P[l + 1]
        if t > 0:
            s += a[l] * t
    return s


def E_of(fam, v):
    """E(v) = sum_l f_l (v - c_l)_+ including f_0 = q at c_0 = 0."""
    s = F(0)
    for l in range(fam["m"] + 1):
        t = v - fam["c"][l]
        if t > 0:
            s += fam["f"][l] * t
    return s


# ---------------------------------------------------------------- 1. model
def check_model(rng):
    ok_all = True
    for _ in range(40):
        fam = rnd_family(rng, rng.randint(2, 6))
        a, y, x, r, q, f, P, c = (fam[k] for k in ("a", "y", "x", "r", "q", "f", "P", "c"))
        m = fam["m"]
        # masses sum to 1
        ok_all &= sum(f) == 1
        # c_i = 1 - x P_i y_i  <=>  f_i (1 - c_i) = q x a_i y_i
        for i in range(m):
            ok_all &= f[i + 1] * (1 - c[i + 1]) == q * x * a[i] * y[i]
        # E(v)/(q x) = r + b_v  at random nodes v = 1 - x h
        for _ in range(4):
            h = F(rng.randint(0, 20), 20)
            v = 1 - x * h
            ok_all &= E_of(fam, v) == q * x * (r + b_of(fam, h))
        # child rule: h' = P_{i-1} y_i - (a_i/(1-a_i)) h_u, and weight rule
        for _ in range(4):
            i = rng.randrange(m)
            hu = F(rng.randint(0, 10), 20)
            u = 1 - x * hu
            if not (c[i + 1] < u):
                continue
            vp = c[i + 1] - (a[i] / (1 - a[i])) * (u - c[i + 1])
            hp = (1 - vp) / x
            ok_all &= hp == P[i] * y[i] - (a[i] / (1 - a[i])) * hu
            g = a[i] * (y[i] - hu / P[i + 1])
            if g > 0:
                w_ratio_direct = f[i + 1] * (u - c[i + 1]) / E_of(fam, vp)
                w_ratio_gain = g / (r + b_of(fam, hp))
                ok_all &= w_ratio_direct == w_ratio_gain
    check("model: masses, c_i relation, E=r+b, child rule, weight rule", ok_all)


# ---------------------------------------------------------------- 2. bound A
def check_boundA(rng):
    ok = True
    for _ in range(60):
        m = rng.randint(2, 7)
        a = [F(rng.randint(1, 9), rng.randint(10, 40)) for _ in range(m)]
        if not all(0 < ai < 1 for ai in a):
            continue
        P = [F(1)]
        for ai in a:
            P.append(P[-1] * (1 - ai))
        p = [F(0)]
        for ai in a:
            p.append(p[-1] + ai)
        i = rng.randrange(1, m)
        t = F(rng.randint(0, 9), 10)
        # telescoping: sum h_l (1+p_{l-1}) = p_i, h_l = a_l P_i / P_l
        s1 = sum(a[l] * P[i] / P[l + 1] * (1 + p[l]) for l in range(i))
        ok &= s1 == p[i]
        # sum g_l (1+p_{l-1}) = p_i t + sum a_l p_{l-1}, g_l = a_l(1-(P_i/P_l)(1-t))
        s2 = sum(a[l] * (1 - (P[i] / P[l + 1]) * (1 - t)) * (1 + p[l]) for l in range(i))
        s3 = p[i] * t + sum(a[l] * p[l] for l in range(i))
        ok &= s2 == s3
        # sum a_l p_{l-1} <= p_i^2 / 2
        ok &= sum(a[l] * p[l] for l in range(i)) <= p[i] * p[i] / 2
        # sum_{l<i} a_l / P_l = 1/P_i - 1  (used for 1-Q telescoping)
        ok &= sum(a[l] / P[l + 1] for l in range(i)) == 1 / P[i] - 1
    check("boundA: telescoping identities, p^2/2 bound, 1/P-1 sum", ok)

    # root rank-j child denominator b_v = P + h in a first-drop family
    ok = True
    for _ in range(40):
        m = rng.randint(3, 7)
        j = rng.randint(1, m - 1)  # first drop at rank j+1 (0-based j)
        fam = rnd_family(rng, m, first_drop_j=j)
        a, y, x, r, P = fam["a"], fam["y"], fam["x"], fam["r"], fam["P"]
        jj = j  # drop rank index (0-based); prefix ranks 0..jj-1 have y=1
        if jj == 0:
            continue
        Ppre = sum(a[:jj])           # P = sum_{i<j} a_i
        Q = P[jj]                    # P_{j-1} in 1-based = P[jj] 0-based list
        b = a[jj]
        yj = y[jj]
        hdecl = 1 - yj
        hv = Q * yj                  # root rank-j child price coefficient
        ok &= b_of(fam, hv) == Ppre + hdecl          # b_v = P + h
        ok &= r + b_of(fam, hv) == r + Ppre + hdecl  # denominator = V
        # plateau children (ranks 1..jj-1, 0-based 1..jj-1): b_v = p_{i-1}
        for i in range(1, jj):
            ok &= b_of(fam, P[i]) == sum(a[:i])
        # rank-1 child: b_v = 0
        ok &= b_of(fam, F(1)) == 0
        # U = E(c_j)/(qx) = r + 1 + P - (1-b) y = V + b y
        cj = fam["c"][jj + 1]
        hj = (1 - cj) / x
        U = r + b_of(fam, hj)
        V = r + Ppre + hdecl
        ok &= U == r + 1 + Ppre - (1 - b) * yj
        ok &= U == V + b * yj
        # rank-j child at a parent with coefficient alpha: L_j = U - b l
        for _ in range(3):
            alpha = F(rng.randint(0, 10), 10) * yj
            if alpha > yj:
                alpha = yj
            hvu = alpha * P[jj + 1]          # h_v = alpha * P_j
            l = yj - alpha
            hc = Q * (yj - alpha * b)        # child coefficient
            ok &= hc == Q * yj - (b / (1 - b)) * hvu
            # ranks > j never live at the rank-j child; rank j term <= 0
            for l2 in range(jj + 1, m):
                ok &= y[l2] - hc / P[l2 + 1] <= 0
            ok &= yj - hc / P[jj + 1] <= 0
            bc = b_of(fam, hc)
            ok &= r + bc == U - b * l
            # parent denominator decomposition: r+b_v = U + l + sum_{l>j} g_l
            bv = b_of(fam, hvu)
            gl = sum(a[l2] * max(F(0), y[l2] - hvu / P[l2 + 1]) for l2 in range(jj + 1, m))
            ok &= r + bv == U + l + gl
    check("boundA/B: root child denominators, U=V+by, L_j=U-bl, parent decomp", ok)

    # nmax increasing in h: derivative numerator P*D - P^2/2 + d > 0
    ok = True
    for _ in range(60):
        P = F(rng.randint(1, 30), 100)
        r = F(rng.randint(1, 30), 10)
        d = F(rng.randint(0, 20), 100)
        D = r + P
        ok &= P * D - P * P / 2 + d > 0
    check("boundA: nmax increasing in h (PD - P^2/2 + d > 0)", ok)


# ---------------------------------------------------------------- 3. bound B
def check_boundB(rng):
    # left rectangles: a_i/(r+p_{i-1}) >= log((r+p_i)/(r+p_{i-1})), telescoping
    ok = True
    for _ in range(60):
        m = rng.randint(2, 7)
        a = [F(rng.randint(1, 9), rng.randint(10, 40)) for _ in range(m)]
        if not all(0 < ai < 1 for ai in a):
            continue
        r = F(rng.randint(1, 20), 10)
        p = [F(0)]
        for ai in a:
            p.append(p[-1] + ai)
        u = a[0]
        j = rng.randint(2, m)  # prefix through rank j (1-based), P = p[j]
        total = F(0)
        for i in range(1, j):  # ranks 2..j (1-based) -> 0-based 1..j-1
            w = a[i] / (r + p[i])
            z = a[i] / (r + p[i])
            # log((r+p_{i+1})/(r+p_i)) <= z  via 1+z' <= exp(z) with
            # z' = a_i/(r+p_i): ratio = 1 + a_i/(r+p_i)
            ok &= log_leq(a[i] / (r + p[i]), z)
            total += w
        # telescoped log target: log(1+(P-u)/R) <= sum of weights, checked
        # per-term above; also check the target argument identity
        P = p[j]
        R = r + u
        ok &= (r + P) / R == 1 + (P - u) / R
        ok &= total >= 0
    check("boundB: left-rectangle per-term log bounds + target identity", ok)


# ---------------------------------------------------------------- 4. bound C
def check_boundC(rng):
    ok = True
    eps = F(3, 20)
    for _ in range(80):
        t = F(rng.randint(0, 30), 10)
        U = F(rng.randint(1, 30), 10)
        # phi increasing in t: phi(t2,U) >= phi(t1,U) for t2>t1
        t1 = F(rng.randint(0, 20), 10)
        t2 = t1 + F(rng.randint(1, 10), 10)
        # phi(t2)-phi(t1) = (t2-t1) - U*log((U+e+t2)/(U+e+t1)) >= 0
        # <=> log(ratio) <= (t2-t1)/U  <=> ratio <= exp((t2-t1)/U)
        ratio = (U + eps + t2) / (U + eps + t1)
        ok &= log_leq(ratio - 1, (t2 - t1) / U)
        # phi decreasing in U: d/dU [U log(1+t/(U+e))] >= 0 follows from
        # log(1+s) >= [U/(U+e)] * s/(1+s); check both sides exactly.
        U1 = F(rng.randint(1, 20), 10)
        U2 = U1 + F(rng.randint(1, 10), 10)
        s1 = t / (U1 + eps)
        s2 = t / (U2 + eps)
        if s1 <= 1 and s2 <= 1:
            ok &= log_ge(s2, (U2 / (U2 + eps)) * s2 / (1 + s2))
            ok &= log_ge(s1, (U1 / (U1 + eps)) * s1 / (1 + s1))
            ok &= (U2 / (U2 + eps)) * s2 / (1 + s2) <= s2 - s2 * s2 / 2
        # log(1+s) >= s/(1+s) directly (exact, via (s - s^2/2)(1+s) >= s for s<=1)
        s = F(rng.randint(0, 10), 10)
        ok &= (s - s * s / 2) * (1 + s) >= s
        # l <= 1 - h_v pointwise: -(1-v)(1-P_j) <= x P_j h
        v = F(rng.randint(0, 10), 10)
        Pj = F(rng.randint(1, 9), 10)
        x = F(rng.randint(1, 9), 10)
        h = F(rng.randint(0, 10), 10)
        ok &= -(1 - v) * (1 - Pj) <= x * Pj * h
        # t <= T and U >= U0 in the first-drop setting
        A = F(rng.randint(10, 40), 10)
        P = F(rng.randint(1, 8), 10)
        b0 = F(rng.randint(0, 5), 10)
        b = b0 + F(rng.randint(0, 5), 10)
        y = F(rng.randint(5, 10), 10)
        hd = 1 - y
        r = F(rng.randint(1, 20), 10)
        D = r + P
        V = D + hd
        U = V + b * y
        T = A - P - b0
        U0 = D + b0
        tsum = A - P - b  # upper bound on t = sum_{i>j} a_i y_i
        ok &= tsum <= T
        ok &= U >= U0
    check("boundC: phi monotonicity, log(1+s)>=s/(1+s), l<=1-h, t<=T, U>=U0", ok)


# ---------------------------------------------------------------- 5. bound D
def check_boundD(rng):
    ok = True
    for _ in range(80):
        m = rng.randint(2, 7)
        a = [F(rng.randint(1, 9), rng.randint(10, 40)) for _ in range(m)]
        if not all(0 < ai < 1 for ai in a):
            continue
        P = [F(1)]
        for ai in a:
            P.append(P[-1] * (1 - ai))
        j = rng.randint(1, m - 1)
        Q = P[j]
        # sum_{i<j} a_i Q / P_i = 1 - Q   (1-based i<j -> 0-based l<j-1... use l in range(j))
        s = sum(a[l] * Q / P[l + 1] for l in range(j))
        ok &= s == 1 - Q
        # alpha <= y and l >= 0 at v >= c_j
        x = F(rng.randint(1, 9), 10)
        y = F(rng.randint(5, 10), 10)
        Pj = P[j + 1]
        cj = 1 - x * Pj * y
        v = cj + F(rng.randint(0, 10), 10) * (1 - cj)
        alpha = (1 - v) / (x * Pj)
        l = y - alpha
        ok &= alpha <= y
        ok &= l >= 0
        ok &= l == (v - cj) / (x * Pj)
        # zeta nondecreasing and the chain yW - QN(yW-e) <= zeta(yW) <= zeta(yw)
        f = 1 - sum(a[:j])
        if f < 0:
            f = F(0)
        N = F(rng.randint(0, 10), 10)
        mval = F(rng.randint(0, 20), 10)
        W = F(rng.randint(0, 20), 10)
        w = W + F(rng.randint(0, 10), 10)
        e = F(rng.randint(0, 10), 10) * W  # ensure e <= yW below
        yy = F(rng.randint(5, 10), 10)
        if e > yy * W:
            e = yy * W
        if e > mval:
            e = mval
        QN = Q * N
        fN = f * N

        def zeta(z):
            return z - fN * max(F(0), z - mval)

        lhs = yy * W - QN * (yy * W - e)
        ok &= lhs <= zeta(yy * W)
        ok &= zeta(yy * W) <= zeta(yy * w)
        z1 = F(rng.randint(0, 20), 10)
        z2 = z1 + F(rng.randint(0, 10), 10)
        ok &= zeta(z1) <= zeta(z2)
        # e <= yW always (l <= y)
        ok &= e <= yy * W
    check("boundD: 1-Q telescoping, alpha<=y, l>=0, zeta chain", ok)


# ---------------------------------------------------------------- 6. C++ inventory
def check_cpp():
    from pathlib import Path
    root = Path(__file__).resolve().parent.parent
    src = (root / "drop-110/verify_order_split_drop_110.cpp").read_text(encoding="utf-8")
    wide = (root / "drop-uniform/verify_order_split_drop_uniform.cpp").read_text(encoding="utf-8")
    check("cpp: same implementation at wider cap",
          src.count("I(4071)/1000") == 1 and
          src[src.index("#include"):].replace("I(4071)/1000", "I(448146)/100000") ==
          wide[wide.index("#include"):])
    sha = hashlib.sha256(src.encode("utf-8")).hexdigest()
    check("cpp: pinned SHA-256 c5086231...", sha ==
          "c50862312c8a77d5bb141b3dc1083e92481b4d061b0817a523231a72b3df3bb2")

    patterns = {
        "n0 coarse nmax": r"I n0=1\+\(sq\(P\)/2\+P\*gap-dn\)/\(D\+gap\);",
        "nmax refined": r"I nmax=1\+\(sq\(P\)/2\+P\*h-dn\)/V;",
        "w coarse": r"I w=pos\(H-u/r-logR\(pos\(P-u\),R\)-b\*\(1-gap\)/\(D\+gap\)\);",
        "bw refined": r"I bw=pos\(H-children-u/r-logR\(pos\(P-u\),R\)-b\*y/V\);",
        "m coarse": r"I m=min\(pos\(A-r\*H\)\.h,\(I\(T\.h\)-U\.l\*logR\(T\.h,I\(U\.l\)\+gap\)\)\.h\);",
        "M hazard": r"I M=min\(m\.h,\(I\(T1\.h\)-U1\.l\*logR\(T1\.h,I\(U1\.l\)\+pos\(gap-h\)\.h\)\)\.h\);",
        "N coarse": r"I N=pos\(1-du/D\);",
        "n refined": r"I n=pos\(1-du/V\);",
        "sl refined p": r"I sl=\(1-f\*n\)/V;",
        "slope coarse p": r"I slope=\(1-f\*pos\(1-du/D\)\)/D;",
        "zeta grouping coarse": r"required-n0-w\+f\*N\*pos\(w-m\)-pos\(A-P\)\*slope\*m",
        "zeta grouping refined": r"req-y\*nmax-y\*bw\+f\*n\*pos\(y\*bw-m\)-pos\(A-P\)\*sl\*m",
        "zeta grouping hazard": r"req1-y\*nmax-y\*Wplus\+f\*n\*pos\(y\*Wplus-M\)-B\*sl\*M",
        "pred (2) coarse": r"Z/\(1-b\)-slope\*\(1\+\(1\+pos\(A-P\)\)\*m\)\)\.l>0",
        "pred (2) decline": r"zz/\(1-b\)\+h\*n-y\*sl-sl\*\(1\+pos\(A-P\)\)\*m\)\.l>0",
        "pred (3) coarse": r"required-n0-w\+f\*N\*pos\(w-m\)-pos\(A-P\)\*slope\*m\)\.l>0",
        "pred (3) decline": r"req-y\*nmax-y\*bw\+f\*n\*pos\(y\*bw-m\)-pos\(A-P\)\*sl\*m\)\.l>0",
        "cap initializer": r"I k=\(I\(4071\)/1000\)\.h",
    }
    for name, pat in patterns.items():
        check("cpp: present: " + name, re.search(pat, src) is not None)

    # every ORDER_SPLIT-derived rejection predicate ends in .l>0 (direction)
    bad = []
    for line in src.splitlines():
        if "return true" in line and ("req" in line or "zz/" in line or "Z/(1-b)" in line
                                      or "required" in line):
            if ".l>0" not in line:
                bad.append(line.strip())
    check("cpp: ORDER_SPLIT predicates all reject via .l>0", not bad)


def main():
    rng = random.Random(20261219)
    check_model(rng)
    check_boundA(rng)
    check_boundB(rng)
    check_boundC(rng)
    check_boundD(rng)
    check_cpp()
    if FAIL:
        print("FAILURES: %d" % len(FAIL))
        for f_ in FAIL:
            print("  - " + f_)
        sys.exit(1)
    print("ALL CHECKS PASS")


if __name__ == "__main__":
    main()
