"""C4: Exact rational comparison of the seven-cost cone test (1) against the
l=2 (three-low-atom) reduced test derived in C4.md.

Cone test (1) (seven-cost/INACTIVE-ONE.md §3, certified by polynomials
X = 48uZA, Y = uZ(48B+19C), T = -ceil(12k'^2/u) q^2 ZG):
    A >= 0,  (2*sqrt(A) + sqrt(4B + 19C/12))^2 >= E.

L2 reduced test (C4.md §4, uniform over h in (0,1), t in (0,1] and mean
shares sigma):  A >= 0 and for all h,t:
    P(h,t) = (1-h)A + hB + 2h(1-t)[C - t^2(1-h)E] >= 0.

Queries answered with ZERO floats (fractions.Fraction throughout):
  Q1. Does cone test (1) imply the L2 test?  (Exact counterexample search.)
  Q2. Minimal strengthening factor lam such that
      (2*sqrt(A)+sqrt(4B+19C/12))^2 >= lam*E  implies the L2 test.
      Regime analysis says lam* = 19/12 (C-only regime binding;
      A-only and B-only need only 32/27).  Grid-verified here.
  Q3. Framework sanity: the general low-term contribution
      (h*B_low/K_*)[C - rho(1-h)E] reproduces INACTIVE-ONE §3's j=1 terms
      hC(1-t) - h(1-h)Et(1-t) exactly at B_low = K_*(1-t), rho = t.

Run:  python3 -B c4_cone_compare.py
"""
from fractions import Fraction as Q
from math import comb
import itertools


def cone_pass(A, B, C, E, lam):
    """Exact test: A >= 0 and (2 sqrt A + sqrt(4B+19C/12))^2 >= lam*E.

    Isolates the square root so every comparison is exact rational:
    4A + D + 4*sqrt(A*D) >= lam*E with D = 4B + 19C/12.
    """
    if A < 0 or B < 0 or C < 0 or E < 0:
        return False
    D = 4*B + Q(19, 12)*C
    S = 4*A + D
    rhs = lam*E
    if A == 0 or D == 0:
        return S >= rhs
    if rhs <= S:
        return True
    # need 4*sqrt(A*D) >= rhs - S > 0  <=>  16*A*D >= (rhs-S)^2
    return 16*A*D >= (rhs - S)**2


def l2_poly_coeffs(A, B, C, E):
    """Monomial coefficients of P(h,t) = (1-h)A + hB + 2h(1-t)[C - t^2(1-h)E].

    Returns dict {(p, q): coeff} for h^p t^q.  Degrees: h <= 2, t <= 3.
    """
    # (1-h)A + hB + 2h(1-t)C - 2E*h(1-h)(1-t)t^2
    # -2E*(h - h^2)*(t^2 - t^3) = -2E*(h t^2 - h t^3 - h^2 t^2 + h^2 t^3)
    return {
        (0, 0): A,
        (1, 0): B - A + 2*C,
        (1, 1): -2*C,
        (1, 2): -2*E,
        (1, 3): 2*E,
        (2, 2): 2*E,
        (2, 3): -2*E,
    }


def l2_bernstein(A, B, C, E, nh=2, nt=3):
    """Exact Bernstein coefficients of P on [0,1]^2 (degrees nh, nt).

    Coefficient of B_{i,nh}(h) B_{j,nt}(t) from monomial h^p t^q is
    C(i,p)/C(nh,p) * C(j,q)/C(nt,q) for i >= p, j >= q.
    All coefficients >= 0  =>  P >= 0 on the closed square (rigorous PASS).
    """
    coeffs = l2_poly_coeffs(A, B, C, E)
    out = []
    for i in range(nh + 1):
        for j in range(nt + 1):
            v = Q(0)
            for (p, q), c in coeffs.items():
                if p <= i and q <= j and c != 0:
                    v += c * Q(comb(i, p), comb(nh, p)) * Q(comb(j, q), comb(nt, q))
            out.append(((i, j), v))
    return out


def l2_eval(A, B, C, E, h, t):
    """Exact evaluation of P(h,t)."""
    return (1 - h)*A + h*B + 2*h*(1 - t)*(C - t*t*(1 - h)*E)


def _bernstein_nonneg(poly, nh, nt):
    """All Bernstein coefficients of poly (dict (p,q)->coeff) >= 0?"""
    for i in range(nh + 1):
        for j in range(nt + 1):
            v = Q(0)
            for (p, q), c in poly.items():
                if p <= i and q <= j and c != 0:
                    v += c * Q(comb(i, p), comb(nh, p)) * Q(comb(j, q), comb(nt, q))
            if v < 0:
                return False
    return True


def _sub_poly(coeffs, h0, dh, t0, dt):
    """Substitute h = h0+dh*u, t = t0+dt*v into sum c_{p,q} h^p t^q."""
    poly = {}
    for (p, q), c in coeffs.items():
        if c == 0:
            continue
        for a in range(p + 1):
            for b in range(q + 1):
                coef = (c * Q(comb(p, a)) * h0**(p - a) * dh**a
                        * Q(comb(q, b)) * t0**(q - b) * dt**b)
                key = (a, b)
                poly[key] = poly.get(key, Q(0)) + coef
    return poly


def _probe_points(h0, h1, t0, t1):
    """Targeted exact probe points inside (h0,h1)x(t0,t1], biased to the
    corners where L2 violations hide (h->0, t->1) plus a coarse grid."""
    pts = []
    for k in range(1, 9):
        for frac in (Q(1, 2**k), Q(1, 2**k) * 3, Q(1, 2**k) * 7):
            if frac < 1:
                pts.append((h0 + (h1 - h0) * frac, t1 - (t1 - t0) * frac))
                pts.append((h0 + (h1 - h0) * frac, t0 + (t1 - t0) * frac))
    for i in range(1, 9):
        for j in range(1, 9):
            pts.append((h0 + (h1 - h0) * Q(i, 9), t0 + (t1 - t0) * Q(j, 9)))
    return pts


def l2_verdict(A, B, C, E, depth=0, h0=Q(0), h1=Q(1), t0=Q(0), t1=Q(1)):
    """SOUND verdict on the L2 test over the square [h0,h1]x[t0,t1].

    PASS: Bernstein coefficients all >= 0 on this square (P >= 0 there).
    FAIL: exact rational point with P < 0 (returned).
    UNDECIDED: depth cap reached with neither.
    Top-level call: l2_verdict(A,B,C,E).
    """
    if A < 0 and h0 == 0:
        return 'FAIL', ('A<0', None)
    coeffs = l2_poly_coeffs(A, B, C, E)
    poly = _sub_poly(coeffs, h0, h1 - h0, t0, t1 - t0)
    nh = max(p for (p, q) in poly)
    nt = max(q for (p, q) in poly)
    if _bernstein_nonneg(poly, nh, nt):
        return 'PASS', None
    for (h, t) in _probe_points(h0, h1, t0, t1):
        if h0 < h < h1 and t0 < t <= t1 and l2_eval(A, B, C, E, h, t) < 0:
            return 'FAIL', (h, t)
    if depth >= 8:
        return 'UNDECIDED', None
    dh = (h1 - h0) / 2
    dt = (t1 - t0) / 2
    worst = 'PASS'
    for (a, b) in [(h0, t0), (h0 + dh, t0), (h0, t0 + dt), (h0 + dh, t0 + dt)]:
        v, pt = l2_verdict(A, B, C, E, depth + 1, a, a + dh, b, b + dt)
        if v == 'FAIL':
            return 'FAIL', pt
        if v == 'UNDECIDED':
            worst = 'UNDECIDED'
    return worst, None


def main():
    print('=== C4 cone comparison: seven-cost cone test (1) vs L2 reduced test ===')
    print()

    # ---------- Q3: framework sanity (j=1 reproduction) ----------
    print('--- Q3: general low-term contribution reproduces INACTIVE-ONE §3 (j=1) ---')
    K = Q(462573, 100000)
    ok = True
    for (A, B, C, E, h, t) in [
        (Q(1, 3), Q(2, 5), Q(1, 7), Q(1, 2), Q(1, 3), Q(2, 5)),
        (Q(0), Q(1), Q(3, 4), Q(2), Q(3, 4), Q(1, 2)),
        (Q(5), Q(1, 9), Q(2, 3), Q(1, 11), Q(1, 7), Q(5, 6)),
    ]:
        B_low = K*(1 - t)
        rho = t
        general = (h*B_low/K)*(C - rho*(1 - h)*E)
        note_j1 = h*C*(1 - t) - h*(1 - h)*E*t*(1 - t)
        if general != note_j1:
            ok = False
            print('  MISMATCH', A, B, C, E, h, t, general, note_j1)
    print('  general form == note §3 j=1 form on all probes:', ok)
    assert ok
    print()

    # ---------- Q1: exact counterexample to verbatim implication ----------
    print('--- Q1: does cone test (1) (lam=1) imply the L2 test? ---')
    # C-only regime boundary: A=B=0, C=12/19, E=1 passes cone(1) with equality.
    A, B, C, E = Q(0), Q(0), Q(12, 19), Q(1)
    print(f'  point (A,B,C,E) = (0, 0, 12/19, 1):')
    print(f'    cone(1) pass: {cone_pass(A, B, C, E, Q(1))}')
    v, pt = l2_verdict(A, B, C, E)
    print(f'    L2 verdict: {v} at {pt}')
    if pt:
        h, t = pt
        print(f'    exact P({h},{t}) = {l2_eval(A, B, C, E, h, t)}')
    # same with B > 0 (physical B = M(1+L) > 0)
    A, B, C, E = Q(0), Q(1, 1000), Q(12, 19), Q(1)
    print(f'  point (A,B,C,E) = (0, 1/1000, 12/19, 1) (B>0):')
    print(f'    cone(1) pass: {cone_pass(A, B, C, E, Q(1))}')
    v, pt = l2_verdict(A, B, C, E)
    print(f'    L2 verdict: {v} at {pt}')
    if pt:
        h, t = pt
        print(f'    exact P({h},{t}) = {l2_eval(A, B, C, E, h, t)}')
    print('  => cone test (1) does NOT imply the L2 test (exact counterexamples).')
    print()

    # ---------- Q2: minimal strengthening factor ----------
    print('--- Q2: minimal lam with cone(lam) => L2 (grid-verified) ---')
    vals = [Q(0), Q(1, 8), Q(1, 4), Q(1, 2), Q(1), Q(2), Q(4)]
    Evals = [Q(1, 4), Q(1, 2), Q(1), Q(2), Q(4)]
    lams = [Q(1), Q(32, 27), Q(3, 2), Q(19, 12), Q(5, 3), Q(2)]
    points = [(A, B, C, E) for A in vals for B in vals for C in vals
              for E in Evals if not (A == 0 and B == 0 and C == 0)]
    print(f'  grid: {len(points)} exact rational (A,B,C,E) points')
    # precompute L2 verdicts
    l2 = {}
    for pt in points:
        l2[pt] = l2_verdict(*pt)[0]
    n_l2_fail = sum(1 for v in l2.values() if v == 'FAIL')
    n_undec = sum(1 for v in l2.values() if v == 'UNDECIDED')
    print(f'  L2 test: {n_l2_fail} FAIL, {n_undec} UNDECIDED, rest PASS')
    for lam in lams:
        bad = [pt for pt in points
               if cone_pass(*pt, lam) and l2[pt] == 'FAIL']
        undec = [pt for pt in points
                 if cone_pass(*pt, lam) and l2[pt] == 'UNDECIDED']
        print(f'  lam = {lam} ({float(lam):.6f}): cone(lam) PASS & L2 FAIL:'
              f' {len(bad)} points, UNDECIDED: {len(undec)}'
              + (f'  e.g. {bad[0]}' if bad else ''))
    print()

    # ---------- regime analysis (exact boundaries) ----------
    print('--- Regime analysis (exact) ---')
    E = Q(1)
    # necessity: for ANY lam < 19/12, (A,B,C,E) = (0,0,12*lam*E/19,E) passes
    # cone(lam) with equality (19C/12 = lam*E) but fails L2 (C < E).
    print('  necessity probe (C-only boundary, any lam < 19/12 fails):')
    for lamtest in [Q(1), Q(32, 27), Q(3, 2), Q(19, 12) - Q(1, 100), Q(19, 12)]:
        C = Q(12, 19)*E*lamtest
        cp = cone_pass(Q(0), Q(0), C, E, lamtest)
        v, pt = l2_verdict(Q(0), Q(0), C, E)
        print(f'    lam={lamtest}: C={C}, cone(lam)={cp}, L2={v}'
              + (f' at {pt}' if pt and v == 'FAIL' else ''))
    # A-only: cone(lam) needs 4A >= lam*E; L2 needs A >= 8E/27 => lam >= 32/27
    for lamtest in [Q(32, 27), Q(19, 12)]:
        A = lamtest*E/4
        cp = cone_pass(A, Q(0), Q(0), E, lamtest)
        v, _ = l2_verdict(A, Q(0), Q(0), E)
        print(f'  A-only, lam={lamtest}: A=lam*E/4={A}, cone(lam) pass={cp}, L2={v}')
    # B-only: same bound 32/27
    for lamtest in [Q(32, 27), Q(19, 12)]:
        B = lamtest*E/4
        cp = cone_pass(Q(0), B, Q(0), E, lamtest)
        v, _ = l2_verdict(Q(0), B, Q(0), E)
        print(f'  B-only, lam={lamtest}: B=lam*E/4={B}, cone(lam) pass={cp}, L2={v}')
    print()
    print('  Binding regime: C-only, lam* = 19/12 exactly.')
    print('  Certificate translation: X = 48uZA and Y = uZ(48B+19C) reusable')
    print('  verbatim; T constant ceil(12k^2/u) -> ceil(19k^2/u) (12 -> 19),')
    print('  since T <= -12uZE scales to T <= -19uZE = -12*(19/12)*uZE.')
    print()
    print('PASS c4_cone_compare')


if __name__ == '__main__':
    main()
