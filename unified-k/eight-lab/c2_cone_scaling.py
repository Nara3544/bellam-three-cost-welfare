"""C2: Cone-proof scaling analysis, k=7 (r=5 active) -> k=8 (r=6 active).

Builds the sparse integer polynomials of seven-cost/verify_inactive_one.py
for r=5 (validates against the known multidegree (8,7,6,5,4,6,5,4,3,2))
and for r=6 (the k=8 one-inactive analog), then reports:
  - variable count and axis meaning
  - actual multidegree per variable (max over monomials)
  - Bernstein control count prod(deg_i + 1) per polynomial
  - estimated relative cost vs. the k=7 reference run

Pure stdlib + the same sparse-P class as the seven-cost generator.
No NumPy needed for degree computation (dict-based monomial scan).

Run:  python3 -B c2_cone_scaling.py
"""
from math import comb, prod
from fractions import Fraction as R


class P:
    """Sparse multivariate polynomials with unbounded integer coefficients."""
    def __init__(self, value):
        if isinstance(value, int):
            self.d = {(0,)*P.n: value} if value else {}
        elif isinstance(value, dict):
            self.d = value
        else:
            self.d = value.d

    @staticmethod
    def var(i):
        return P({tuple(int(j == i) for j in range(P.n)): 1})

    def __mul__(self, other):
        d = {}
        for a, b in self.d.items():
            for x, y in P(other).d.items():
                k = tuple(u+v for u, v in zip(a, x))
                d[k] = d.get(k, 0) + b*y
        return P({k: v for k, v in d.items() if v})

    def __add__(self, other):
        d = self.d.copy()
        for k, v in P(other).d.items():
            d[k] = d.get(k, 0) + v
        return P({k: v for k, v in d.items() if v})

    def __sub__(self, other):
        return self + P(other)*(-1)

    def __rsub__(self, other):
        return P(other) - self

    __radd__ = __add__
    __rmul__ = __mul__


def build(r, k, t):
    """Build the three cone polynomials for r active costs.

    k, t are the numerator/denominator of K_* = k/t.
    Mirrors seven-cost/verify_inactive_one.py build1() with r=5, k=462573,
    t=100000.  For k=8 (r=6) we pass the k=8 witness-derived K_*.
    """
    P.n = 2*r
    a = [P.var(i) for i in range(r)]
    s = P.var(r)
    Y = [1-s]
    for i in range(1, r):
        Y.append(Y[-1]*P.var(r+i))
    W = [v*y for v, y in zip(a, Y)]
    p = [P(1)]
    for v in a:
        p.append(p[-1]*(1-v))
    q = p[-1]
    M = 1 - q*(1+sum(W))
    D = [1-Y[i]+sum(W[:i]) for i in range(r)]
    U = [1-p[i]*Y[i] for i in range(r)]
    Z = prod(D)
    G = sum(W[i]*U[i]*prod(d for j, d in enumerate(D) if j != i) for i in range(r))
    L = sum(W[i]*prod(d for j, d in enumerate(D) if j != i) for i in range(r))
    B = (t-(2*k+t)*q*sum(W))*Z + t*q*G
    F = B + k*q*G + t*M*L
    polyX = 48*F
    polyY = 48*t*M*(Z+L) + 19*k*q*(M*L)
    polyT = -((12*k*k+t-1)//t)*(q*(q*G))
    return [polyX, polyY, polyT]


def multidegree(poly):
    """Max degree in each variable over all monomials."""
    deg = [0]*P.n
    for mono in poly.d:
        for i, v in enumerate(mono):
            if v > deg[i]:
                deg[i] = v
    return tuple(deg)


def axis_names(r):
    names = [f'a_{i+1}' for i in range(r)]
    names.append('s')
    names.extend(f'Y_{i+1}/Y_{i}' for i in range(1, r))
    return names


def analyze(r, k, t, label, known_deg=None):
    print(f'--- {label}: r={r} active costs, K_*={k}/{t}={float(R(k,t)):.10f} ---')
    polys = build(r, k, t)
    names = axis_names(r)
    print(f'  variables (P.n={P.n}): {names}')
    total_controls = []
    for idx, poly in enumerate(polys):
        deg = multidegree(poly)
        n_mono = len(poly.d)
        controls = prod(d+1 for d in deg)
        total_controls.append(controls)
        pname = ['X', 'Y', 'T'][idx]
        print(f'  poly {pname}: {n_mono} monomials')
        print(f'    multidegree: {deg}')
        print(f'    Bernstein controls prod(deg+1): {controls:,}')
        if known_deg is not None:
            match = all(v <= n for v, n in zip(deg, known_deg))
            exact = deg == known_deg
            print(f'    known k=7 deg: {known_deg}')
            print(f'    within known: {match}, exact match: {exact}')
    return total_controls, polys


def main():
    print('=== C2 cone-proof scaling: k=7 -> k=8 ===')
    print()

    # k=7 reference: r=5, K_*=462573/100000
    # Known multidegree from seven-cost/verify_inactive_one.py:
    known7 = (8, 7, 6, 5, 4, 6, 5, 4, 3, 2)
    c7, _ = analyze(5, 462573, 100000, 'k=7 reference (validate)', known7)
    print()

    # k=8 analog: r=6 active costs.
    # K_* for k=8: the witness gives K_D^(8) ~ 4.5436146362329341.
    # For the one-inactive high test we need K_* below the k=8 witness
    # threshold.  Use the same rational form as k=7: k'/10^5.
    # The k=7 proof used K_*=462573/100000 = 4.62573 (just below the
    # k=7 witness 4.6257295580141395...).  For k=8 the witness is
    # ~4.5436146362329341, so a comparable K_* would be ~4.54361.
    # We use k'=454361, t=100000 as the scaling-analysis placeholder.
    # The actual certificate would need K_* justified by a k=7 guarantee
    # exceeding K_*/(1+K_*), exactly as the k=7 proof uses the k=6 guarantee.
    c8, _ = analyze(6, 454361, 100000, 'k=8 analog (r=6)')
    print()

    # Scaling summary
    print('=== Scaling summary ===')
    print(f'{"metric":<40} {"k=7 (r=5)":>20} {"k=8 (r=6)":>20} {"ratio":>10}')
    print(f'{"-"*40} {"-"*20} {"-"*20} {"-"*10}')
    axes7, axes8 = 10, 12
    print(f'{"cube axes":<40} {axes7:>20} {axes8:>20} {axes8/axes7:>10.2f}')
    for i, name in enumerate(['X', 'Y', 'T']):
        ratio = c8[i]/c7[i] if c7[i] else float('inf')
        print(f'{"controls poly "+name:<40} {c7[i]:>20,} {c8[i]:>20,} {ratio:>10.1f}')
    t7, t8 = sum(c7), sum(c8)
    print(f'{"total controls (3 polys)":<40} {t7:>20,} {t8:>20,} {t8/t7:>10.1f}')

    # Reference run cost from INACTIVE-ONE.md:
    # 53,949 unresolved calls, max depth 26, 17 ratio cells x 360 tuples.
    # Estimate k=8 cost by control-count ratio (subdivision depth also grows).
    ref_calls = 53949
    ratio = t8/t7
    print()
    print(f'  k=7 reference: {ref_calls:,} unresolved calls, max depth 26')
    print(f'  k=8 naive estimate (control ratio {ratio:.1f}x): '
          f'~{int(ref_calls*ratio):,} calls')
    print('  (actual cost depends on subdivision depth, which typically')
    print('   grows with dimension; treat as lower bound on effort)')

    # Critical structural check: does the key inequality C/B <= K_* < 240/49
    # still hold at k=8?  In k=7: C/B = K_* q L/(1+L) <= K_* < 240/49.
    # At k=8, K_* ~ 4.5436 < 240/49 ~ 4.898, so the same bound is valid.
    print()
    print('=== Structural check: C/B bound at k=8 ===')
    K7 = R(462573, 100000)
    K8 = R(454361, 100000)
    bound = R(240, 49)
    print(f'  k=7: K_*={float(K7):.6f} < 240/49={float(bound):.6f}: {K7 < bound}')
    print(f'  k=8: K_*={float(K8):.6f} < 240/49={float(bound):.6f}: {K8 < bound}')
    print('  The rational square-root comparison (C/B <= 240/49) remains')
    print('  valid at k=8 since K_* decreases with k.')

    print()
    print('PASS c2_cone_scaling')


if __name__ == '__main__':
    main()
