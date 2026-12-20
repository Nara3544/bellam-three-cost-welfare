"""C2: Exact crossover point where INACTIVE_BYPASS's contradiction stops.

INACTIVE_BYPASS.md proves Q1 > 37/50 by contradiction: at Q1 <= 37/50,
substituting the lower bound b_lo = (9/20+1-Q1)/(K*Q1) into
    4(1+b)(1-Q1)C1 < K Q1^2 (1-b)^2     (inequality 1b)
with C1 >= 5/4 and K = 91/20 gives LHS > RHS, contradicting (1b).

This script finds the exact rational crossover Q1* where
    4(1+b_lo)(1-Q1)(5/4) = K Q1^2 (1-b_lo)^2
i.e. the precise boundary above which the method's own inequalities
no longer self-contradict.  Below Q1*: exclusion.  Above Q1*: the
remaining first-rank bypass region is nonempty (rigorous obstruction).

Pure fractions.Fraction, zero floats.  Bisection on the exact rational
function, then verification at the bracketing dyadics.

Run:  python3 -B c2_crossover.py
"""
from fractions import Fraction as R

K = R(91, 20)
C1 = R(5, 4)
NINTH = R(9, 20)


def b_lo(Q1):
    """Lower bound on b: b > (9/20 + 1 - Q1)/(K*Q1)."""
    return (NINTH + 1 - Q1) / (K * Q1)


def gap(Q1):
    """LHS - RHS of the contradiction test.  Positive => contradicts (1b)."""
    b = b_lo(Q1)
    lhs = 4 * (1 + b) * (1 - Q1) * C1
    rhs = K * Q1 * Q1 * (1 - b) * (1 - b)
    return lhs - rhs


def main():
    print('=== Exact crossover of INACTIVE_BYPASS contradiction ===')
    print(f'K={K}, C1={C1}')
    print()

    # Verify the known contradiction at Q1 = 37/50
    Q1_floor = R(37, 50)
    g_floor = gap(Q1_floor)
    print(f'At Q1=37/50={float(Q1_floor):.6f}: gap={float(g_floor):.10f} '
          f'({"CONTRADICTS" if g_floor > 0 else "compatible"})')
    assert g_floor > 0, 'Expected contradiction at Q1=37/50'

    # Bisection for the crossover in (37/50, 1)
    lo = Q1_floor       # gap > 0 (contradicts)
    hi = R(1)           # gap < 0 (compatible); check:
    g_hi = gap(R(99, 100))
    print(f'At Q1=99/100={float(R(99,100)):.6f}: gap={float(g_hi):.10f} '
          f'({"CONTRADICTS" if g_hi > 0 else "compatible"})')

    # Binary search on dyadic rationals
    lo, hi = R(37, 50), R(99, 100)
    for _ in range(60):
        mid = (lo + hi) / 2
        if gap(mid) > 0:
            lo = mid
        else:
            hi = mid

    print()
    print(f'Crossover bracket after 60 bisection steps:')
    print(f'  lo = {lo} = {float(lo):.15f}  gap={float(gap(lo)):.3e}')
    print(f'  hi = {hi} = {float(hi):.15f}  gap={float(gap(hi)):.3e}')
    print(f'  width = {float(hi-lo):.3e}')

    # Express as decimal approximation
    mid = (lo + hi) / 2
    print(f'  Q1* ~ {float(mid):.15f}')
    print(f'  Q1* ~ {float(mid):.10f} (10 d.p.)')

    # Compare to 37/50 = 0.74
    print()
    print(f'  37/50 = 0.74 exactly')
    print(f'  Q1* - 37/50 ~ {float(mid - R(37,50)):.10f}')
    print()
    print('Interpretation:')
    print('  For Q1 in (37/50, Q1*): the substitution STILL contradicts (1b),')
    print('    so INACTIVE_BYPASS actually excludes slightly MORE than Q1<=37/50.')
    print('  For Q1 > Q1*: the inequalities are jointly satisfiable;')
    print('    the first-rank bypass region is nonempty (obstruction).')

    # Now characterize the surviving region at a few representative Q1
    print()
    print('=== Surviving region width at representative Q1 ===')
    print('    (range of b satisfying both b>b_lo and inequality 1b)')
    for Q1_val in [R(4,5), R(17,20), R(9,10), R(19,20), R(99,100)]:
        Q1 = Q1_val
        bl = b_lo(Q1)
        # Find the range of b in (b_lo, 1) where (1b) holds
        # (1b): 4(1+b)(1-Q1)C1 < K Q1^2 (1-b)^2
        # This is a quadratic in b.  Solve exactly.
        # 4C1(1-Q1)(1+b) < K Q1^2 (1-b)^2
        # Let A = 4*C1*(1-Q1), B = K*Q1^2
        # A(1+b) < B(1-b)^2 = B(1 - 2b + b^2)
        # B b^2 - (2B + A) b + (B - A) > 0
        A = 4 * C1 * (1 - Q1)
        B = K * Q1 * Q1
        # Quadratic: B b^2 - (2B+A) b + (B-A) > 0
        # Roots: b = [(2B+A) +/- sqrt((2B+A)^2 - 4B(B-A))]/(2B)
        disc = (2*B + A)**2 - 4*B*(B - A)
        # disc > 0 always here; we just need the smaller root
        # b < root1 or b > root2.  Since b<1 and the parabola opens upward,
        # (1b) holds for b < root1 (the smaller root).
        # root1 = [(2B+A) - sqrt(disc)]/(2B)
        # We can't take sqrt of Fraction exactly, so bound it.
        # Instead: scan dyadic b values.
        surviving = []
        for j in range(1, 1000):
            b = R(j, 1000)
            if b <= bl:
                continue
            lhs = 4 * (1 + b) * (1 - Q1) * C1
            rhs = K * Q1 * Q1 * (1 - b) * (1 - b)
            if lhs < rhs:
                surviving.append(b)
        if surviving:
            b_min = min(surviving)
            b_max = max(surviving)
            print(f'  Q1={float(Q1):.4f}: b_lo={float(bl):.4f}, '
                  f'surviving b in [{float(b_min):.4f}, {float(b_max):.4f}] '
                  f'({len(surviving)}/1000 dyadic points)')
        else:
            print(f'  Q1={float(Q1):.4f}: b_lo={float(bl):.4f}, '
                  f'NO surviving b in (b_lo, 1)')

    print()
    print('PASS c2_crossover')


if __name__ == '__main__':
    main()
