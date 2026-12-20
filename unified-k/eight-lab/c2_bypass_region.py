"""C2: Exact rational test of the INACTIVE_BYPASS remaining region at k>=8.

Question: after INACTIVE_BYPASS.md proves
    (1a) Q1 > 37/50
    (1b) 4(1+b)u C1 < K Q1^2 (1-b)^2      where u = 1-Q1
together with the supporting bounds
    C1 >= C > 5/4,
    K Q b > 9/20 + 1 - Q                  (lower bound on b)
    Q <= Q1,  K <= kappa = 91/20,  0 < b < 1,
do these necessary conditions jointly exclude every first-rank bypass,
or does a nonempty region survive?

Method: pure fractions.Fraction, zero floats.  We scan a dyadic grid
over (Q1, b) with Q = Q1 (the tightest case l=1, F=F1) and also
Q < Q1, taking C1 at its minimum 5/4 and K at its maximum 91/20
(both most favourable to satisfying (1b): small LHS, large RHS).
For each grid point we check the *strongest* form of the lower bound
on b, namely b > (9/20 + 1 - Q)/(K Q), and test whether (1b) can hold.

If any grid point satisfies all constraints, the inequalities derived
in INACTIVE_BYPASS do NOT self-contradict on Q1 > 37/50: the fixed-R
stationarity method has a rigorous obstruction (a nonempty surviving
region), not an exclusion.  If no grid point survives, we have a
candidate new exclusion (subject to grid refinement).

Run:  python3 -B c2_bypass_region.py
"""
from fractions import Fraction as R

KAPPA = R(91, 20)          # K <= 91/20  (wave3 convention)
C1_MIN = R(5, 4)           # C1 >= C > 5/4
Q1_FLOOR = R(37, 50)       # proved: Q1 > 37/50
NINTH = R(9, 20)           # KQb > 9/20 + 1 - Q


def lower_bound_b(Q, K):
    """Strict lower bound on b from KQb > 9/20 + 1 - Q."""
    return (NINTH + 1 - Q) / (K * Q)


def ineq_1b_holds(Q1, b, C1, K):
    """Test 4(1+b)u C1 < K Q1^2 (1-b)^2 with u = 1-Q1."""
    u = 1 - Q1
    lhs = 4 * (1 + b) * u * C1
    rhs = K * Q1 * Q1 * (1 - b) * (1 - b)
    return lhs < rhs, lhs, rhs


def scan():
    """Dyadic scan over (Q1, b).  Returns list of surviving points."""
    survivors = []
    # Q1 in (37/50, 1): scan dyadic rationals
    # b in (0,1): scan dyadic rationals
    for i in range(1, 257):
        Q1 = Q1_FLOOR + (1 - Q1_FLOOR) * R(i, 256)
        if Q1 >= 1:
            continue
        for j in range(1, 256):
            b = R(j, 256)
            # Try both Q = Q1 (tightest, l=1) and Q at lower dyadic values
            for Q in {Q1, Q1 * R(1, 2), Q1 * R(3, 4), R(16, 25)}:
                if Q > Q1 or Q <= 0:
                    continue
                for K in {KAPPA, R(9, 2), R(4)}:
                    if K > KAPPA:
                        continue
                    b_lo = lower_bound_b(Q, K)
                    if b <= b_lo:
                        continue  # violates the lower bound on b
                    if b >= 1:
                        continue
                    ok, lhs, rhs = ineq_1b_holds(Q1, b, C1_MIN, K)
                    if ok:
                        survivors.append({
                            'Q1': Q1, 'Q': Q, 'b': b, 'K': K,
                            'b_lo': b_lo, 'lhs': lhs, 'rhs': rhs,
                            'margin': rhs - lhs,
                        })
    return survivors


def boundary_analysis():
    """Analyze the boundary Q1 -> 37/50+ : does the contradiction persist?"""
    print('=== Boundary analysis at Q1 = 37/50 + epsilon ===')
    K = KAPPA
    for eps_den in [10, 100, 1000, 10000]:
        Q1 = Q1_FLOOR + R(1, eps_den)
        Q = Q1  # tightest case
        b_lo = lower_bound_b(Q, K)
        # At b just above b_lo, test (1b) with C1 at minimum
        b = b_lo + R(1, 10**6)
        ok, lhs, rhs = ineq_1b_holds(Q1, b, C1_MIN, K)
        print(f'  Q1=37/50+1/{eps_den:<6} b_lo={float(b_lo):.6f}  '
              f'(1b) holds at b=b_lo+1e-6: {ok}  '
              f'lhs={float(lhs):.6f} rhs={float(rhs):.6f}')


def monotonicity_check():
    """Check whether the contradiction at Q1=37/50 extends upward.

    INACTIVE_BYPASS proves the contradiction at Q1 <= 37/50 by
    substituting Q1 into the lower bound on b and testing the rational
    inequality.  We check whether the same substitution at Q1 > 37/50
    still yields a contradiction, i.e. whether
        4(1+b_lo)(1-Q1)(5/4) > K Q1^2 (1-b_lo)^2
    continues to hold (which would extend the exclusion) or fails
    (which means the method's contradiction is local to Q1 <= 37/50).
    """
    print()
    print('=== Does the Q1<=37/50 contradiction extend to Q1>37/50? ===')
    print('    Test: 4(1+b_lo)(1-Q1)(5/4) > K Q1^2 (1-b_lo)^2')
    print('    where b_lo = (9/20+1-Q1)/(K Q1), K=91/20, Q=Q1')
    K = KAPPA
    for i in range(0, 21):
        Q1 = Q1_FLOOR + (1 - Q1_FLOOR) * R(i, 20)
        if Q1 >= 1:
            break
        b_lo = lower_bound_b(Q1, K)
        lhs = 4 * (1 + b_lo) * (1 - Q1) * C1_MIN
        rhs = K * Q1 * Q1 * (1 - b_lo) * (1 - b_lo)
        contradicts = lhs > rhs  # would contradict (1b)
        status = 'CONTRADICTS (1b)' if contradicts else 'compatible with (1b)'
        print(f'  Q1={float(Q1):.4f}  b_lo={float(b_lo):.4f}  '
              f'lhs={float(lhs):.6f}  rhs={float(rhs):.6f}  -> {status}')


def main():
    print('C2 bypass region test: INACTIVE_BYPASS necessary conditions')
    print(f'KAPPA={KAPPA}, C1_MIN={C1_MIN}, Q1_FLOOR={Q1_FLOOR}')
    print()

    boundary_analysis()
    monotonicity_check()

    print()
    print('=== Dyadic grid scan for surviving points ===')
    survivors = scan()
    if survivors:
        print(f'  {len(survivors)} surviving grid points found.')
        print('  The INACTIVE_BYPASS inequalities do NOT self-contradict')
        print('  on Q1 > 37/50: rigorous obstruction for this method.')
        # Show the "best" survivors (largest margin)
        survivors.sort(key=lambda s: -s['margin'])
        print('  Top 5 by margin (rhs - lhs):')
        for s in survivors[:5]:
            print(f'    Q1={float(s["Q1"]):.4f} Q={float(s["Q"]):.4f} '
                  f'b={float(s["b"]):.4f} K={float(s["K"]):.4f} '
                  f'margin={float(s["margin"]):.6f}')
    else:
        print('  No surviving grid points: candidate new exclusion')
        print('  (subject to grid refinement and edge cases).')

    print()
    print('PASS c2_bypass_region')


if __name__ == '__main__':
    main()
