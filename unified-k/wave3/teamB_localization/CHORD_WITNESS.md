# Linear work for a finite diagonal upper witness

In DIAGONAL_TELESCOPING notation let U_i=1−xP_{i−1},
U_{m+1}=c_m. Use h=(1−v)/x. On [U_i,U_{i+1}] write
D=E(v)/q. Seek a continuous piecewise affine lower score
with values l_i at U_i and r_i=l_{i+1} at U_{i+1},
all r_i≥l_i≥0. It suffices to check the recursion at the
endpoints. This does not assume monotonicity of the raw score.

Indeed for j<i the child t_j(v) lies in segment j at
fraction h/P_j from its left endpoint. With previous chords
as lower bounds the numerator of the raw recursion is at least

    KD−d+x Σ_{j<i} a_j(1−h/P_j)[l_j+(r_j−l_j)h/P_j].

This expression is concave in v. Subtracting D times the
proposed chord preserves concavity since D and the chord
are affine nondecreasing. At a common endpoint the extra
term vanishes. Thus induction starts with l_1≤K−d/s
and only the right endpoint needs testing on each segment.
The sum at h=P_i is U+P_i(V−P_i W), using running sums of

    a_j l_j,    a_j(r_j−2l_j)/P_j,    a_j(r_j−l_j)/P_j².

At the root the lower score is qx Σ a_i l_i. A value above
one implies K_D^(m+1)<K by the positive coefficient in
DIAGONAL_TELESCOPING, hence the same odds upper bound holds
for the true guarantee by the staircase construction.

## Exact witness

Run python3 -B verify_chord.py. The rounded P_i are themselves
the chosen rational parameters, with actual a_i=1−P_i/P_{i−1}.
At denominator 10^16 the program rounds U,V,score and the
hazard sum down and W up. The latter sum of hazards rounded
down gives an upper d and lower D. Adding m/10^16 to that
sum gives an upper D for division. The resulting right value
is checked nonnegative and nondecreasing, so the division
uses a nonnegative numerator. Only a bounded number of
fixed-precision rational operations is needed per segment.
The 17-cost regression additionally evaluates the uncompressed
sum at both ends and the midpoint of every segment.

The 6001-cost root exceeds one by at least 842286/10^12
at K=g/(1−g)+.0006 with g=.8015037351341863<Γ by FAMILY.
Thus BANDED_STARTUP applies for all k≥6001 by monotonicity,
without needing its buyer rounding step.
