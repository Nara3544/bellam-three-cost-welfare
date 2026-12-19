# Finite gain using the third elementary symmetric sum

In SHARED_RECORD, consider N≥3 hazards with sum S. Number them
from 1 in this note. Write p_i for their sum before i and J_i
for the sum of pair products before i. FIRST_GLOBAL bounds G by

    S + Σ a_i J_i/(R+p_i).

Indeed the full ratio has numerator p_i(1−y_i)+J_i, so the
linear part after multiplication by y_i is at most 1−y_i.
This argument allows holes and uses no strict record.

Let U=Σ a_i J_i/p_i (zero for empty prefixes), V=Σ a_i J_i.
The latter is the third elementary symmetric sum, so
V≤D_N S³ with D_N=binom(N,3)/N³ by Maclaurin's inequality.
For U use c₂=0 and the recurrence

    h_n=(n−2)/(2(n−1)),   c_n=h_n²/[4(h_n−c_{n−1})].

Then U≤c_N S². Indeed for the last prefix sum p, Cauchy gives
J_N≤h_N p², so induction bounds U by c_{N−1}p²+h_N(S−p)p.
Maximizing this quadratic gives the recurrence. Its denominators
are positive since c_n≤h_n/2 by induction and h_n increases.

By concavity of x/(R+x), with weights a_i J_i/p_i,

    G ≤ S + UV/(RU+V)
      ≤ L + c_N D_N L³/(R c_N+D_N L).

Both partial derivatives of the fraction are nonnegative. At N=6
we can take c_N≤148/1000 and D_N=20/216. The intermediate exact
values of c are 1/16, 4/39, 351/2720 for n=3,4,5 respectively.

## Weight correction when the first positive bid shares the maximum

Return to original rank numbering. By STRICT_RECORD some later
bid ties rank one. At the high buyer the cutoff for missing rank
two is exactly c: at c the adverse bid is c, and at any higher
reserve below c₂ the acceptance F₁ cannot match the tied later
profit. Since the envelope rises strictly up to c, the first
suffix child is selected at c. Its denominator is exactly R.

Use SHARED_RECORD's shift s and M=R+s. In the first rectangle
we obtain z₂/R instead of z₂ f(R), gaining z₂ s²/(RM²).
We also need no penalty for this rectangle. Using S−a instead
of L−a for the total penalty before excluding rank two, the
improvement times M² is at least

    L−S + (a₂−z₂) + z₂ s²/R ≥ L−S + λ a₂

for any 0≤λ≤min(1,s²/R). On the central interval N=6,
exp(−t/N)≥1−t/N>9/10. Strong convexity of −log(1−x)
(second derivative ≥1) yields

    t ≥ −N log(1−S/N) + Σ(a_i−S/N)²/2.

The derivative of −N log(1−x/N) up to N(1−exp(−t/N))
is at most 10/9. Therefore L−S≥(9/20)N/(N−1)(a₂−S/N)²
by Cauchy on the remaining N−1 deviations. Completing the
square gives a guaranteed improvement of at least

    [λ a/N − 5λ²(N−1)/(9N)]/M².

The checker chooses λ=min(1,s²/R,a_lower/(N−1)). Its other
changes are c₆=544/3685 and κ=568/125, valid by the k=8
rational witness upper odds 45436146362329342/10^16 in
UNIFORM_REVIEW. Only the central interval [45/128,13/32]
is tested here. SHARED_RECORD covers its complement.

Run clang++ -std=c++17 -O3 -ffp-contract=off verify_tied.cpp
-o /tmp/tiednew && /tmp/tiednew. The analytic inequalities above
are independent of whether the central subdivision succeeds.
Run python3 -B verify_witnesses_k8_9_10.py from unified-k/breaker
for the rational odds enclosure (134 reserve probes at k=8).

## Clarifications after independent review

The cutoff argument is also the first suffix-record block in
TERMINAL_GLOBAL. At c=c₁ the only positive contribution to
E(c) is qc, so E(c)/(qx)=c/x=R. The bound a_lower/(N−1)
on the chosen λ is optional. It limits the trial value near
the vertex of the quadratic, and the other two caps alone
ensure feasibility. The numerical specialization here uses N=6.

The original verify_tied.cpp run hit the width guard. The
central interval is covered by the stronger WEIGHTED_PENALTY
argument and verify_weighted.cpp (PASS 162769109). The review
of this note concerns the earlier bounds only.
