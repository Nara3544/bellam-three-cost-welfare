# The final transverse derivative is strictly positive

At any minimizing diagonal with k≥8 and K=K_D^(k), the ordered
derivative ∂S_raw/∂R_{m−1} is strictly positive, m=k−1.
This uses UNIFORM.md. In particular a negative transverse derivative
there, if any, must occur at an earlier switch.

Write b=a_m, P=P_{m−1}, q=P(1−b), A=Σaᵢ, x=1−s, r=s/x,
D=r+A−b, N=n_raw(U_m), and H for total nonroot tree weight.
By (5)–(7) of ../../prover/PROJECTION_AND_VARIATION.md the sign is
that of J_m=N+H−Px n_raw'(U_m+), using the segment to the right.
At the right edge of the tested domain use the right derivative
formula at U_m=c_{m−1}. The entering term has zero gap, and all
other child slopes are nonnegative by UNIFORM.md. The proof of
(14) therefore also gives Px D n_raw'(U_m+) ≤ K−P N.
Hence

    D J_m ≥ (D+P)N + D H − K ≥ (1+r)N + D H − K,

since P≥1−(A−b). The following two lower bounds hold simultaneously:

    N ≥ (1+r)/(q A),      N = (1+H)(1+r)/(q(1−b)) − H.

The first follows from 1=S_raw=qx Σ aᵢ n(Uᵢ) and monotonicity.
For the second vary b on the diagonal at fixed K,x and earlier
hazards. Every nonroot value, normalized denominator E/q, and
normalized transition numerator below the root is independent of b.
The only dependence in the child scores is via d=1/q−1−xA.
Differentiating S_raw at fixed root coefficients with respect to
d gives −qH by unfolding the recursion: each nonroot node contributes
minus its incoming weight times q. Since q'=−q/(1−b) and
d'=1/[q(1−b)]−x, stationarity of S_raw=1−B+KL gives

    0 = −1/(1−b) + qx N − qH d'.

Finally H≥Σ aᵢ/(r+Σ_{j<i}aⱼ)≥log(1+A/r) by the root children and
the left rectangle sum. Both lower estimates for N are nondecreasing
in H. Also 1/q≥exp(A−b)/(1−b)≥exp(A), and activation implies
(1+r)(1/q−1)−A≤Kr. Thus A<9/5 by UNIFORM.md, and r≥1 is
immediate from (1+r)N≥(1+r)² exp(A)/A≥4e>K.

Run python3 -B verify_last.py for the remaining box A∈[0,9/5],
b,r∈[0,1]. In each closed box inv bounds 1/q below using the
degree-six exponential series at nonnegative arguments. For A≥a
and b≥b_lo the minimum of exp(A−b)/(1−b) subject to b≤A is at
b=b_lo,A=max(a,b_lo), by monotonicity on each feasible slice.
The H bound truncates 2 atanh(A/(A+2r)) after the positive degree-23
term using the lower A and upper r. The activation rejection uses
lower bounds on its left side and an upper bound on the right.
The remaining test bounds (1+r)N+D H strictly above 91/20.
No unresolved boxes are accepted. This argument only controls the
last switch, not a sum over multiple switches.
