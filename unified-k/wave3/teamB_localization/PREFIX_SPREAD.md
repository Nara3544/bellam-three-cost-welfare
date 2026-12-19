# A distributional bound on inactive child scores

Use THREE_LIVE notation with any number of live ranks. Draw X,Y
independently from the positive inactive costs with probabilities
f_i/(F−q). Put u=(1−Q)/Q, r=h/b, D=b/c−1. Then

    N₀ ≤ K [1−r + D (u−r)₊²/(4u)].

Indeed THREE_LIVE's pointwise bound at X gives after averaging

    N₀/K ≤ 1−h E[1/X] + u E[(1−Y/X)₊].

With V=b/X−1 and W=b/Y−1 the last integrand is
(W−V)₊/(1+W) ≤ (W−V)₊. Write S(t)=Pr(V>t).
The expectation of this upper bound is ∫ S(t)(1−S(t)) dt
on [0,D], by independence. Since E[V]=∫ S, the improvement
over 1−r is at most the integral of (u−r)S−uS², bounded
by completing the square. This includes all atoms and ties.
The bracket increases in u and D and decreases in r.

## Arbitrary live count

In THREE_LIVE replace 3 by n≥2, p by 1−exp(−t/n), a by np,
and 1/16 in the G bound by B_n defined by

    B₂=0, d_n=(n−2)/(2(n−1)), B_n=d_n²/[4(d_n−B_{n−1})].

Indeed the required correction before multiplying by a/(R+a)
is Σ α_i J_i/P_i, where P_i is preceding hazard sum and
J_i the sum of preceding pair products (zero for i≤2).
The numerator identity is LAST-SPLIT §2 as in THREE_GAIN.
The full ratio is at most one for P≤1.1 by J≤P²/2.
Writing x for the fraction of total hazard preceding rank n,
Cauchy gives J_n≤d_n P_n². Thus the normalized correction
is at most B_{n−1}x²+d_n x(1−x). Its maximum gives the
recurrence since B_{n−1}≤d_n/2, maintained by induction.
In particular B₃=1/16 and B₄=4/39.

## Four live ranks require Q>5/8

Run clang++ -O3 -std=c++17 -ffp-contract=off verify_four.cpp
-o /tmp/b4 and then /tmp/b4 (PASS 1463373).
Use THREE_LIVE's proof and interval conventions with n=4.
The coefficients 5/8 and 3/8 follow from the triangular sum
and preceding-pair sum respectively by SPARSE_FLOW. For N₀
also use the distributional bound above and the simpler bound
K[1−r+u(1−c/b)/2] from Pr(X>Y)≤1/2. Use upper odds,
lower r, upper D, skipping the distributional bound if the
lower first cost is nonpositive.

For the initial box, 9/40<t<11/10 gives 3/64<p<1/4
by exp(x)≥1+x at the lower endpoint and the cubic lower
Taylor bound on exp(−x) at the upper endpoint. Also
0≤Δ≤4p, b<29/100 by SPARSE_FLOW and Q>9/20.
The Q range above 5/8 is not excluded by this computation.
