# A local nine-cost isolator and a stricter feasible upper witness

In the true adverse-tie equal-profit staircase family with nine seller costs (eight positive hazards), this note isolates a unique interior stationary point in one specified rational box. Its welfare ratio is enclosed between adjacent 70-decimal rationals. The proof also verifies that an **explicit rational point** in that box improves the previous feasible nine-cost witness. Thus it gives a stricter upper bound on the unrestricted \(\gamma_9\), but **no new global lower bound, no diagonal global identification, and no uniqueness claim outside this box**.

Write \(z=(a_1,\ldots,a_8,x)\), where \(x\) is the equal high-profit parameter and \(r=(1-x)/x\). The closed isolation box \(J\) has lower endpoints
\[
 (5396,6705,7750,8538,9146,9640,10072,10474,120481)/2^{17}
\]
and upper endpoints three grid units higher at each coordinate. All the coordinates are in \((0,1)\); the hazard intervals are disjoint and ascending. The exact reference point \(c\) is the nine rational decimal entries in the checker, each with 87 digits after the decimal. A numerical Newton refinement provided these constants and the integer congruence matrix, but the interval proof never assumes that numerical Hessian or numerical stationarity.

## 1. Threshold-tree rational function and algebraic specification

The price and mass model is the one of [TRUE-RADIAL §§1–2](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md). Let \(P_0=1\), \(P_j=\prod_{i=1}^j(1-a_i)\), \(q=P_8\), and \(p_i=\sum_{j=1}^i a_j\). Seller costs are zero and \(c_j^{\mathrm{seller}}=1-P_jx\) with CDF \(q/P_j\), an atom of mass \(q\) at cost zero, and mean \(M=1-q(1+x\sum_j a_j)\).

Number the eight hazards in code from 0. At a tree entry with descending rank index \(j\), state \(t\), and weight \(w\), for every \(0\le i<j\) put
\[
 \sigma_i=(1-t)\prod_{i<l<j}(1-a_l),\quad
 t_i=a_i\sigma_i,\quad
 g_i=a_i x(1-\sigma_i),\quad
 E_i=1+x\Big(\sum_{l<i}a_l-1+t_i\Big).
\]
Here the indices \(a_i\) in this display are zero-based for the recursion only. The root starts at \(j=8,t=1,w=1\). A child enters with state \(t_i\), index \(i\), and weight \(w g_i/E_i\). Add its weight to \(H\) and \(q w g_i\) to \(L\). Thus \(B=1+MH\), \(F=B/(B+L)\). An adjacent child may have literal zero gain at an endpoint; evaluating it with zero weight leaves the same rational function as omitting it. All states remain in \([0,1]\) and every \(E_i\ge 1-x>0\); \(B+L\ge1\). This is an explicit rational expression with positive denominators on \(J\), and TRUE-RADIAL proves that it is the best-reserve ratio for the independently drawn finite threshold-tree buyer at each such seller. This fact uses the adverse tie rule and opt-out; we do not silently replace it by a different model.

The algebraic point \(z_9\) is specified as the unique real root of
\[
             \partial_{z_i}F(z)=0,\qquad 1\le i\le9,\quad z\in J.
\]
The rational function \(F\) is unambiguously specified by the above finite recursion. Clearing the positive rational denominators yields nine polynomial equations over \(\mathbb{Q}\) with precisely these roots in \(J\). For the value, adjoin the polynomial obtained from \(t-F(z)=0\). No enormous denominator-expanded polynomial needs to be stored; there are no sign ambiguities or denominator-zero roots in \(J\). The root is isolated by the nonsingular Hessian and is algebraic: the polynomial equations plus rational isolating box specify a singleton semialgebraic set over \(\mathbb Q\), so real-closed-field transfer gives the coordinates in the field of real algebraic numbers. This is not a numerical fit or an expanded minimal polynomial.

## 2. Exact local existence, uniqueness, and value enclosure

The checker computes directed dyadic interval values, all first derivatives, and all second derivatives using grid \(2^{-384}\). The same tree recursion is evaluated once on \(J\) and once at the rational point \(c\), with exact product and reciprocal derivative identities. The known-positive denominators are also checked at every interval reciprocal.

Let \(U\) be the stated nonsingular upper-triangular integer matrix. Gershgorin on the interval entries of \(U^\top\nabla^2 F\,U\) gives a directed row-sum lower bound exceeding \(3114318423/10^6\), and \(\|U\|_F^2=89428\). The exact comparison \(32\cdot\text{row lower}>\|U\|_F^2\) proves \(\nabla^2F\succ I/32\) throughout \(J\): write any vector as \(Uw\), then use \(\|Uw\|\le\|U\|_F\|w\|\).

The center has distance \(>10^{-6}\) from every face, and the same exact arithmetic gives \(32\|\nabla F(c)\|<10^{-76}\). For a boundary displacement \(d=z-c\),
\[
 F(z)\ge F(c)+\nabla F(c)\cdot d+\|d\|^2/64>F(c).
\]
The compact-box minimum exists and cannot lie on a boundary. Strict convexity then gives exactly one stationary point. Its distance from \(c\) is \(<10^{-76}\) by strong monotonicity of the gradient on the joining segment. Completing the square in the last display gives \(F(z_9)\ge F(c)-16\|\nabla F(c)\|^2\). Directed point bounds then prove
\[
 \frac{8175668239069014854613409629559547932914478684938624341724290736013254}{10^{70}}
 \le F(z_9)\le
 \frac{8175668239069014854613409629559547932914478684938624341724290736013255}{10^{70}} .
\]

## 3. The improved upper is independently feasible

The rational center **itself** is a feasible staircase instance, without requiring any proof that the algebraic point globally minimizes even the diagonal family. Its exact directed upper value is strictly below the right endpoint just displayed, and that right endpoint is strictly below the directed lower value of the [previous exact nine-cost witness](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/witnesses_k8_9_10.json) and below that witness's old strict upper value \(817566823906909671/10^{18}\). All comparisons are reproduced using the pinned previous rational hazard vector and switch, not the old floating optimizer. Therefore
\[
 \boxed{\ \gamma_9\ <\ \frac{8175668239069014854613409629559547932914478684938624341724290736013255}{10^{70}}\ }
\]
in the same adverse welfare model. Neither this much narrower upper witness nor the local value enclosure has the force of a global lower bound.

## Replay

Run [the standard-library exact checker](verify_nine_local.py) with assertions enabled:

~~~sh
python3 -B verify_nine_local.py
~~~

Expected messages verify the \(I/32\) Hessian bound, the \(10^{-76}\) gradient bound, the two 70-decimal endpoints, the strict feasible upper improvement, and the explicitly local scope. A separate `verify_nine_witness_fraction.py` evaluates both exact finite buyers directly in original prices and reproduces the strict upper comparison. It is a witness check, not a substitute for the all-box derivative proof. Main source SHA-256: `874cc0da8e4eb34fe5236c3528eceee7647eb4e38064e7313a16eaa806eb80af`.
