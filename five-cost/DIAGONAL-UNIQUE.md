# Exact algebraic minimizer in the equal-profit five-cost witness family

**Scope:** This strengthens the separate global diagonal bracket. It characterizes the exact infimum *only* for the equal-profit witness construction, not for arbitrary five-cost distributions. The diagonal family’s objective F=B/(B+L) is the best-reserve ratio of each member by the earlier reserve-loss argument.

## Algebraic characterization

Use the variable order (a_0,a_1,a_2,a_3,x). Let d be the product of the eight positive denominators e_i from the diagonal certificate, and X=dB, Y=d(B+L). These are polynomials over the integers. One explicit way to recover them without manually expanding is X = build(0,1)[0] and Y = X - build(1,1)[0], where build is from verify_diagonal.py. Define

    G_j = Y * partial_j(X) - X * partial_j(Y), j=0,1,2,3,4.

Let \mathcal{K} be the product of the following five closed dyadic intervals, endpoints displayed as numerators over 2^16:

    [5723,5726], [7383,7386], [8457,8460], [9290,9293], [59112,59115].

Let \mathcal{K}^+ be the larger box obtained by moving each left endpoint down by one tick and each right endpoint up by one tick. Both boxes are in the open unit cube. The system G_j=0 has exactly one real solution in \mathcal{K}^+, it lies in \mathcal{K}, and the infimum of the five-cost diagonal family is exactly X/Y evaluated there. This also makes the value algebraic: an isolated real root of a rational polynomial system is real algebraic, by real quantifier elimination (e.g. uniqueness makes each coordinate a definable singleton over the rationals). No minimal polynomial or Galois claim is made.

## Global localization without compactifying the ratio

The strict upper reference U=0.83065234636779748596 is greater than F at the known rational witness. This inequality is checked directly by rational evaluation of the objective recurrence; in addition [the original upper-witness checker](verify.py) verifies it by enumerating all reserve responses. The Bernstein procedure is applied to D_U from the existing checker, now with an additional stopping rule. Each pending closed box is certified either (1) contained in \mathcal{K}, by exact comparisons of dyadic numerators, or (2) satisfies D_U>=0 via Bernstein positivity as before. Subdivision keeps both children. Thus the leaf collection covers the entire closed unit cube. Outside \mathcal{K}, admissible points must be in category (2), where positivity of all objective denominators yields F>=U. The sign outside need not be strict: there is a separate **strict** witness F<U. Any overlap of leaf boundaries is harmless because category (1) is required to include the entire closed leaf.

The rational witness itself lies inside \mathcal{K} by the same outside-bound argument. The continuous function F attains a minimum on compact \mathcal{K}. That minimum is at most the witness and strictly less than U, so it is also a global minimizer on the full open cube. This avoids claiming continuity of the ratio at degenerate cube boundaries. Every global minimizer lies in \mathcal{K}, and is an interior point of the full open cube even if it were on the boundary of \mathcal{K}. Consequently its gradient vanishes.

## Interval Hessian test and isolation

The accompanying checker recomputes F using its rational recurrence and automatic differentiation through derivative order two. Each interval endpoint uses a signed integer on the 2^-224 grid. Addition is exact, multiplication takes the four corners and rounds outwards, and reciprocal uses decreasing monotonicity and rounds outwards after verifying the input interval is strictly positive. The intervals for gradients and Hessians follow from the ordinary product and reciprocal rules. All evaluations on \mathcal{K}^+ contain the true values by the operator inclusion property; in particular every evaluated denominator interval is positive.

Use the fixed nonsingular integer matrix

    A = ((701,-259,-238,-202,-287),
         (0,858,-337,-282,-150),
         (0,0,1006,-330,-77),
         (0,0,0,1126,-43),
         (0,0,0,0,724)).

For H(z)=Hessian F(z), interval arithmetic encloses each entry of A^T H(z) A over \mathcal{K}^+. For each row the lower bound on its diagonal minus the sum of the upper bounds on the absolute off-diagonal entries is strictly greater than 315464.38. This proves the symmetric matrix is bounded below by mI for m=315464.38: use 2|v_i v_j|<=v_i^2+v_j^2 in the quadratic form. Since ||A||_F^2=4610822, H(z) is bounded below by (m/4610822)I, hence **strictly greater than I/20**. Thus the gradient is strongly monotone on this convex box. There cannot be two stationary points in the closed box, since their gradient difference would have strictly positive inner product with their difference. Existence was shown globally. With Y positive on the box, the polynomial equations G_j=0 are exactly the stationary equations, so the box isolates their unique real solution there.

## 50-place interval and parameter distance

The fixed decimal probe c in the checker is rational and strictly within \mathcal{K}. If v is the minimizer, the uniform Hessian bound integrated on the segment from c to v gives

    F(v) >= F(c) + gradient F(c) dot (v-c) + ||v-c||^2 / 40
         >= F(c) - 10 ||gradient F(c)||^2.
    F(v) <= F(c).

The exact interval checker evaluates these two inequalities at c. Both endpoints printed below are divided by 10^50 (lower rounded down, upper rounded up):

    (83065234636779748595111741174130903241835294641819,
     83065234636779748595111741174130903241835294641820).

Strong monotonicity and Cauchy-Schwarz also give ||v-c|| <= 20 ||grad F(c)|| < 10^-38. The result does not depend on how c was chosen; every bound is tested with exact integers.

## Replay

Place verify_diagonal_unique.py alongside the unchanged verify_diagonal.py (the latter is the existing 20-digit checker, not replaced). Run `python3 verify_diagonal_unique.py` with Python 3.10+ and NumPy, assertions enabled. The checker needs no optimizer, caches, network data or randomness. Its localization counts are (621 sign-certified leaves, 624 bisected boxes, maximum total depth 77, 2 exact repacks, 4 leaves contained in \mathcal{K}); the total leaves are 625. Its uniform Hessian Gershgorin margins are bounded below by (697886670016, 615324729921, 518406908721, 458670186388, 315464387469)/10^6.
