# Interval reduction for intermediate switches (work in progress)

Use HYBRID, HAZARD_ROWS and PREFIX_INTEGRAL, including their
improvements. Box variables are A,r,u,P,b. Here P is the sum
of the hazards before b, including u. The switch is immediately
before b. Write D=r+P, R=r+u, U=D+b, T=A−P−b and κ=91/20.
In this note only, d and dh enclose δ/K, and y=(1+r+A)/κ.

1. inv bounds 1/q below by exp(A−u−b)/[(1−u)(1−b)].
   The corresponding lower δ increases on each feasible slice
   in A,u,b. First minimize A at max(A_lo,u+b), then use the
   lower u,b since along A=u+b the derivative of δ is positive.
   Use the degree-ten exponential lower polynomial at the minimum.
2. g bounds G above via FIRST_SIGN. On the cell [P,P+b] subtract
   at least b²[1−r²/(r+P)²]/4 for its unused rectangle error by
   the minimum derivative of p²/[2(r+p)]. L bounds H below from
   root children, separating u,b. Deeper nodes add at least
   (G−A)/(r+A). Use G=(1+r+A)/K+(1+H)δ/K ≥ y+(1+L)d.
   Thus h=min(A/r,(g−y)/d−1) bounds H above, and
   dh=min(r,(g−y)/(1+L)) bounds δ/K above.
3. Z bounds C(1+H)/K=G+H(1+r+A)/K above by maximizing
   g+(g−d)H−dH² on [0,h]. For the first-hazard suffix let e₁
   be the sum of weighted price complements. Its exact suffix
   formula gives A−RH+u²/r≤e₁≤A−u−R log((r+A)/R), using the
   removed first child of weight u/r. By first stationarity,

       R[d/r² + C(1+H)/(K(1+r)(1−u))]+d e₁/R ≤ 1+e₁,
       1/R ≤ (δ/K)/r² + Z/[(1+r)(1−u)(1+e₁)].

   Alternate the latter lower bound on δ/K with upper h,Z.
   The first inequality with C(1+H)/K≥(d+y)(1+L) also bounds
   δ/K above by using that lower bound only in its C term and
   upper e₁ elsewhere. The radial rejection is FIRST_SIGN with
   the entire inequality divided by κ.
4. The improved suffix bounds are m=T−U log(1+T/U) above e,
   W=(1+U)log(1+T/U)−T below the sum of weighted α. The former
   increases in T and decreases in U. The latter increases in T
   for T≤1 and decreases in U there by log(1+x)≤x. Use zero
   when T might exceed 1. HAZARD_ROWS (3) divided by K with
   these bounds is affine in δ/K, hence test both endpoints.
   When P>1 use P/D as a conservative upper slope in K units.
   Also use the original late test with H/K≥L/κ.
5. For (2) the upper suffix weight w is at most T/U and at most
   h−u/r−log(D/R)−b/D. A third upper bound follows from FIRST_SIGN's
   rectangle error: the sum of −log(1−a)−a outside u,b is at most
   ((g−y)/(1+L)−[(1+r)(inv−1)−A]/κ)/[(1+r)inv/κ].
   This follows by expanding exp(error)≥1+error in C. Divide
   this by U² and add the suffix logarithm and the suffix upper
   integral from FIRST_SIGN divided by U. In (2) use
   (C(1+H)/(1−b)−H)/K ≥ (d+y)(1+L)/(1−b)−L/κ by grouping
   the terms with 1/K before substituting κ.
6. Extend the early and middle tests to P<1 by reducing the lower
   normalized slope numerator d by

       [D(P−u)−R(1−P+u)]₊ P/(1−P+u).

   Indeed the covariance proof of PREFIX_INTEGRAL loses at most
   the bracket times Σ a_l² H_l/V_l, with H_l≤1 and
   V_l≥a_l(1−P+u). Use the reduced d conservatively throughout
   those two tests. The simple early log bound is DL/P−1≥P/(2D)
   with L here denoting log(D/r), by integrating t/D.

The upper integral g uses two corrections for b. First, in the
increasing function p²/[2(r+p)], the derivative at P bounds the
derivative below throughout that cell. Second, all later terms of
the estimate nᵢ(0) in FAMILY-INTERIOR retain a loss b²/[2(r+p)]
because Σ a_l p_{l−1}=(p²−Σ a_l²)/2. Thus subtract at least
b² log(1+T/U)/2 over later cells. No overlap occurs between these
two corrections.

## Numerical protocol

Compile the C++17 checker verify_hybrid_box.cpp as indicated in
its first line. Use IEEE binary64 round-to-nearest, no contraction,
no fast-math. The starting endpoints and midpoints are dyadic.
Each ordinary operation is widened by 2⁻⁵¹ times the absolute
rounded result plus 2⁻¹⁰⁰⁰ before rounding the endpoint, covering
the operation and the final endpoint rounding. Denominators are
checked positive. The exception is logR, bounded as follows.

For positive r in the tested boxes r≥2⁻²⁰ by the minimum split
width (in fact much larger after activation rejection). All log
arguments are log(1+a/r) for 0≤a≤3. Round the quotient and sum,
then use frexp to write the rounded sum as 2^k f, 1≤f<2, |k|≤23.
This affects the log by less than 10⁻¹⁴. Use 2 atanh((f−1)/(f+1))
through degree 23. The omitted tail is at most
2·3⁻²⁵/[25(1−1/9)] < 2·10⁻¹³. The constant for log 2 differs
by less than 10⁻¹⁵ (same series at 1/3 through degree 35).
There is no cancellation in the polynomial. The subtraction f−1
is exact by Sterbenz, and the relative error of the quotient is
at most 3·2⁻⁵³. Counting even repeated factors separately, each
expanded positive monomial uses fewer than 160 rounding factors
or their inverses. Its relative error is below 10⁻¹³.
Thus the absolute padding 10⁻¹⁰ also covers the final sum, product
and endpoint rounding. This routine does not rely on a libm log.

The standalone run returned PASS 36605182, counting internal boxes.
The 16 initial A slices exhaust [1/4,2]. All other initial ranges
are r∈[0,4], u,b∈[0,1], P∈[0,2]. A stop or abort is a failed check.

## Clarifications after independent review

In step 5 write W₀ for the actual suffix mass and e₀ for its
price-complement sum. The code variable W in step 4 bounds W₀−e₀
below, while w in step 5 bounds W₀ above. The step 5 expression
is a joint upper bound. In detail, let c=f N with f=(1−P)₊
and N the lower estimate on N₀/K, so 0≤c≤1. Then

    W₀ − c(W₀−e₀) ≤ W₀ − c(W₀−m)₊ ≤ w − c(w−m)₊.

The function in the second inequality has slopes 1 and 1−c.
This explains the positive c(w−m)₊ after moving the upper bound
to the left. No inequality W₀−e₀≥(w−m)₊ is needed or used.

The 160-factor count concerns one logR monomial only. Each z
contributes at most three factors, at degree ≤23. Squarings to
form z² occur with multiplicity ≤11, Horner products and additions
each ≤11, plus coefficient and final products. This is under 100
factors. Other interval operations are widened individually.
At width cutoff a parent with r as split dimension has 3 times
its width at least 10⁻⁵, so a positive lower endpoint after that
split is at least 10⁻⁵/6 > 2⁻²⁰. Boxes touching zero never reach
logR because of the explicit guard, regardless of earlier rejection.
