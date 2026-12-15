# The relaxed-welfare conjecture fails

**Draft for independent audit.** This note refutes the relaxed objective's proposed equality in §7 of [Bellam, arXiv:2612.03036v2](https://arxiv.org/html/2612.03036v2#S7). It **does not** refute the proposed sharp constant for welfare of the actual buyer-offering mechanism. The reason for the distinction is explicit below.

For a seller CDF F of mean m, write g(v)=E[(v−C)⁺]. Bellam's relaxed welfare for a reserve r and a buyer value v is
 w_rel(r,v)=m+1_{v>r}[g(r)+Π_r(v)],   Π_r(v)=max(0,sup_{p≥r}(v−p)F(p)).
Let W_rel(r) be its expectation and W* be first-best welfare. We construct an instance with
 sup_r W_rel(r)/W* ≤ 0.801481674337547664 < 0.80149 < 0.8015037351 < ρ*.
The last inequality is Bellam's rigorous enclosure in Theorem 5. All other displayed bounds are checked by the companion Python program bellam_relaxed_counterexample.py using outward-rounded rational intervals.

## 1. The seller and exact buyer behavior

Set
 H=53/25, h=H−1=28/25, w=27/200, b=37/200, ε=1/125.
Put an atom h/(H−w) at cost zero and no positive costs below w. On w≤c≤1 define
 F(c)=h [1+εθ(c)]/(H−c),
 θ(c)=−16u²(1−u)² for u=(c−w)/(b−w)∈[0,1], and θ=0 for c≥b.
Set F(c)=1 for c≥1. The polynomial taper has θ∈[−1,0], derivative zero at w,b, and
 |θ′| ≤ 32/[6√3(b−w)] < 62,
using max_{0≤u≤1} u(1−u)|1−2u|=1/(6√3). In particular F′>0 through [w,1], since
 F′(c)=h/(H−c) [(1+εθ(c))/(H−c)+εθ′(c)],
 (1−ε)/(H−w)>62ε.
No additional atom occurs at w,b or 1.

For every v∈[w,1] and every price p≤v, price profit is strictly decreasing on [0,v]. Below w the CDF is a positive constant. On [w,v] the normalized derivative is
 (H−p)/h · d[(v−p)F(p)]/dp
 = −(1+εθ)(H−v)/(H−p) + ε(v−p)θ′
 ≤ −(1−ε)h/(H−w) + 62ε(1−w)<0.
Thus when r<v the unique profitable optimal price for a low buyer is r; when r≥v she can earn no positive profit. For v=H and w≤r≤1 maximal profit is h, since every price p≥b through 1 achieves h and no price in [r,H] exceeds it. For r<w high profit at r exceeds h and is optimal. For 1<r<H high profit is H−r.

## 2. An exact equalizer for the relaxed objective

Assign unnormalized buyer mass 1 at H. On [w,1] use density β(v)=U″(v), where
 U″(v)= [F(v)+F′(v) U(v)]/g(v),   U(1)=U′(1)=0.                       (1)
In reversed variable s=1−v the equation is y″=A(s)y+J(s) with A=F′/g>0 and J=F/g>0, and both initial data are zero. Its unique solution is nonnegative with strictly positive second derivative, e.g. by the integral equation
 y(s)=∫_0^s(s−t)[A(t)y(t)+J(t)]dt
and successive nonnegative Volterra iterates. Thus β is positive and continuous with total mass B_low=−U′(w)>0. Normalize by 1+B_low at the end.

The identity U(r)=∫_r^1(v−r)β(v)dv follows from the zero terminal data. Denote S(r)=∫_r^1β(v)dv. For w≤r≤1 aggregate relaxed welfare is, in unnormalized units,
 m(1+B_low)+g(r)(1+S(r))+F(r)U(r)+h.
Its derivative is F(r)+F′(r)U(r)−g(r)β(r)=0: use g′=F, U′=−S, then (1). For r<w, every buyer posts r and every trade is with the seller at zero, so actual and relaxed welfare both equal the value at w (Π_r(v)=(v−r)F(0), g(r)=rF(0)). For 1<r<H only the high type trades, and relaxed welfare equals mB_low+H, the value at reserve 1. For r≥H all buyers shut down, weakly reducing welfare. Therefore the supremum is
 B=H+m B_low.
First best equals B+L for
 L=∫_w^1 β(v)g(v)dv=∫_w^1 [F(v)+F′(v)U(v)]dv.
As the top seller cost is 1, m=1−g(1).

The relaxed objective agrees with actual welfare whenever buyers post the reserve. Here they do **not** all do that: the high buyer at any r∈(w,b) obtains strictly less profit at r than at b. She must post a price at least b, even under adverse ties. Therefore one cannot use the relaxed calculation as an upper bound for actual welfare. This is exactly why the result targets the third question of §7 and leaves its first question open.

## 3. Rigorous rational enclosure

The companion bellam_relaxed_counterexample.py uses only standard Python and integers widened outward to the 10⁻¹⁸ grid at every arithmetic operation.

* Divide [w,b] into 2500 cells and [b,1] into 15000 cells. Bound F,F′ on each cell by evaluating their displayed rational expressions using interval arithmetic. Compute g(w)=wF(0) exactly, then integrate F cell by cell using the trapezoidal rule with a rigorous remainder ±M Δ³/12 for length Δ and |F″|≤M. On [w,b] we use M=80, from |θ″|≤32/(b−w)² and the derivative formula
  F″=h[εθ″/(H−c)+2εθ′/(H−c)²+2(1+εθ)/(H−c)³].
  On [b,1] use M=2 since 2/h²<2. Monotonicity of g gives its range on each cell from the interval bounds at endpoints.
* Bound A=F′/g, J=F/g separately on each cell and integrate (1) backwards. For nonnegative initial y,z and positive A,J, the terminal y,z and integral of y over a cell are bounded between the solutions with constant lower and constant upper A,J and initial data. This follows from the positive integral equation, or componentwise ODE comparison. For constant k=A, j=J, and cell width Δ, put C=cosh(√k Δ), T=sinh(√kΔ)/√k, Q=(C−1)/k and R=(T−Δ)/k (defined by their series at k=0). Then
  y_end=C y_start+T z_start+Qj,
  z_end=kT y_start+C z_start+Tj,
  ∫y=T y_start+Q z_start+Rj.
  All power series have nonnegative coefficients. The code keeps their first three terms and bounds the remainder by twice the first omitted term, valid since kΔ²≤1/2.
* For L, use the same cell integrals of y and bound ∫ F′y between the minimum and maximum F′ times the corresponding bounds on ∫y. Bound ∫F directly by its interval range times cell width. Finally form 1/(1+L/B). The output interval is exactly
  [801450420654775033, 801481674337547664]/10¹⁸.

No numerical minimization, uniqueness assertion, or assumption about the global optimum of Bellam's two-parameter upper-bound family is needed. Compare only to the explicit ρ* defined in the paper.
