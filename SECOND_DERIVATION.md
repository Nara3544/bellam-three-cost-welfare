# Second derivation: ratio certificates
This appendix gives the formulas used by the independent verifier `verify_independent.py`. It is a second derivation of the same three-cost result, not a prerequisite for the primary witness in `verify.py`.
Source https://arxiv.org/html/2612.03036v2#A2. Only the reduction to Proposition 11 and the definition of the instance family in Appendix B are needed from the paper.

## 1. Constant without any rounding
Let r = λ/ρ = (1−ρ₃)/ρ₃, where ρ₃ is Bellam's infimum of the three-point instance values in Appendix B. Write p=1−A/B, q=1−B, a=1−p, b=1−q; hence A=ab and B=b. For any 0<p,q,x<1 set t=1−x, d=p+a x, z₀=q+b d, v=1/z₀, c=d/z₀. Then 0<c<1, v=h, and g(v)/v=(d−p)/a=x>0. Thus (v,c,g(v)) is admissible in the hard instance family. Conversely these coordinates cover that family. Formula for λ_h gives
  r ≥ C0/E0, where C0=ab t x d(p+q), E0=x d+M0 t(p d+q x), M0=b d(p+q)+q².
Here U₁/v=bp(1−d), U₂/v=bq(1−d), Aw/v=abx, Ac/v=abd. Substitution of p=177/1000, q=226/1000, x=126/1000 gives C0/E0=28216451933241000/159434530576806157 > r₀=17697/100000. Thus it is sufficient to prove each required ratio is at most r₀ or C0/E0, without proving the location or uniqueness of the family optimum. Also ρ is strictly positive by, e.g., the upper bound r≤2 from the family formula.

## 2. One-term lemma (P3) and N(1)≤1
Write n(w)=N(w)/ρ. For w≤c we have n(w)=0 if w≤0 and n(w)=max(0,1−r m/(Aw)) otherwise. For any V>c, put d=c/V and X=Ag(V)/V=b(d−p). If n(g(V))>0 then d>p, set x=(d−p)/a. Put L=bp(1−d) and M=m/V≥bpd. Then
 L/(1+M L/X) = bpatx/(x+Mpt) ≤ patx/(x+p²dt) ≤ r₀
by P3≥0 (defined below). Equivalently L n(g(V))≤r. A stronger form, L n(g(V))≤b r, is needed for N(1). To get it use M≥p d when V≤1: in that case M=bpd+q/V≥bpd+q≥pd. This proves the stronger form directly by P3.
For each V∈(c,1] write Dᵥ=BV−(B−A)c. The term under the supremum defining N(V) is ≤1 if and only if (B−A)(V−c)n(g(V))≤r(m+Dᵥ). This holds since m+Dᵥ=q+bV≥bV by the stronger form. As N(c)≤ρ, this proves N(1)≤1.

## 3. Eliminating the supremum and z in (9)
Let 1<v≤h, so c≤g₂(v)<1. It suffices to check the expression with n(g₂(v)) replaced by 0 or by each
  1−r m/[Bu−(B−A)c]+(B−A)(u−c)n(g(u))/[Bu−(B−A)c]
for c≤u≤g₂(v). At u=c this plus 0 includes n(c); uniform bounds pass to the supremum. The replacement by 0 is the one-term lemma. Further, if the displayed expression is nonpositive, that lemma suffices.
Define d=c/v, s=u/v, z=1/v. Then 0<d≤s<1, z≥q+bs. In units normalized by v, set
  L=bp(1−d), Q=q(1−z), X=b(d−p), Y=b(d−ps), T=bp(s−d), D=b(s−pd)>0, M=bpd+qz.
Thus n(g(v))=(1−rM/X)⁺ if X>0, and 0 otherwise; similarly n(g(u)) uses Y. The desired inequality is
  L n(g(v)) + Q[1−rM/D + (T/D)n(g(u))] ≤ r.
For fixed p,q,d,s, decreasing z to q+bs only increases both n terms and the bracket, and increases Q. We have already excluded nonpositive brackets. Thus it suffices to prove this with Q=bq(1−s), M=bpd+q(q+bs), and only when the resulting bracket is positive. In what follows case distinctions use these new M,Q.
If n(g(v)) is active, X>0 and Y≥X. Algebra gives the necessary and sufficient test
  R=[L+Q(1+T/D)]/[1+M(L/X+Q(1+T/Y)/D)] ≤ r
if n(g(u)) is also active. If n(g(u)) is inactive, use R₁=[L+Q]/[1+M(L/X+Q/D)] (this branch is redundant since Y≥X, but is independently verified). Use d=p+a x, s=d+a t y with t=1−x, 0<x<1 and 0≤y≤1. Define
  G=d+ty, H=d−pty, K=d+(1+p)ty, M=M0+bqat y.
Then R=C/E with C=abt xH[pG+q(1−y)K], E=xGH+Mt[pGH+q(1−y)dx]. For R₁ use C1=abtxG[p+q(1−y)], E1=xG+Mt[pG+q(1−y)x].
For the main branch prove P=17697 E−100000 C≥0 OR
  Dcmp=[(p+q)dE−H(pG+q(1−y)K)E0]/(qy)≥0
throughout the closed unit cube. Here Dcmp is a polynomial after cancellation and y=0 gives equality R=C0/E0 directly. The latter test certifies R≤C0/E0. The corresponding alternative for R₁ uses P1 and D1 below. Every denominator on the actual domain is positive: H≥x>0, G>0.
If the first n is inactive but the second active then Y>0, so write s=y, d=y(p+a x) and 0<x≤1. To avoid collision use d₀=p+a x, so d=y d₀. Here
  R₂=Q(1+T/D)/[1+M Q(1+T/Y)/D]=C2/E2,
  C2=abq(1−y)y x(1+2pt), E2=ayx(1+pt)+M q(1−y)(x+pt), M=bpy d₀+q(q+by).
This is ≤r₀ by P2≥0. Finally if both n are inactive, then
  Q/(1+M Q/D) ≤ bq(1−s)s/[s+q²(q+bs)(1−s)] ≤ r₀
using D≤bs, M≥q(q+bs), then P4 with y=s. This exhausts all branches including equality in positive parts.

## 4. Reduction of (10)
For v>h put w=v−(v−1)/A. If w≤0 the left side is zero. Otherwise take c'=g₂(v). Then 0<w<c'<c<1, h'=v and g'(v)=w. Replacing c by c' decreases m, so N'(w)≥N(w) and N'(c')≥N'(w). Since (B−A)(v−c')≥(B−A)(v−c), the left side of (10) is bounded by that of (9) for the new instance at h'. Thus Proposition 11 holds if the integer checks below are accepted.

## 5. Integer verification
For a univariate degree n polynomial with ordinary coefficients fᵢ, the degree n Bernstein coefficient j equals ∑ᵢ fᵢ binom(j,i)/binom(n,i). Multiply all by n! for integer arithmetic, and apply separately in each dimension. To restrict to the left half, row j of the transform has entries binom(j,i)/2^j; for the right half reverse row and column order. Multiplying each transform by 2^n preserves signs. Nonnegative coefficients imply a nonnegative polynomial throughout the closed box. Recursively bisect in variable order p,q,x,y, skipping absent coordinates, and stop as soon as one allowed polynomial has entirely nonnegative Bernstein coefficients on the box. The code uses Python integers throughout; SymPy checks integrality before conversion. A failed certificate raises an exception. Counts (leaves, max depth): P or Dcmp (52,19); P1 or D1 (37,15); P2 (53,10); P3 (7,5); P4 (7,5). No floats, random search, or unproved convexity assumption enters the proof.

