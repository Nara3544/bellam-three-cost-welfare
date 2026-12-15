# Exact welfare guarantee for four-cost sellers: a corrected five-buyer family

**Computer-assisted proof, independently replayed; not peer-reviewed.** The model is Bellam, [arXiv:2612.03036v2](https://arxiv.org/html/2612.03036v2#A2), §§2 and B. The uncorrected four-buyer proposal in Conjecture 8 was treated separately. This note uses the pointwise three-cost lower bound proved in [PROOF.md](../PROOF.md), not only its scalar optimal guarantee, Bellam's finite-seller canonical test (Lemma 10), and an exact integer certificate. The proof is not Lean-formalized. We use adverse ties; the resulting lower guarantee holds for every tie rule, and simultaneous downward perturbation of finite buyer values gives the same upper bound on the infimum for other tie rules.

## 1. Definition of the sharp constant

Let γ₄ be the true infimum, over four-cost sellers and arbitrary independent buyers, of the best deterministic-reserve welfare divided by first-best welfare. Let τ be the infimum over the following five-buyer family. Normalize the high buyer to 1. For 0<a,b,g,x<1 define
 p=(1−a)(1−b)(1−g),   X=1−x,   C=1−(1−a)x,   J=1−(1−a)(1−b)x,   e=1−px,
 D=1−x+ax+bx,    T=X+a(1−b)x,    M=1−p−px(a+b+g).
The seller costs are 0,C,J,e with cumulative masses p,(1−b)(1−g),1−g,1. The buyer values X,T,C,J,1 have unnormalized masses
 ax/X, abgx²/(DT), bx/C, gx/D, 1.
These are exactly the corrected family of the strict separation note. To verify, the high buyer is indifferent between bids X,C,J,e, with respective missed gains at C,J,e equal to pax,pbx,pgx as the corresponding lower threshold is crossed. In addition the J buyer misses gain pabx at C when the reserve is at most T=J−(J−C)/(1−a). The first-best gains at X,T,C,J are pX,pT,pC,pD. The masses match each shading loss with an equal weighted shutdown loss at the corresponding threshold. Thus minimum total unnormalized loss and retained welfare are
 L=px[a+b+g+abgx/D],
 B=1+M[ax/X+abgx²/(DT)+bx/C+gx/D].
Indeed minimum loss occurs at reserve zero and is not improved at any threshold under adverse ties. Hence τ=inf B/(B+L), and γ₄≤τ. A rational interval computation in the [companion 20-digit note](ENCLOSURE.md) proves
 .83791557714657033313 ≤ τ < .83791557714657033314.
Only the much weaker bound K:=τ/(1−τ)≤517/100 is needed here. It follows, for example, by using the exact witness (in top-seller-cost units) w=.241, c=.475, d=.741, H=2.223, with the additional type t=d−(d−c)(H−w)/(H−c). It gives B/(B+L)=57849175476121524397301323/69039381272262385703517073<517/617. In particular λ:=1/(1+K)=1−τ exceeds the sharp three-cost loss fraction. The sole other property of K used below is
 1+M[ax/X+abgx²/(DT)+bx/C+gx/D] ≥ K px[a+b+g+abgx/D]                    (Diag)
for every choice of the open-cube family parameters; this follows from the definition of infimum and monotonicity of r↦r/(1−r).

## 2. Canonical test and normalization at a high value

By the usual translation argument we may assume minimum cost zero: clipping buyer values below that minimum after subtracting it leaves gains unchanged and restoring the common additive term weakly improves the ratio. For each high buyer value above the largest cost divide all costs and values by that buyer's value, rescaling reserves too. We then test the buyer of value 1 against arbitrary seller costs
 0<c<d<e<1 together with 0,
with cumulative masses p=(1−a)(1−b)(1−g), P=(1−b)(1−g), F=1−g, 1. Write f₂=aP, f₃=bF, f₄=g, and M=f₂c+f₃d+ge. Let E(u)=∑ f_i(u−c_i)⁺ be first-best gains. The canonical distribution function N on [0,e] is Bellam's (7). Write n=N/λ, extend n by zero on negative arguments. For any given u∈(0,e], before shutdown the missed positive-gain costs occur on initial intervals of reserves; let θ_i(u) denote the upper endpoint of the interval on which cost i is missed, zero for an empty interval. The canonical definition is the nonnegative running maximum of
 ψ(u)=K+[∑_{i≥2:c_i<u} f_i(u−c_i)n(θ_i(u))−M]/E(u).                       (1)
At 0<u≤c this yields n(u)=(K−M/(pu))⁺; for c≤u≤d,
 ψ(u)=K+[aP(u−c)n((c−au)/(1−a))−M]/[P(u−ac)].                           (2)
At u=c the two formulas agree before taking the positive part. For d≤u≤e use the upper bound
 ψ(u)≤K+[aP(u−c)n((c−au)/(1−a))+bF(u−d)(K+1)−M]/E(u),                   (3)
where the low threshold is only an upper bound: a bid below c must beat the bid c even if d would be more profitable. All formulas at cost endpoints use zero coefficients for the new terms.

Here are justifications for the use of (1)–(3). On each interval between costs the previously defined canonical prefix is continuous and atomless. For a fixed reserve the adverse loss as a function of value is upper semicontinuous and continuous from the left, since it is the largest loss among finitely many profit-maximizing affine bids, attained at the least slope. Integration against a finite atomless prefix preserves these properties by bounded convergence for left limits and reverse Fatou for upper semicontinuity. At the left cost endpoint the additional integral vanishes on the new prefix segment; the endpoint has no atom. The nonnegative running maximum is therefore continuous inductively and maxima are attained whenever positive. This is also proved in the finite-witness supplement. Hence threshold endpoints themselves do not change the prefix integrals.

We have n(e)≤K+1 and a useful strengthened inequality. Condition the seller on the first three costs; its mean is M₃=(M−ge)/F. At the present λ the three-cost guarantee admits a pointwise randomized reserve on [0,d] against every value. For our original seller and u≤e, the realized adverse loss at these reserves is F times the corresponding loss for the conditional seller: the top bid e cannot improve a positive profit, including at equality u=e. The conditional measure is therefore feasible for all u≤e in the original problem. The minimality part of Bellam's Lemma 10 gives N(e)≤1 and prefix domination at every point. In particular the pre-shutdown shading contributions in (1) for each u≤e are at most M−ge+E(u) in the units of n, since all missed-cost regions are initial intervals and the conditional measure bounds the entire loss. Thus
 ψ(u)≤K+1−ge/E(u),
 n(q)≤max(0,K+1−ge/(Fq))     for 0<q≤e.                                   (4)
No denominator is needed for q≤0, where n=0. This also justifies using K+1 in (3).

It remains, by the canonical test, to show
 ∑_{i=2}^4 f_i(1−c_i)n(θ_i(1))≤1.                                       (5)
We use profit coordinates x,y,z (not restricted to ≤1 at this stage):
 c=1−(1−a)x,   d=1−(1−a)(1−b)y,   e=1−pz.
The profits at the three positive costs are px,py,pz. Their missed gains are pax,pby,pgz, respectively, and M=1−p(1+ax+by+gz). Strict cost ordering gives x>(1−b)y and y>(1−g)z. A threshold ≤0 always means zero n, even when the exact missed set contains the singleton reserve zero.

## 3. Reduction to x≥y≥z or y≥x, y≥z

The following classifications follow by comparing the reserve bid with the later cost bids, picking the lower-profit-slope offer in a tie.

* For x≥y≥z the missed thresholds are X=1−x, s=1−(1−a)y, J=1−(1−a)(1−b)z, respectively. They satisfy s≥c, J≥d.
* For y>x and y≥z, cost c is bypassed at the top buyer. The first two thresholds are both X=1−y, and the last is J≥d. Indeed a bid c cannot beat d; before the reserve exceeds c, the reserve bid must beat d to miss either cost.
* If z>y and x≥z, the last two thresholds are both s'=1−(1−a)z and the first is 1−x. Replace d by d'=1−(1−a)(1−b)z<d, so c<d'<e. This sets y'=z and reduces M. The first threshold's n weakly increases. Through s'≤d' the same is true by (2) with the lower mean since c is unchanged. In the new ordered case the thresholds of the last two costs are s' and d'≥s', and their coefficients weakly increase. Thus the ordered bound suffices.
* If z>y and z>x, all missed thresholds coincide at 1−z. If positive, align both earlier costs by x'=y'=z, lowering c,d and M. The threshold is strictly below the new c, so the ordered-case first n weakly increases by the explicit low formula; the other two n's are no smaller, and coefficients weakly increase. If the threshold is nonpositive (5) is immediate.

These cases include all profit ties by choosing the weakly ordered cases where indicated. We henceforth assume z≤y. Put h=max(x,y), X=1−h. The first threshold contribution is present exactly when n(X)>0.

## 4. A common device for the last threshold

The last contribution is pgz n(J). If n(J)>0, choose a value u≤J attaining (1). We may take u≥c because the lower prefix reaches its maximum at c. If u≥d set z'=(1−u)/[(1−a)(1−b)]∈[z,y]; if u≤d set z'=y. In either case e'=1−pz' lies above d, J'=1−(1−a)(1−b)z' is at least u, and M weakly decreases. All lower prefix values of n through d weakly increase by the explicit low formula and (2), or directly by monotonicity of (1) in the mean. The quantity ψ(u) weakly increases also: at u≤J<e the highest cost does not enter E(u) or the shading comparisons, and u≤J'<e'. Thus it suffices to upper-bound the new expression at this same u with z replaced by z'. To avoid extra primes use z below for the new value. If the original n(J)=0, either all contributions vanish or monotonicity would fail, so there is nothing to prove.

There are now two possibilities. The *late* case uses u=J≥d. The *early* case has u≤d and z=y. The classification into active and inactive low thresholds below is made **after** this replacement.

## 5. Ordered branch with active first threshold

Assume x≥y≥z and n(X)>0. Then 0<x<1, X=1−x, and n(X)=K−M/(pX). Set
 D=1−y+ax,  E₀=1−z+ax+by,  T=X+a(1−b)z,  L=x−(1−b)z.
Since (s−c)/(1−a)=x−y and E(s)=pD, applying (2) with n≤K on its low argument gives
 n(s)≤K+[Ka(x−y)−M/p]/D =: V.
Indeed for c≤v≤s the same upper bound with t=(v−c)/(1−a) reads K+[Kat−M/p]/(c+t), increasing in t. The bound is positive at t=0 since n(X)>0 and X<c.

**Late case.** For u=J the first loss coefficient in (3) is paL, its threshold is T≥X, the second coefficient is pb(y−z), and E(J)=pE₀. Therefore
 ψ(J)≤K+[aL(K−M/(pT))+b(y−z)(K+1)−M/p]/E₀ =: Z.
The polynomial
 G_K=X D E₀ T [1−p(ax(K−M/(pX))+by V+gz Z)]                              (6)
is exactly ordered-late in the checker. Substitute y=xr, z=ys with the last two cube coordinates r,s∈[0,1]; this local s is a ratio, not the previous threshold. The certificate proves G_K≥0 by direct signs or comparison to its corner r=s=1. At that corner x=y=z, E₀=1−x+ax+bx, T=X+a(1−b)x, V=K−M/(pC) with C=X+ax. Thus (6) at the corner is X D E₀ T times the slack in (Diag). This proves (5).

**Early case.** Now z=y and u≤d. For c≤v≤d set t=(v−c)/(1−a), D_t=c+t, T_t=c−at. The low threshold T_t≥X is active throughout. Directly from (2),
 ψ(v)=K(1+at/D_t)−(M/p)c/(D_t T_t).
Its derivative in t is c/D_t² [Ka+(M/p)(T_t−aD_t)/T_t²]. At v=d we have D_t=E₀, T_t=T. If T≥aE₀ then the derivative is positive throughout, so ψ(u)≤ψ(d); use the late case at J=d. Otherwise a coarse bound n≤K on the low argument shows
 ψ(u)≤K+[KaL−M/p]/E₀
by the same increasing-in-t argument as for V. The ordered-early certificate shows either T−aE₀≥0 or nonnegativity of (6) with this coarse Z. This closes the early case.

## 6. Ordered branch with inactive first threshold

Assume x≥y≥z and n(X)=0. Here x can exceed 1; use the different cube coordinates a,b,g,s,r,t, where
 s=1−(1−a)y,   V=1−s,   r=z/y,   t=c/s.
The constraints 0<c≤s<1 and 0<z≤y show these lie in the unit cube. Define
 c=st,   A=(1−a)c,   M=1−P(1−ac+bV+gVr),
 D=s−ac,   J=1−(1−b)Vr,   E₀=1−ac+bV−Vr.
Then E(s)=PD, E(J)=PE₀. Set L_c=n(c)=max(0,K−M/(PA)). Every low argument in (2) and (3) is at most c, so its n is at most L_c. The expression
 K+[a(v−c)L_c−M/P]/(v−ac)
is increasing in v≥c. Consequently
 n(s)≤Y=max(0,K+[a(s−c)L_c−M/P]/D),
 ψ(u)≤Z=max(0,K+[a(J−c)L_c+bV(1−r)(K+1)−M/P]/E₀).
For the latter bound use (3) at u=J in the late case. In the early case J=d, r=1, so (2) and the same increasing expression up to d suffice. The desired bound becomes
 PV[bY+grZ]≤1.                                                            (7)

Both Y and Z are nondecreasing in K. Set K=517/100 and write m=100M. Then Y is the maximum of u_i/(100 P U_i), and Z of v_j/(100 P W_j), with the following pairs:
 (u₀,U₀)=(0,1),
 (u₁,U₁)=(517PD−m,D),
 (u₂,U₂)=((517PD−m)A+a(s−c)(517PA−m),DA),
 (v₀,W₀)=(0,1),
 (v₁,W₁)=(517PE₀+617bV(1−r)P−m,E₀),
 (v₂,W₂)=((517PE₀+617bV(1−r)P−m)A+a(J−c)(517PA−m),E₀A).
All denominators are positive on the physical domain. The nine inactive-ij checks establish
 100 U_i W_j−V[b u_i W_j+gr v_j U_i]≥0
on the whole cube. This proves (7).

## 7. Branch where d bypasses c

Suppose y>x>(1−b)y and y≥z. The first two thresholds both equal X=1−y. If n(X)=0, only the last term remains. With v=(1−e)/F we have J=1−v>0, e=1−Fv, 0<v<1. By (4),
 g(1−e)n(J) ≤ g F v max(0,K+1−g(1−Fv)/(F(1−v))) ≤ 1,
using the onlytop certificate
 100(1−v)−gv[617F(1−v)−100g(1−Fv)]≥0.
This applies equally after the replacement of §4 since ψ(u)≤n(J).

In the active case n(X)>0 we have y<1. Write x=y(1−b+br), 0<r<1. In the late case put z=ys, 0<s≤1; set
 E₀=1−z+ax+by,   T=1−x+a(1−b)z,   L=x−(1−b)z.
Here T≥X and T≤c, so its low formula is active. As in §5, (3) gives
 ψ(J)≤Z=K+[aL(K−M/(pT))+b(y−z)(K+1)−M/p]/E₀.
It suffices to check
 F_K=X E₀ T [1−p((ax+by)(K−M/(pX))+gz Z)] ≥ 0.                          (8)
The omitted-late certificate does so by direct signs or reduction to the corner r=s=1. At this corner x=y=z, the two low arguments have both been taken at X, whereas (Diag) uses the larger C in the term by. Since K−M/(pX)≤K−M/(pC), (8) at the corner is at least X E₀ T times the slack in (Diag). The physical interpretation of the bypassed branch need not hold at this corner; only its polynomial value matters.

In the early case z=y and t=(u−c)/(1−a) lies in [0,byr] since d−c=(1−a)byr. Put t=byrs with 0≤s≤1, D_t=c+t, T_t=c−at≥X. The low argument is active, and (2) gives
 ψ(u)=K+[at(K−M/(pT_t))−M/p]/D_t.
The omitted-early certificate proves
 X D_t T_t [1−p((ax+by)(K−M/(pX))+gy ψ(u))] ≥ 0.
This completes all branches of (5).

## 8. Exact sign certificates and conclusion

The companion script bellam_k4_corrected_global.py is a compact reproducible certificate. Every coefficient, including all intermediates of matrix products, is a Python arbitrary-precision integer. NumPy is used only for object arrays and tensor indexing. The tests ordered-late, ordered-early, omitted-late and omitted-early clear their positive denominators as above. In the direct tests K is replaced by 517/100 and the polynomial multiplied by 100; all expressions in brackets that bound loss are nondecreasing in K at fixed physical parameters. No assumption that a newly classified active/inactive case persists under changing K is needed. Corner tests additionally use K=0.

For clarity the certificate can be checked as follows.

1. For each test, take each coordinate degree n to be the maximum across the polynomial and any auxiliary polynomial in that test. Represent an axis y by y=w/(1+w), multiplying by (1+w)^n. Thus a power coefficient i contributes binom(n−i,j−i) to coefficient j≥i. Repeat on all axes. The resulting coefficients A_j are the Bernstein coefficients times binom(n,j), independently in each axis. A nonnegative tensor proves nonnegativity on the closed box, including its boundary by continuity.
2. Split a local coordinate at its midpoint. The left tensor replaces w by w/(2+w) and multiplies by (2+w)^n. Thus its matrix has entry binom(n−i,j−i) 2^(n−j), row j≥i, column i. For the right half replace w by 1+2w, equivalently reverse both row and column order of that left matrix. Both transformations carry the same positive scale on all coefficients of a box. Cycle through the displayed coordinate order for each test, omitting an unused last axis for ordered-early and using just g,v for onlytop.
3. A leaf is direct if all its main coefficients are nonnegative. In ordered-early an alternative leaf is allowed when T−aE₀ has all coefficients nonnegative, invoking the increasing case of §5. In the two late tests, an alternative leaf is allowed only if its final two axes still touch the common corner r=s=1, meaning no left descent on either such axis. For each of those axes test
 (j+1) A_{j+1} ≤ (n−j) A_j    (0≤j<n)
with all other indices fixed, on the arrays for both K=0 and K=517/100. This says the actual Bernstein coefficients weakly decrease along the axis; by the derivative formula for Bernstein polynomials, the polynomial weakly decreases along that coordinate on the box. The same holds at the actual K by affinity. Hence its value on this box is bounded below by its value at the common corner with the other coordinates unchanged. Those values are nonnegative by (Diag) as proved in §§5 and 7. In the corner comparisons the first four coordinates a,b,g,x (or y) are in the open cube for every point actually required.
4. Recursively split any box not yet discharged. The script fails on any unresolved node at depth 36. It also checks that the sum of 2^(−depth) over the leaves of each test is 1. The exact replay counts below give leaves / maximum depth / alternative leaves:

    ordered-late       103 / 22 / 12
    ordered-early       45 / 15 /  8
    omitted-late        83 / 16 /  1
    omitted-early      180 / 16 /  0
    inactive-00          1 /  0 /  0
    inactive-01         52 / 11 /  0
    inactive-02         75 / 15 /  0
    inactive-10         62 / 10 /  0
    inactive-11        170 / 15 /  0
    inactive-12        173 / 16 /  0
    inactive-20         67 / 10 /  0
    inactive-21        133 / 15 /  0
    inactive-22        195 / 16 /  0
    onlytop             13 /  6 /  0

It follows that the canonical reserve test passes at λ=1−τ for every seller considered. Integrating the pointwise randomized bound over any independent buyer and averaging provides a deterministic reserve with welfare ratio at least τ. Combining §1 with this lower bound proves γ₄=τ. Sellers supported on fewer costs have the stronger three-cost guarantee, so the same infimum applies if “four” means “at most four”.

For a different tie rule the lower guarantee still holds, since adverse ties minimize welfare at every reserve and value. For each normalized finite adverse witness replace all buyer values v by (v−ε)⁺. At any fixed reserve profits are affine in the value with slopes equal to acceptance probabilities. Subtracting the two optimality inequalities shows that a lower value has every optimal slope at most the least optimal slope at the original higher value. Trade sets are nested, so the new loss is at least the old adverse loss minus ε, simultaneously for every reserve. At v=0 both losses are zero. First-best welfare can only decrease. Thus the upper bound on the infimum holds by ε↓0 for every rule with well-defined payoffs. This need not assert attainment for that rule.

This is a four-cost result only. It does not imply a sharp expression for five or more costs, nor does it assert uniqueness of any extremal distribution.
