# A certified lower bound of 24/29 for the unrestricted five-cost welfare guarantee

**Scope.** Computer-assisted argument, not a claim of sharpness. Model and definitions as in [the four-cost proof](../four-cost/SHARP.md), §2, with [the finite-seller canonical test](../finite-support/THEOREM.md). Assume independent nonnegative buyer and seller, finite buyer mean, positive first-best welfare and adverse ties. All masses below are actual probabilities, except where explicitly divided by a prefix mass.

## 1. Envelope and the test at a high value

Write K=24/5, τ=K/(1+K), λ=1/(1+K). By translation it suffices to take the minimum cost to be zero, reducing the benchmark by the common translated amount without changing losses. Fewer than five distinct positive-mass atoms are covered by the four-cost guarantee. Take five costs 0=c₀<c₁<⋯<c₄ with probabilities f_i and cumulative probabilities F_i. Write M=∑ f_i c_i and E(v)=∑ f_i(v−c_i)⁺. At each v before shutdown let θ_i(v) be the upper endpoint of the initial reserve interval missing the gain at positive cost c_i<v; set it to zero if empty. In particular θ_i(v)≤c_i. Normalize the canonical cumulative reserve prefix N by n=N/λ; set n to zero at nonpositive arguments. On [0,c₄], n is the nonnegative running maximum of

ψ(v)=K+[∑_{0<c_i<v} f_i(v−c_i)n(θ_i(v))−M]/E(v).

This follows from the canonical test; the continuous prefix has no endpoint atoms. In particular n≤K+1 here. Indeed, condition the seller on its first four costs. By the pointwise four-cost guarantee, the conditional distribution admits a randomized reserve meeting τ simultaneously for all buyer values. For v≤c₄ such a reserve remains feasible for the original seller: the top cost bid has no positive profit, loss is scaled by F₃ and the benchmark is no smaller than its similarly scaled counterpart. Prefix minimality gives the claimed cap. The only remaining test, after rescaling all costs and values by any tested buyer value above c₄, is

∑_{i=1}^4 f_i(1−c_i)n(θ_i(1)) ≤ 1.                                         (1)

The case when all four terms vanish is immediate.

## 2. Controlling a low prefix by its mean

For future use, replace θ_i(v) by c_i in the recursion for ψ, with the recursively constructed majorant H(c_i) in place of n(c_i). Take the positive part at each v. This gives a nondecreasing H≥n: on each interval the average of the earlier H(c_i) with weights f_i(v−c_i)⁺, including H(0)=0, is nondecreasing because the coefficients are nondecreasing in the ordered costs. For instance, differentiating this weighted average gives pairwise terms proportional to f_i f_l(c_l−c_i)(H(c_l)−H(c_i))≥0 for i<l. The term −M/E(v) is increasing too. Induction over costs proves both monotonicity and majorization, including the running maximum. Activation is at E=M/K. Between activation and any fixed c_i, within one cost interval and for u≤v, the numerator of the weighted average increases by at most H(u)[E(v)−E(u)]. Hence

H(v)−H(u) ≤ K[1−E(u)/E(v)].

Telescope from activation to c_i. There are at most i pieces; pad by zero-length pieces to i pieces. The ratios of successive gains E(u)/E(v) have product M/[K E(c_i)]. Thus AM–GM gives

n(c_i) ≤ min{K+1, i K[1−(M/(K E(c_i)))^(1/i)]⁺}.                         (2)

This formula also holds below activation with the positive-part convention.

In (1), the missed intervals are nested, so let j∈{0,1,2,3} count the initial zero n-values. Put r=4−j and q=F_j. Let s be the first active threshold. Section 3 below verifies c_j≤s<1. Put w=∑_{i≤j} f_i c_i/q, h=w/s, A=1−h, b=M/(Kq). Here w=h=0 for j=0. Since n(s)>0, E(s)/q=s−w=A s>b. By convexity E(c)/q≤A c for 0≤c≤s. For each positive cost in this prefix, (2) implies

n(c) ≤ min{K+1, (d/2)K[1−b/(A c)]⁺},   d=2,3,4 for j=1,2,3 respectively. (3)

To check it, set z=A c/b≥1 in the nontrivial case. For i=1 the ratio of the second bound in (2) to K(1−1/z) is at most 1. For i=2 use 2/(1+z^(−1/2))≤3/2 for z≤9, then (K+1)/K ≤ (3/2)(1−1/9) for z≥9. For i=3 use 3/(1+z^(−1/3)+z^(−2/3))≤2 for z≤8, then (K+1)/K ≤ 2(1−1/8) for z≥8.

For u≥s the total contribution of these costs to the shading numerator, divided by q, is at most

L(u)=(d/8) K w (A u/b−1),                                               (4)

with L=0 when j=0. Indeed, for c≥b/A, the maximum of (u−c)(c−b/A)/c² is (u−b/A)²/(4u b/A)≤(A u/b−1)/4. Apply (3), multiply by the weights f_i c_i/q, and sum. Importantly the *capped* form of (3) is retained until the final evaluation, so all earlier coefficients are ≤K+1.

## 3. Aligning bypassed costs in the upper estimate

For the high buyer partition indices 1,…,4 into consecutive blocks. Starting at index l, let m be the first maximizer of F_i(1−c_i) over i≥l; the next block starts at m+1. Block profits are weakly decreasing. All indices from l through m have the same threshold

max{0, 1−F_m(1−c_m)/F_{l−1}}.

Indeed, if l>1, a reserve below c_{l−1} allows an earlier bid at least as profitable as any in the block or beyond. Between c_{l−1} and c_l the switch is given by the displayed equality comparing the reserve with bid c_m. Every bypassed bid from l to m−1 has strictly lower profit than c_m; a reserve between such bids cannot beat c_m either. A reserve above c_m cannot miss any index in the block before shutdown. Negative thresholds in the first block give zero prefix. Ties at a single switch do not affect n. Thus j ends at a block boundary and c_j≤s<c_{j+1}.

Relabel the r active suffix indices as i=1,…,r. Let a_i=f_{j+i}/F_{j+i}, P_i=∏_{l≤i}(1−a_l), P₀=1, so P_r=q. Replace each suffix profit divided by q by its block maximum Y_i. Equivalently lower the suffix costs to C_i=1−P_i Y_i. These are strictly increasing, C₁>s, with 1>Y₁=1−s≥Y₂≥⋯≥Y_r>0. The new thresholds U_i=1−P_{i−1}Y_i are at least the original ones; within a block the first is unchanged. Thus increasing the weights and using these later thresholds only increases the high bound.

Here is the precise envelope comparison; no monotonicity of the true canonical process under cost changes is assumed. For the original n, bound each low prefix coefficient by (3) and all suffix coefficients by K+1 in ψ. Decrease M to M′, the mean after alignment; (3) remains valid with b′=M′/(Kq)≤b. This fixed-coefficient expression is nondecreasing in v by the weighted-average argument in §2; thus it bounds the running maximum wherever n>0. Lowering suffix costs to C_i adds nonnegative weight entirely at coefficient K+1, so cannot decrease the weighted average; it also increases E. Evaluate at U_i and use (4) with b′. There are no changed prefix costs or gains at s. At each U_i we obtain

n(original threshold i) ≤ K + [L(U_i)+(K+1)G_i−M′/q]/D_i,

where S_i=∑_{l<i} a_l Y_l and

U_i=1−P_{i−1}Y_i,   G_i=S_i−Y_i+P_{i−1}Y_i,   D_i=1−Y_i+S_i−w,
W_i=a_i Y_i,   S=∑ W_i,   M′=1−q(1+S−w).

Indeed G_i is the normalized aligned suffix gain at U_i, D_i=U_i−w+G_i the total gain divided by q, and q W_i the high coefficient. All D_i and M′ are strictly positive on this physical domain. The desired sufficient inequality becomes

1−qKS+∑ W_i[M′−q(K+1)G_i−q L(U_i)]/D_i ≥ 0.                             (5)

## 4. Exact certificate

Use variables a_1,…,a_r,s,Y₂/Y₁,…,Y_r/Y_{r−1}, and h only if r<4. They lie in the closed unit cube, and all Y_i are monomials times 1−s. Write K=k/t with k=24, t=5. For r=4 multiply (5) by t∏D_i. For r<4 multiply by 8t²M′∏D_i, using b′=tM′/(kq). In both cases the result is B∏D_i+∑ W_i R_i∏_{l≠i}D_l. For r=4 use

B=t−q k S,   R_i=t M′−q(k+t)G_i.

For r<4 use

B=8t M′(t−q k S),
R_i=8t M′[t M′−q(k+t)G_i]+d q w k[t M′−q k(1−h)U_i].

The attached checker builds these four polynomials exactly, proves nonnegativity on the full cubes, not only on the physical domain, and does not divide by any possibly zero boundary expression there. In each axis of degree n, a monomial x^j contributes binom(n−j,i−j) to the coefficient at index i≥j in the basis x^i(1−x)^{n−i}. Divide by binom(n,i) for the normalized Bernstein basis. Arithmetic to this point uses unbounded integers. A common positive rescaling followed by downward rounding gives integer lower coefficients of absolute value ≤2^60. Subsequent de Casteljau subdivision uses only pair sums bounded by 2^61 followed by floor division by two; every entry remains a lower bound. Fixing all Bernstein indices of the profit-ratio axes leaves lower-dimensional coefficient polynomials, all of which are certified by subdivision. Both children of every split must pass. Nonnegative coefficients suffice by nonnegativity of the Bernstein basis. No floating-point decision is used.

Run with Python 3.9+ and NumPy: python verify_24_29.py. The certified leaf counts for r=1,2,3,4 are 24, 62, 237, 2162 respectively. Together (1)–(5) prove γ₅≥24/29 for the adverse-tie guarantee and therefore for any tie rule. The argument does not identify the minimizer or prove equality with the nine-buyer upper witness.


[Standalone checker](verify_24_29.py).
