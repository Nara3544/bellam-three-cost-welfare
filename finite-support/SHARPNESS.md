# Exact buyer support complexity for every finite number of seller costs: explicit rational sharpness examples

**Scope.** In the independent buyer-offering model of Bellam, https://arxiv.org/html/2612.03036v2#S2, the general support bound 2^(k−1) for a worst buyer of a fixed k-cost seller cannot be improved, for any k. The following rational example and proof are independent of the proof of the global k=3 guarantee, and do not determine the global welfare constant in Conjecture 8 for k≥4.

**Theorem.** For each integer k≥2 the explicit fixed seller below has a unique buyer minimizing the supremum over deterministic reserves of the expected welfare ratio under adverse ties. Its support has exactly 2^(k−1) distinct values. Even restricting to the infimum over buyers with one fewer value gives a strictly better ratio. For any other buyer tie rule with well-defined payoffs the infimum is unchanged, can be approached with the same number of values, and cannot be approached with fewer. If the infimum is attained, the attaining buyer must be the same one. For k=1 one value suffices and is necessary for a probability distribution. Buyers and costs are independent and nonnegative with finite means, a seller accepts a weakly covering bid, and welfare is the value of the final owner. All decimals in the inequalities below denote exact terminating rationals.

## 1. The seller and a bounded range of values

Fix k≥2. Set
 d₁=0,  dᵢ=1+(i−2)/k for 2≤i≤k,  D=d_k<2,
 ε=1/(100000k),  δ=(k−2)ε<0.00001,
 f₁=A=3/4,  f₂=b=1/4−δ,  fᵢ=ε for 3≤i≤k,  Fᵢ=∑_{l≤i} f_l.
In particular the masses are strictly positive, sum to one, and the mean m=∑ fᵢdᵢ lies in [1/4,1/4+δ]⊂[0.25,0.251]. Write Δᵢ(v)=fᵢ(v−dᵢ), E(v)=∑ fᵢ(v−dᵢ)⁺, W(v)=m+E(v) and L(R,v) for welfare loss at reserve R under adverse buyer ties.

We will construct a loss fraction λ in [0.12,0.13]. For v>D the first best W(v) is v. For every R≤D, bidding D yields profit v−D; the maximizing buyer's expected gains from trade are at least her profit. Thus L(R,v)≤D. For v≥32 this is strictly less than λv, since D<2. Only values up to 32 need detailed analysis, independently of k.

For dᵢ≤v≤32 set
 Tᵢ(v)=dᵢ−fᵢ(v−dᵢ)/F_{i−1},    2≤i≤k.
For every i≥3, Tᵢ(v)>d_{i−1} because 32ε/A<1/k. Whenever dᵢ<v≤32 this also gives
 (v−d_{i−1})F_{i−1}>(v−dᵢ)Fᵢ.
For 0≤R<v≤32 the buyer can make positive profit, and need consider only R and seller costs above R. On [d_{j−1},d_j) with v>d_j, only R or d_j can win, since later feasible cost bids are strictly worse than d_j. The lower bid wins under adverse ties exactly when R≤T_j(v). For a fixed positive-gain cost dᵢ, i≥2, the same analysis says it is missed precisely when R≤Tᵢ(v) before shutdown: for i≥3 and R<d_{i−1}, the bid d_{i−1} strictly beats dᵢ and all later bids; for R≥dᵢ the cost necessarily trades if R<v. For i=2 a negative T₂ gives an empty set of nonnegative R. This proves
 L(R,v)=E(v)·1_{R≥v}+∑_{i≥2: dᵢ<v} Δᵢ(v)·1_{R≤Tᵢ(v)}.                     (1)
This holds for all R≥0 and 0<v≤32. At R=v adverse ties allow shutdown and zero-gain costs contribute nothing. Loss is zero at v=0.

## 2. A positive density and a strictly positive last atom

For any λ∈[0.12,0.13], let ℓ=λm/[(1−λ)A]. Then 0<ℓ<0.051. Define N(v) for v≤D by
 N(v)=0  for v≤ℓ,
 N(v)=1−λ−λm/(Av)  for ℓ<v≤1.
On each upper interval d_j≤v≤d_{j+1}, 2≤j≤k−1, successively define
 S_j(v)=λW(v)−∑_{i=2}^j Δᵢ(v)N(Tᵢ(v)),     N(v)=1−S_j(v)/E(v).         (2)
On this interval E(v)=∑_{i=1}^j fᵢ(v−dᵢ). For i≥3 each argument lies in (d_{i−1},dᵢ], while T₂(v)≥2/3 for 1≤v≤D. Thus earlier pieces define every term. At v=d_j the new term has weight zero, so the definitions agree. In particular N is jointly continuous in λ and v. For k=2 none of the upper intervals is needed.

We claim on every upper piece that
 0<N<1,    0<N′<1,    N′′<0
with derivatives in the open interval only. This is a piecewise claim; no concavity across a join is assumed. Throughout [2/3,1] the low formula satisfies 0.8<N≤0.88, 0<N′<0.1, N′′<0 (use λ≤0.13, m≤0.251). Suppose the claim holds on the preceding upper pieces. Then on the current one
 0<S_j(v)≤λW(v)≤0.26,
since W(v)≥v, W(v)≤D<2 and
 S_j(v)≥0.12v−(0.22+δ)(v−1)>0 for 1≤v≤2.
For the derivative, with arguments suppressed,
 S_j′=λF_j−∑_{i=2}^j fᵢN(Tᵢ)+∑_{i=2}^j Δᵢ(fᵢ/F_{i−1})N′(Tᵢ).
Hence
 −0.25≤S_j′≤0.13−0.249·0.8+(0.25/3)·0.1+δε/A<0.
Here Δᵢ≤fᵢ since v≤2, dᵢ≥1; for i≥3 the input derivatives are bounded by 1. Also S_j′′>0 because each contribution
 2fᵢ(fᵢ/F_{i−1})N′(Tᵢ)−Δᵢ(fᵢ/F_{i−1})²N′′(Tᵢ)
is positive. With E≥A and 0<E′≤1 this gives
 0<N′=−S_j′/E+S_jE′/E²≤0.25/A+0.26/A²<1,
 N′′=−S_j′′/E+2S_j′E′/E²−2S_j(E′)²/E³<0.
Now N<1 by S_j>0 and N>0 by monotonicity from its positive left endpoint. This closes the induction. The same formulas show N is nonincreasing in λ, since the low formula is and each later argument Tᵢ is independent of λ. At endpoints the assertions about values follow by continuity and the strict uniform bounds.

Therefore N is continuous, strictly increasing on [ℓ,D], and N(D)<1. Take μ with μ([0,v))=N(v) for 0≤v≤D, plus the remaining mass 1−N(D)>0 at D. It has strictly positive density on each open piece of (ℓ,D), and no other atom. For 0<v≤D, (1) gives μ-expected loss E(v)(1−N(v))+∑_{i≥2:dᵢ<v}Δᵢ(v)N(Tᵢ(v)). This equals λW(v) for ℓ≤v≤D by definition and is strictly smaller for 0≤v<ℓ. The atom at D counts as shutdown for v=D.

## 3. A unique high contact without a limiting seller argument

On the compact interval D≤v≤32 define
 S(v,λ)=λv−∑_{i=2}^k Δᵢ(v)N(Tᵢ(v)).                                      (3)
For v>D this is exactly the pointwise slack in the target loss bound. At v=D it is instead the right-hand limit E(D)(1−N(D))>0, not the actual slack at D. It is jointly continuous, and increasing λ by h>0 raises S by at least hv because N is nonincreasing in λ.

At λ=0.12 and v=3 one has T₂(3)≥1/3 and N(T₂(3))≥0.88−0.12·0.251/(A/3)>0.75. Thus S(3,0.12)≤0.36−2·0.249·0.75<0.
At λ=0.13 the slack is positive everywhere on [D,32]. To see this compare the low branch to
 Φ(y)=0 for y≤1/21,     Φ(y)=7/8−1/(24y) for y>1/21.
This function is 19-Lipschitz (the maximum right derivative is 441/24), and N(y)≤Φ(y) for all y≤1 when λ=0.13 because m≥1/4. Moreover T₂(v)=(4−v)/3+δ(v−1)/A. The corresponding reference slack is
 S₀(v)=v/8−(v−1)Φ((4−v)/3)/4,
equal to 3(v−3)²/[32(4−v)] for v<27/7 and to v/8 thereafter. In particular S₀≥0, and the Lipschitz bound, b≤1/4 and N≤1 yield
 S(v,0.13)≥S₀(v)+0.005v−(19/3)δ(v−1)²−δv>0,
since (v−1)²≤32v and δ<0.00001. This estimate covers the transition through the clipped low branch and all boundaries.

The minimum of S over [D,32] is continuous and strictly increasing with λ, so it is zero at a unique λ∈(0.12,0.13). Fix that λ. Wherever T₂(v)≤ℓ, one has S(v,λ)≥(λ−δ)v>0. On the interval v>D with T₂(v)>ℓ all arguments Tᵢ are in the interior of their respective branches. The same second derivative formula as in §2 now gives S_vv>0 (the positive i=2 term suffices). Thus the nonnegative slack has exactly one zero H on [D,32]. Since S(D,λ)>0 and values ≥32 have strict slack, D<H<32. In particular T₂(H)>ℓ. All other v>D have strict slack. This simultaneously verifies the highest-buyer constraint and isolates its equality case for the stated positive rational masses.

## 4. Complete descending tree and a worst buyer

Make H the root. Every node v has one child Tᵢ(v) for each i≥2 with dᵢ<v. Every child for i≥3 lies strictly inside (d_{i−1},dᵢ); every child for i=2 lies in (ℓ,1). A child's available indices are exactly the indices smaller than i and at least 2. Thus nodes correspond to strictly decreasing words of distinct indices from {2,…,k}, including the empty word. This gives 2^(k−1) nodes. They are all distinct even when ε is very small: different final indices lie in disjoint open intervals, each Tᵢ is injective because fᵢ>0, and repeated cancellation of equal final indices reduces any alleged collision to different final indices or to H versus a descendant below D. No equality argument takes ε=0.

Assign unnormalized weight b_H=1 and, along each edge,
 b_{Tᵢ(v)}=b_v Δᵢ(v)/E(Tᵢ(v))>0.                                         (4)
Normalize to obtain an independent buyer. For each edge, the parent's shading loss and the child's shutdown loss have the same weighted amount. Formula (1) gives total loss at least
 K=∑_{edges (v,i)} b_v Δᵢ(v)
for every reserve, since 1_{R≤Tᵢ(v)}+1_{R≥Tᵢ(v)}≥1. The only additional term not paired to an edge is shutdown of H itself, which is nonnegative. At all reserves below H except the finitely many child values the loss equals K. This holds μ-almost everywhere because the only atom of μ is D, which is not a node. All buyer nodes are pointwise tight under μ by §§2–3; hence K=λ∑ b_v W(v). The deterministic best welfare ratio under adverse ties is exactly 1−λ. Conversely, averaging the pointwise loss bound against any independent buyer guarantees some deterministic reserve at least 1−λ, for every tie rule.

## 5. Uniqueness among all adverse-tie minimizers

Let G be any buyer attaining this fixed-seller infimum under adverse ties. Then its expected loss L_G(R) is ≥λ W* at every reserve. Since its μ-average is ≤λ W*, equality holds μ-almost everywhere, and pointwise equality of the average bound holds for G-almost every value. Thus G is supported on [ℓ,D]∪{H}, and L_G(D)=λ W*. The high mass γ=G({H}) must be positive: otherwise at reserve D all types are excluded whereas reserve zero gives all of them strictly positive profit.

For 0≤R≤D decompose the loss by (1):
 L_G(R)=∫_[ℓ,R] E(v)dG(v)+ ∑_{i=2}^k ∫_{v>dᵢ} Δᵢ(v)1_{R≤Tᵢ(v)}dG(v).       (5)
The first integral is zero for R<ℓ. As R↑D, all shading terms vanish in the limit, because every relevant Tᵢ(v)<dᵢ≤D; bounded convergence applies. Comparing along reserves of equality with L_G(D) gives E(D)G({D})=0. As R↓ℓ through equality reserves, all shading terms approach their values at zero because Tᵢ(v)>ℓ for every relevant pair. The only additional term against L_G(0) is E(ℓ)G({ℓ}). Since reserve zero cannot have lower loss, G({ℓ})=0 as well.

On the open interval J=(ℓ,D), L_G is constant Lebesgue-almost everywhere by the strictly positive piecewise density of μ. We claim the following equality of finite measures on J:
 E(v)dG(v) = ∑_{i=2}^k (Tᵢ)_# [Δᵢ(v)1_{v>dᵢ}dG(v)].                      (6)
Call the left and right measures P and Q. Here the pushforward means that the i-th term of Q assigns a set U the integral of Δᵢ(v) over v>dᵢ for which Tᵢ(v)∈U. Choose a dense set of equality reserves avoiding the countably many atoms of P and Q. Subtracting (5) at any two such reserves R<R′ gives 0=P((R,R′])−Q([R,R′)). Because the endpoints are not atoms, P and Q agree on these open intervals. By monotone limits from inside they agree on every open subinterval of J, hence as measures. This avoids any assumption about trade at a tie endpoint.

Every right-hand contribution for index i lands strictly in (d_{i−1},dᵢ), or (ℓ,d₂) when i=2. No interior seller cost can have a buyer atom. Descend in i from k to 2: on the i-th interval only the i-th term of (6) contributes, and it depends only on buyer values strictly above dᵢ, already determined in earlier steps. Starting from γ at H, (6) therefore forces exactly the child masses in (4) multiplied by γ, with no additional discrete or continuous component. Since E>0 on [ℓ,D], there is no undetermined zero-weight region. Normalization fixes γ. This proves uniqueness and the necessity of all 2^(k−1) points.

## 6. Support restrictions, other tie rules, and scope

For an adverse-tie sequence supported on at most n<2^(k−1) values, we may replace all types above D/f_k by zero: at reserves ≤D they always trade efficiently because v−D>(1−f_k)v. Replacement does not change their zero loss and weakly lowers the denominator; reserves above D are weakly dominated by D, which already shuts out v≤D and trades efficiently whenever v>D. Thus to maximize the minimum loss fraction over this smaller support class it suffices to consider the compact set of n weights and locations in [0,D/f_k], allowing zero weights. For fixed R the adverse loss as a function of v is upper semicontinuous: there are finitely many relevant affine-profit bids and the highest loss among maximizers is selected. The first best is continuous and ≥m>0. An infimum of upper semicontinuous functions is upper semicontinuous, so a maximizing buyer in this restricted class exists. By uniqueness it cannot match λ. This establishes a strict gap for every smaller support cap, including for approximation and for any other tie rule.

For arbitrary tie-breaking the infimum 1−λ is approached using the same number of points: lower all node values by η>0 smaller than the minimum node. For fixed R every maximizing action at the smaller value has acceptance probability at most that of any maximizing action at the original value, by adding the two affine optimality inequalities. Trade sets are nested. Thus the new loss is at least the old adverse loss minus η per normalized buyer, uniformly even across shutdown thresholds. The benchmark cannot increase. Taking η↓0 gives the result. If the infimum is attained under another rule it must be by the same buyer since the adverse best welfare is weakly lower and cannot drop below the infimum. At each child threshold R=Tᵢ(v), exact attainment requires and suffices that the child probability of staying out be at least the parent probability of taking the higher bid dᵢ. Indeed at that reserve the parent bid R and dᵢ tie, all higher bids are strictly worse, and the paired edge amounts agree by (4). All child thresholds are distinct. No further condition is needed: any unpaired shutdown decision by H only adds nonnegative loss. In particular a rule always choosing the higher profitable bid and trading on zero profit can prevent attainment.

By the separate upper-bound theorem for a fixed finite seller, the number 2^(k−1) is therefore the exact universal support requirement for worst buyers or their arbitrary-tie approximations. This says nothing about whether Bellam's proposed k-point instance achieves the worst guarantee *across sellers* when k≥4.

## Optional elementary rational checks

The mathematical proof above is self-contained. The following Python 3 standard-library checks simply verify its auxiliary rational bounds; no numerical optimization or search is required.

```python
"""Rational bounds for the explicit fixed-seller support construction."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Run without -O.")
A=F(3,4); M=F(251,1000)
b_min=F(249,1000); b_max=F(1,4)
lo,hi=F(12,100), F(13,100)
delta=eps=F(1,100000) # upper bounds on both parameters for all k>=2
assert 32*eps/A<1           # 32*actual_epsilon/A<1/k
assert hi*M/((1-hi)*A)<F(51,1000)
t=F(2,3)
assert 1-hi-hi*M/(A*t)>F(8,10)
assert hi*M/(A*t*t)<F(1,10)
assert 2*lo-(b_max*(1-lo)+delta)>0
assert hi-b_min*F(8,10)+b_max*F(1,3)*F(1,10)+delta*eps/A<0
assert b_max/A+2*hi/A**2<1
assert 1-lo-lo*M/(A/3)>F(3,4)
assert 3*lo-2*b_min*F(3,4)<0
assert F(441,24)<19
assert hi-F(1,8)-F(19,3)*delta*32-delta>0
assert 32*lo>2
print("All universal rational inequalities verified.")

```

