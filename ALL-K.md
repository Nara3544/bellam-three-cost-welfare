# Strict separation of Bellam's equal-loss family for every finite k≥4

**Statement and scope.** Work in the model and adverse-welfare tie convention of [Bellam, arXiv:2612.03036v2](https://arxiv.org/html/2612.03036v2#A2), Appendix B. Denote by γ_k the true infimum, over k distinct nonnegative seller costs with positive probabilities and arbitrary independent nonnegative buyers of finite mean, of the supremum over deterministic reserves of the welfare ratio. Denote by ρ_k the infimum of the equalizing family described there. Precisely, use seller costs 0=c₁<c₂<…<c_k=1 and buyer values 0≤w<c₂, c₂,…,c_{k−1}, H>1, with cumulative seller probabilities
 F₁=(H−1)/(H−w),   F_i=(H−1)/(H−c_i)   (i≥2).
Use positive buyer masses equalizing the best (infimum loss) in each of the k reserve regimes. For k=2,3,4 this is the interpretation implemented by the paper's [ancillary program](https://arxiv.org/src/2612.03036v2/anc/conjecture/family.py) using left limits and a final reserve 1. We use exact mathematical left limits, not floating tolerances. Then
 γ_k < ρ_k   for each finite k≥4.
Furthermore, the restricted values ρ_k are attained and strictly decreasing for all finite k≥2. Both results admit a direct proof without computation.
This is not an assertion of a uniform-in-k gap, does not identify γ_k for k≥5, and does not determine the limiting continuous-seller guarantee.

## 1. Profit coordinates and the exact equalizer

Normalize H to 1, writing C_i=c_i/H, X=w/H, x=1−X and
 a_i=1−F_{i−1}/F_i   (2≤i≤k),   P₁=1,   P_i=∏_{ℓ=2}^i(1−a_ℓ),   p=P_k.
Then F_i=p/P_i, C₁=0, C_i=1−xP_i for i≥2. The seller masses are f₁=p and f_i=a_i F_i for i≥2. Every open-cube choice of x and the a_i gives such an instance by rescaling the top cost to 1, and conversely if w>0. Buyer values are V₁=X, V_j=C_j for 2≤j≤k−1, V_k=1. Set unnormalized masses b_k=1 and b_i>0 for i<k. Write M=∑ f_i C_i and E(v)=∑ f_i(v−C_i)⁺. In these coordinates
 M=1−p(1+x∑_{i=2}^k a_i),
 E(V_j)=p D_j,   D_j=1−x+x∑_{ℓ=2}^j a_ℓ      (1≤j<k).
For j≥2 this last identity follows by writing
 E(C_j)=∑_{ℓ≤j} f_ℓ(1−C_ℓ)−F_j(1−C_j)=p+px∑_{ℓ=2}^j a_ℓ−px.
For i≥2 the missed-gain coefficient is f_i(1−C_i)=p x a_i at the high value; for the lower value C_j, j>i, it is f_i(C_j−C_i)=p x a_i(1−P_j/P_i).

The high buyer misses cost i≥2 precisely for reserves R≤V_{i−1} before shutdown. Indeed all the bids X,C₂,…,C_k yield identical profit px; below X a lower reserve bid beats all these bids, and above X the least remaining cost bid is chosen under adverse ties until R>C_k, after which the reserve bid itself trades efficiently for R<1.

For a lower buyer C_j and i<j, i≥2, the threshold for missing cost i is
 T_{ij}=C_j−(C_j−C_i)F_i/F_{i−1}.
It lies **strictly between V_{i−1} and C_i**: as a function of the buyer value v the expression v−(v−C_i)F_i/F_{i−1} decreases strictly from C_i at v=C_i to V_{i−1} at v=1. For any v=C_j<1 the cost-bid profits (v−C_ℓ)F_ℓ=px−(1−v)F_ℓ strictly decrease for ℓ≥2. Thus for a reserve in [C_{i−1},C_i) the only comparison needed to miss i is the reserve bid versus C_i. The missed set before shutdown is the initial interval R≤T_{ij}, since the least optimal price is nondecreasing in the reserve: it either stays feasible and optimal, or is excluded by a strictly higher reserve. For i=2 the same comparison starts at reserve zero. The lowest cost C₁=0 is never missed before shutdown.

As the reserve increases past V_{i−1} up to just below V_i (for 2≤i≤k−1), every shutdown status remains constant and shading can only decrease. The same is true in the final regime V_{k−1}<R<1, with reserve C_k attaining its least loss. In the first regime 0≤R≤V₁ the left limit at V₁ is optimal. At a boundary V_j the adverse shutdown can only add loss compared with its left limit. Passing from just below V_{i−1} to just below V_i (or C_k for i=k) adds b_{i−1}pD_{i−1} in shutdown while removing precisely the shading at cost i of the high buyer and all buyers C_j with i<j<k. This proves the triangular recurrence, in descending i=k,…,2:
 q_{i−1}:=b_{i−1}D_{i−1}
   = x a_i [1+∑_{i<j<k}(1−P_j/P_i)b_j].                                (1)
If w=0, the first regime consists of reserve zero alone: the high buyer misses cost 2 there under adverse ties, whereas just below C₂ this strictly positive shading is gone and the zero-value buyer causes no shutdown loss. Other shading cannot increase. Thus equalization is impossible; the limit as w approaches zero is addressed separately below.

For parameters in the open cube, (1) determines unique positive finite masses. The minimum total unnormalized loss is L=p∑_{j<k}q_j, by considering the last regime. The retained welfare is B=1+M∑_{j<k}b_j, since first best is 1+∑ b_j(M+pD_j). Consequently the equalizer ratio is
 R_k=B/(B+L).                                                             (2)

## 2. A strictly worse buyer at each interior point with k≥4

Keep the seller unchanged and write T=T₂₃. Then X<T<C₂. Take only the part
 h=b₃ f₂(C₃−C₂)>0
of the loss removed in the i=2 transition. Replace the mass h/(pX) at X by mass h/(pT) at T. The remaining mass at X is positive, because the high buyer alone contributes p x a₂>0 in (1). Types X and T have no shading loss, only shutdown. Under this change the shutdown loss declines by exactly h on [X,T) and is unchanged elsewhere.

For X<R<T the original equalizer has loss at least L+h: the shutdown pattern is the one just below C₂, but at least the shading term h from buyer C₃ is still present. At R=X the same argument applies, since the adverse tie shuts X down and the C₃ shading persists. Thus the modified loss is still ≥L at every reserve and exactly L in the final regime. Its first-best total is strictly smaller by M h(1/X−1/T)/p>0, since the moved type's weighted gains are unchanged. Hence its **best welfare ratio is strictly smaller than R_k**, even after normalizing total mass to 1.

## 3. No escape through a singular boundary

Pointwise strict improvement alone would not imply a strict inequality of infima. Fix k. On the open cube, because D_j≥x a_i whenever j>i, (1) gives
 x a_i ≤ q_{i−1} ≤ x a_i + ∑_{i<j<k} q_j.
Downward induction bounds ∑q_j by 2^{k−1} x∑a_i, uniformly for this fixed k. For example, replacing the displayed sum by all later q's bounds each accumulated tail by twice the next tail plus x a_i. In particular L is uniformly bounded, tends to zero if x∑a_i→0, and also tends to zero if p→0. Since B≥1 any such boundary has ratio tending to 1.

Consider next a convergent sequence with x→1, p→p₀>0 and at least one limiting a_i>0. Let i be the first such index. Then D_{i−1}→0 but q_{i−1}≥x a_i is bounded away from zero. Thus b_{i−1}→∞. At this boundary M tends to a strictly positive value: the limiting mass f_i=a_i p/P_i>0 is on the positive limiting cost C_i=1−P_i>0. Therefore B→∞ and (2) again tends to 1.

On every remaining relevant boundary 0<x<1, p>0 and all D_j≥1−x>0. The formulas extend continuously. Every a_i=0 makes q_{i−1}=b_{i−1}=0, so delete that zero-mass seller cost and the corresponding preceding buyer. This contracts (1)–(2) exactly to the equalizer with that coordinate deleted. Explicitly, if the positive indices are i₁<…<i_{m−1}, keep a_{i_r} and b_{i_r−1} as new coordinate a'_{r+1} and mass b'_r. Between consecutive positive coordinates all P and partial sums are constant. For a term b_{i_s−1} after index i_r the new ratio P'_s/P'_{r+1} equals P_{i_s−1}/P_{i_r}; if s=r+1 the factor equals zero regardless of any gap between consecutive positive indices, so the strict summation indices in (1) are preserved. The D's, p and M also agree. Thus the limiting ratio is exactly an interior equalizer ratio R_m for 2≤m≤k.

Since open-cube ratios are less than 1, a sequence tending to ρ_k has, by compactness, a subsequence converging to parameters of the last kind (possibly interior). It follows that **ρ_k is realized as an interior equalizer ratio R_m for some m≤k**.

## 4. The restricted optimum is attained and strictly decreasing in k

Here is a refinement that applies to the **original equalizer**, without adding the extra buyer type of §2. At each interior point with m≥2 costs, one can split its first positive coordinate and strictly reduce the equalizer ratio using m+1 costs. In this paragraph m replaces k in (1). Define
 η_i=1+∑_{i<j<m}(1−P_j/P_i)b_j,     Z=∑_{2≤j<m}(P_j/P₂)b_j,
so b_{i−1}=x a_i η_i/D_{i−1}. Since P_i is decreasing, η_i≤η₂ for i≥2. Terms dropped from the defining sum are nonnegative, and each remaining factor 1−P_j/P_i is no larger than 1−P_j/P₂. Since D_j≥X, this gives
 X Z ≤ x η₂ ∑_{j=2}^{m−1} a_{j+1} P_j/P₂
     = x η₂ (1−P_m/P₂) < x η₂.                                           (3)
The equality telescopes by P_j a_{j+1}=P_j−P_{j+1}. Empty sums cover m=2, where Z=0.

Split A=a₂ into u+v=A, with u,v>0, keeping x fixed and taking new coordinates u,v,a₃,…,a_m. Write C=X+xu. Choose u sufficiently small to retain C Z<x η₂ by (3). For example, one may take any 0<u<A with u Z<η₂ P_m/P₂.

For the new equalizer the old lower masses b_j for 2≤j<m become b'_{j+1}=b_j exactly: D'_{j+1}=D_j and P'_{j+1}/P'_{i+1}=P_j/P_i for j≥i≥2. Thus all relevant terms of the descending induction (1) agree. For the new indices 3 and 2 we get η'₃=η₂ and η'₂=η₂+v Z, since P'_{j+1}/P'₂=(1−v)P_j/P₂ for j≥2 and the j=2 term of 1−P_j/P₂ vanishes. Hence
 b'₂=xvη₂/C,    b'₁=xu(η₂+vZ)/X.
The change in total lower mass is
 b'₁+b'₂−b₁ = (xuv/X)[Z−xη₂/C] < 0.
The change in ∑q_j is xuv Z≥0. Moreover p increases strictly, since the factor 1−A is replaced by (1−u)(1−v)=1−A+uv. The sum of all coordinates a_i is unchanged, so M decreases strictly. Thus B decreases, L increases, and the new equalizer ratio is strictly smaller.

Apply this split to the m from §3. If m<k, repeat until there are k costs, yielding an interior k-cost point strictly below ρ_k, impossible. Consequently every ρ_k is attained at an interior k-cost equalizer, and one split of that minimizer proves ρ_{k+1}<ρ_k for every k≥2. This strict monotonicity concerns the restricted family, not the true guarantees γ_k.

## 5. Strict separation of the infima

Fix k≥4. At an interior minimizing k-cost equalizer, apply §2 to obtain a genuine k-cost witness with strictly smaller best ratio. This gives γ_k<ρ_k. In particular the strictness survives optimization and does not require changing the seller, inserting zero-probability costs, or passing to a limit of sellers.

The strict separation from the stated adverse-tie equalizer benchmark also holds for the true infimum under any tie rule with well-defined welfare. For a finite strict adverse witness, lower all buyer values by δ, flooring at zero. At any reserve, comparing the two affine optimality inequalities shows every optimizer at a lower value has acceptance probability at most that of the least-acceptance optimizer at the original value. Trade sets are nested. The new loss is at least the old adverse loss minus δ per unit buyer mass, uniformly over reserves, and first-best welfare cannot increase. Thus a strict separation from the stated benchmark survives. No assumption is made that a favorable-tie version of the restricted equalizer has the same attained ratio.

