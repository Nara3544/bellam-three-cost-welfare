# Reserve-coupled deletion of seller ranks

**Statement.** For a fixed normalized finite seller under adverse welfare ties (including opt-out at zero profit), a strict canonical high-test violation at buyer value 1 must pass a new, exact rational deletion screen. It keeps the root bid and the low witness branches compatible with the same reserve interval. It improves the [signed debit-dilution screen](../debit-dilution/README.md) after clipping both upper bounds at zero, and may reject a seller even when each earlier singleton screen passes. This is a necessary condition for a strict high-score violation at 1, not a sufficient condition for violation, a proof for all high values of a fixed seller, or a global eight-cost bound.

Use seller costs $0=c_0<\cdots<c_m<1$ with positive masses $f_j$, $F_j=\sum_{i\le j}f_i$, mean $M>0$, $E(v)=\sum_i f_i(v-c_i)_+$, $W(v)=M+E(v)$, and odds $K>0$. Comparison welfare is $\tau=K/(1+K)$. Choose any nonempty set $D$ of positive cost ranks and any certified lower bound $g\le \gamma_{m+1-|D|}$, $g>\tau$. The redistribution probabilities $\pi_j$ (final law of an original unit of seller mass at $c_j$) and debits $d_j(v)=\max(v,c_j)-\int\max(v,x)\,d\pi_j(x)$ are those of [the pinned prefix redistribution lemma](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/PREFIX_REDISTRIBUTION.md). For benchmark positivity and the witness construction use [debit dilution](../debit-dilution/README.md) and [the finite-support theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/finite-support/THEOREM.md). The active branch floors $t_i$ and branch ceilings $\theta_i$ are inherited there, as is $T_{\rm lo}\ge1+\sum_i t_i$, with $h=\max_i\theta_i$. In particular $W(1)=1$, the root has weight one at 1, and the actual branch welfare $T_i\ge t_i$ is supported in $[0,\theta_i]$.

## 1. Reserve consistency and precise deletion score

For a bid rank $j\in\{-1,0,\ldots,m\}$ let $A_D(v,j)$ be the sharper pointwise decrement bound from the prefix redistribution lemma, where $j=-1$ is opt-out and $j\ge0$ means accepting exactly through cost $c_j$. Replace its bid-price tests by rank tests:
$$
  A_D(v,j)=\sum_{d\in D} f_d \left[
       \mathbf1_{j<d}(v-c_d)_+
       -\sum_{\ell>j}\pi_d(\{c_\ell\})(v-c_\ell)_+
     \right],\qquad
  P(v,j)=\frac{A_D(v,j)-(1-g)\sum_{d\in D}f_d d_d(v)}{W(v)}.
$$
After redistribution the new adverse optimal price is at most the old one, so $A_D(v,j)$ bounds the original loss minus merged loss at each single reserve $R$. This also applies when the reserve bid lies strictly between costs, and opt-out uses the rank $-1$. Apply it at reserves approaching the best welfare of the shorter seller. For the canonical buyer $Q$ from the strict normalized high violation, its best-reserve welfare ratio is $\rho<\tau$, hence
$$
 (g-\tau)T < \sup_{R\ge0}\int W(v)P(v,\mathrm{bidrank}(v,R))\,dQ(v),\quad
 T=\int W(v)\,dQ(v)=1+\sum_i T_i .
$$
Indeed each reserve gives original loss minus merged loss at most the signed score before the benchmark correction, and $W^*-W'^*=\sum_d f_d\int d_d\,dQ$. When $R\ge1$, every supported buyer opts out; $A_D(v,-1)\le0$ because all redistributed seller costs are weakly below their origins, and the signed score is nonpositive. For these reserves the averaged signed score is bounded above by zero, not necessarily equal to zero.

Partition $0\le R<1$ first into reserve cells $[c_t,c_{t+1})$ with $c_{m+1}=1$. In a cell the candidates for $v>R$ are the reserve bid with rank $t$ and profit $F_t(v-R)$, and higher posted costs with ranks $j>t$ and profit $p_j(v)=F_j(v-c_j)$. Let $P_t^*=\max_{j>t}p_j(1)$, taking $P_m^*=0$, and $B_t=1-P_t^*/F_t$. Split the closure of each cell into:
* $[c_t,\min(c_{t+1},B_t)]$ with root rank $t$;
* $[\max(c_t,B_t),c_{t+1}]$ with each higher root rank $j>t$ maximizing $p_j(1)$.

Discard reversed intervals. These labeled closed intervals $J=(t,j,L,U)$ cover every physical reserve cell and its adverse high-root bid; extra tie ranks or closed endpoints only enlarge the upper bounds. Root score in a labeled interval is exactly $P(1,j)$ when the selected physical rank is $j$.

## 2. Low branch majorant in a root reserve cell

For cap $x$, define $C_J(x)$ by maximizing $P(v,j')$ over the union of the following feasible intervals in $0\le v\le x$. For each rank it suffices that the indicated interval contains all physical values realizing that rank at a reserve with label $J$. We include closures and use weak comparisons; the value's best reserve bid need not attain all comparisons simultaneously in the closed relaxation.
* Opt-out $j'=-1$: $v\le U$.
* Reserve bid $j'=t$: $v\ge L$ and $F_t(v-L)\ge p_\ell(v)$ for all $\ell>t$. This is necessary because $R\ge L$.
* Higher cost $j'>t$: $v\ge c_{j'}$, $p_{j'}(v)\ge p_\ell(v)$ for all $\ell>t$, and $p_{j'}(v)\ge F_t(v-U)$. The last comparison is necessary because $R\le U$.

Each condition is linear in $v$, so the set for each rank is just one closed interval or empty. On either side of each seller cost $c_i$, the numerator and denominator of $P(v,j')$ are affine and the denominator is positive. The derivative of $(av+b)/(cv+d)$ has constant sign when its denominator is positive, so the exact maximum uses only the clipped interval endpoints and contained seller costs. The function $C_J(x)$ is nondecreasing because the optimizing sets expand with $x$; this does not require monotonicity of any individual signed bid-rank score.

For a single physical $R$ with label $J$, use the same label for the root and all branches. The deletion score averaged by $T$ is at most
$$
 \frac{P(1,j)+\sum_iT_i C_J(\theta_i)}{T}
 \le C_J(h)+\frac{P(1,j)-C_J(h)-\sum_i t_i[C_J(h)-C_J(\theta_i)]}{T}.
$$
The bracket can be replaced by its positive part and the denominator by $T_{\rm lo}$. Write this last upper bound as $U_J$. Combining the labeled intervals and shutdown reserves proves
$$
  g-\tau < \max(0,\max_J U_J).
$$
It is not necessary that the different low branches attain their within-interval upper bounds at the same reserve; allowing them independent choices *within that one interval* is conservative.

As an intermediate screen, ignore root/branch consistency and compute a single low bound $C_{\mathrm{all}}(x)$ over all original reserve cells, with independently maximal root score $\max_J P(1,j)$. This gives the same expression with globally maximal components. Each bound equals the max of $C(h)$ and the nonnegative-coefficient combination of root score, $C(h)$ and $C(\theta_i)$ from DEBIT_DILUTION. Thus it is monotonically increasing in each component separately. Each consistent root-cell component is no larger than the independent one. Also the unconstrained DEBIT_DILUTION score is nondecreasing and bounds $P(v,j)$ pointwise, so all intermediate components are bounded by the respective DEBIT values. Taking $\max(0,\cdot)$ for the opt-out root case preserves these comparisons after clipping the older screen to zero as well. Since $g-\tau>0$, clipping does not change exclusion.

## 3. Exact examples and replay

* Three costs: hazards $a=(328,156)/1000$, profits $Y=(713,718)/1000$, $K=113/20$, $g=67/77$ from [the pinned two-cost comparison](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/prover/PREFIX_REDUCTION.md). For each positive singleton deletion, DEBIT_DILUTION gives an upper bound larger than the gap $30/1463$. At rank 2, already the independent feasible-cut screen and hence the reserve-coupled screen equal $12420399716205507/619873028564453125<30/1463$.
* Eight costs: $a=(65,76,32,103,51,98,21)/1000$, $Y=(937,927,939,944,950,949,933)/1000$, $K=204903/45097$ and $g=231/281$. This example imports the **unrestricted** seven-cost guarantee: [the pinned seven-cost theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/seven-cost/SHARP.md) proves $\gamma_7=\gamma_D$ (statement in §1, lower-bound proof in §§3–5), and [the separate diagonal certificate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/seven-cost/DIAGONAL-LOWER.md) gives $K_D\ge231/50$. Combining them gives $g=231/281\le\gamma_7$. The diagonal certificate alone does not justify $g$ for the merged seller, which need not be on that family. Every independent feasible-cut singleton gate is greater than the gap $172257/70250000$. At rank 7 the independent score equals the old debit score, between $29/10000$ and $30/10000$, while the root-reserve-coupled score is between $22/10000$ and $23/10000$ and therefore excludes a strict violation at 1. The exact rational values are asserted in the checker.

Here $a_i=f_i/F_i$, $P_i=\prod_{j\le i}(1-a_j)$, $Y_i=(1-c_i)/P_i$ for positive ranks $i$. Replay `python3 -B verify_reserve_coupled.py` with assertions enabled. The standard-library script checks both exact examples and 2,096 reserve/threshold and 21,186 low-buyer probes. See [the independent audit](AUDIT.md) for the separate example checks. These replays are regression evidence, not a complete enumeration of seller parameters.
