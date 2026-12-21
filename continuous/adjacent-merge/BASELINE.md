# Baseline adjacent coalescence bound

Under the [adverse best-reserve convention](https://github.com/Nara3544/bellam-three-cost-welfare/blob/1df0c402e06f35e8ca4b75f5c63e80ada920e39d/continuous/ADJACENT.md), let $C$ have $k\ge2$ distinct nonnegative costs $0\le c_0<c_1<\cdots<c_{k-1}$ with positive masses $f_j$ and cumulative masses $F_j$. Let $V$ be an independent nonnegative buyer with finite mean and $D=\mathbb E\max(C,V)>0$. Denote its best-reserve adverse welfare ratio by $\rho$ and the infimum at at most $k-1$ seller costs by $\gamma_{k-1}$. If $\rho<\gamma_{k-1}$, then for **every** positive rank $j$,
$$
             \boxed{\displaystyle
 c_j-c_{j-1}\ \ge\frac{f_j}{F_j}(\gamma_{k-1}-\rho)D.}          \tag{1}
$$
This is a fixed-instance localization inequality, valid whether or not the seller is an extremizer, whether or not the buyer has finite support, and without any ordering of bid profits. Result (1) extends the top-spacing argument in the [adjacent-support gap, §1](https://github.com/Nara3544/bellam-three-cost-welfare/blob/1df0c402e06f35e8ca4b75f5c63e80ada920e39d/continuous/adjacent-gap/README.md#1-top-atom-controls) and has the same constant at the top rank. The [main note](README.md) strengthens its shift and its bound. It leaves the analytical and computational coverage questions for the eight-cost global optimum open.

For any normalized strict high failure at target $\tau<g\le\gamma_{k-1}$, let $D$ be the benchmark after normalizing the canonical one-high buyer to a probability law. The [prefix redistribution](https://github.com/Nara3544/bellam-three-cost-welfare/blob/1df0c402e06f35e8ca4b75f5c63e80ada920e39d/unified-k/wave3/teamB_localization/PREFIX_REDISTRIBUTION.md#inductive-filter) filter forces $f_j>g-\tau$ for every positive rank, so (1) gives $c_j-c_{j-1}>(g-\tau)^2D$. The [nonzero benchmark estimate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/1df0c402e06f35e8ca4b75f5c63e80ada920e39d/unified-k/eight-lab/ATTAINMENT.md#a-uniform-lower-bound-on-the-benchmark) applies to a fixed strict high failure as explained in the [main note](README.md#milestone-specialization), and implies $D>(1-\tau)^2/4$. At $\tau=204903/250000$ and $g=231/281$, this gives the baseline uniform spacing floor of approximately $4.89121\times10^{-8}$, using the [unrestricted seven-cost theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/seven-cost/SHARP.md) and its [rational lower certificate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/seven-cost/DIAGONAL-LOWER.md). This is not a floor on absolute dollar spacings before normalization.

## 1. Compare private types after a mass-preserving merge

Fix $j>0$ and put $a=c_{j-1}$, $b=c_j$, $d=b-a$, $p=F_{j-1}$, $y=f_j$, and $F=p+y$. Move all mass $y$ from $b$ to $a$ leaving all other positive ranks and masses unchanged. In the same independent coupling lower each buyer $v$ to $u=(v-\eta)_+$ where $\eta=Fd/y$. Write $L,L'$ for adverse missed positive gains in the original and merged sellers. Then for every reserve $R\ge0$ and every buyer type $v\ge0$,
$$
                         L'(R,u)\ \ge\ L(R,v)-\eta.           \tag{2}
$$
When $u\le\max(R,c_0)$, the new buyer opts out, and every label's new available gain is at least its old available gain minus $\eta$ because both type changes have that sign. This proves (2). Otherwise $u>\max(R,c_0)$ so $u=v-\eta$ and both buyers can make positive profit (use the bid $\max(R,c_0)$). The modified acceptance function differs from the original only on $[a,b)$, where its slope (acceptance probability) is $F$ instead of $p$. Everywhere else, profit lines have exactly their original price and slope.

Let $p_0$ denote the original selected price (not the prefix probability $p$).
* If $p_0<a$, its slope $s=F_C(p_0)\le p$ is unchanged; then $R<a$. The original bid at $b$ was feasible, so the old chosen line beats or ties $(v-b)F$. After lowering the buyer, the original selected price yields profit at least
  $$
           (v-b)F-\eta p=(u-a)F .
  $$
  The equality is exactly $\eta y=Fd$. This bounds the profit of every modified bid in $[a,b)$. At equality the adverse rule chooses the lower acceptance $s<F$. Among all unmodified alternatives, any line with slope larger than $s$ was weakly worse at $v$ and is strictly worse at $u<v$. Consequently the new selected rank cannot accept any originally missed label. Original labels at both $a$ and $b$ are still missed.
* If $p_0\ge b$, it remains feasible, with its original slope and original price, regardless of whether that particular line becomes negative at $u$. The modified bids in $[a,b)$ have slope $F\le F_C(p_0)$, so they do not accept more original labels than the old bid. An unmodified bid accepting more than $F_C(p_0)$ was weakly worse at $v$ and is strictly worse at $u$ than the feasible old price. Thus no originally missed label is newly accepted. The original labels from the two changed cost ranks were already covered.
* If $a\le p_0<b$, the only original missed label which might become newly accepted is the mass $y$ at $b$. Indeed $R\le p_0<b$ and the same price $p_0$ remains feasible with its acceptance increased from $p$ to $F$. For any unchanged bid $\ell\ge b$ accepting strictly more than $F$, if that candidate earns positive profit at $u$ then $u>\ell\ge b>p_0$. Its profit strictly lost relative to the original **slope-$p$** line at $p_0$ upon lowering the type from $v$ to $u$. The new slope-$F$ line at $p_0$ earns at least as much as that slope-$p$ line at $u$, so the candidate cannot win. No lower candidate can accept more than $F$. Thus all old missed labels above $b$ stay missed. Also the original optimality inequality $F(v-b)\le p(v-p_0)\le p(v-a)$ gives $y(v-b)\le p d$. Consequently $(v-b)_+\le p d/y\le\eta$, which bounds the lost gain per unit of the one originally missed label that may become accepted.

All labels which stay missed have gain drop at most $\eta$ because costs only fall and $u\ge v-\eta$. If a missed label newly trades its old gain per unit is also at most $\eta$ by the last step. The seller masses sum to one, proving (2). At the equality in the first case, choosing the smallest acceptance is what prevents the trade set from enlarging.

## 2. Aggregate

With the same reserve, integrate (2) and then take infima; the new benchmark $D'$ is at most $D$ since both types decrease. If $D'>0$, the shorter guarantee gives
$$
           (1-\rho)D-\eta\le\inf_R\mathbb E L'(R,u)
            \le(1-\gamma_{k-1})D'\le(1-\gamma_{k-1})D .
$$
Therefore $\eta\ge(\gamma_{k-1}-\rho)D$. If $D'=0$, all lowered buyer values and merged seller costs are zero. Then the original buyer is almost surely at most $\eta$ and the only original positive seller cost was the moved cost $b=d\le\eta$. Consequently $D\le\eta$ and the same conclusion holds. Dividing by $F_j/f_j$ proves (1).

This avoids a general Lipschitz assumption for a moving discrete seller at an adverse bid tie. The particular mass-preserving movement and buyer perturbation are used in the proof. The resulting inequality has no sharpness claim and does not by itself locate an extremizer tightly.

## Reproduction

Run `python3 -B verify_adjacent_merge.py`. It checks all adjacent ranks of 96 seeded sellers, with exact rational bids and 86,062 reserve/type probes between and at all relevant reserve endpoints for the displayed finite regressions. The [independent audit](AUDIT.md) supplies a second implementation, including cases with positive minimum cost. The finite regression is not the proof.
