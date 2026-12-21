# A positive lower bound on every adjacent seller-cost spacing

Consider the [adverse best-reserve convention](https://github.com/Nara3544/bellam-three-cost-welfare/blob/1df0c402e06f35e8ca4b75f5c63e80ada920e39d/continuous/ADJACENT.md). Let $C$ have distinct nonnegative costs $0\le c_0<\cdots<c_{k-1}$, $k\ge2$, with positive masses $f_j$ and cumulative masses $F_j$. Let $V$ be independent of $C$, nonnegative, and of finite mean, with first best $D=\mathbb E\max(C,V)>0$. Write $\rho$ for this instance's best-reserve welfare ratio, and let $\gamma_{k-1}$ denote the infimum over instances with at most $k-1$ seller costs. Neither attainment, finite buyer support, nor any ordering or activation assumption on the bid profits is needed.

This note strengthens the [baseline](BASELINE.md), which extended the top-spacing argument in the [adjacent-support gap](../adjacent-gap/README.md#1-top-atom-controls). For every positive rank $j$ put $a=c_{j-1}$, $b=c_j$, $d=b-a$, $p=F_{j-1}$, $y=f_j$, and $F=F_j$. Define
$$
 s_*=\begin{cases}F_{j-2},&j\ge2,\\ 0,&j=1,\end{cases}
 \qquad \eta=\frac{F d}{F-s_*}=\frac{F_j d}{f_{j-1}+f_j}.
$$
In particular, $\eta=d$ when $j=1$. Move the seller mass $y$ to $a$. At the same reserve compare its game against the new buyer type
$$
 u = \begin{cases}v,&v\le a,\\ (v-\eta)_+,&v>a.\end{cases}
$$
For all buyer values and reserves, original raw loss minus merged raw loss is bounded by $0$ for $v\le a$, and by $\eta-yd$ for $v>a$. In particular, for any $\rho<g\le\gamma_{k-1}$ and original first best $D$,
$$
 c_j-c_{j-1}\ \ge\
 \frac{(g-\rho)D}
 {\Pr(V>a)\left[F_j/(f_{j-1}+f_j)-f_j\right]}.             \tag{1}
$$
The denominator is positive: the integrated inequality below would contradict $(g-\rho)D>0$ if $\Pr(V>a)=0$; and $F/(f_{j-1}+f_j)\ge1>y$. Replacing $\Pr(V>a)$ by $1$ still improves the baseline seller-only factor $f_j/F_j$ at every positive adjacent pair: $F/(f_{j-1}+f_j)-y<F/y$. At rank $1$ the coefficient in brackets is $1-f_1$. A zero **merged benchmark** is allowed; no shorter welfare ratio is then used.

## Proof of the sharper shift

If $v\le a$, no changed bid gives positive profit (such bids are at least $a$), and neither affected cost has positive gains. The two losses agree. For $v>a$ put $u=(v-\eta)_+$. If $u\le\max(R,c_0)$, the adverse buyer opts out in the new game, so no formerly missed label newly trades. Otherwise $u>\max(R,c_0)$, both games have a positive-profit bid, and $u=v-\eta$. It remains to compare positive-profit selections at a common reserve.

The only prices whose acceptance changes are in $[a,b)$, where it rises from $p$ to $F$. Let $p_0$ be the original chosen bid.

- If $p_0<a$, its original acceptance is at most $s_*$. This case cannot arise at rank $1$ when the original buyer makes positive profit. The bid $b$ was feasible. Since $F(\eta-d)=s_*\eta$, the unchanged bid $p_0$ earns at least
  $$
  (v-b)F-s_*\eta=(u-a)F .
  $$
  This weakly beats all modified bids, and any equality favors the lower acceptance under the adverse rule. Among all other unmodified bids, a bid with higher acceptance than $p_0$ strictly loses to it after the reduction in value. No newly traded original label is possible.
- If $p_0\ge b$, its acceptance and price are unchanged. All modified bids accept at most $F$ and therefore at most the original prefix. Every unchanged bid with larger acceptance than $p_0$ strictly loses to it after the value drop. This comparison uses the feasible original line even if its new profit is negative.
- If $a\le p_0<b$, a new successful bid accepting more than $F$ would have to be an unchanged bid $\ell\ge b$ with positive profit. Then $u>\ell>p_0$, so the stronger slope $F$ at $p_0$ earns at least as much as the original slope $p$ at $u$. The larger-slope $\ell$ already weakly lost to **that original line** at $v$, and strictly loses to it after the value drop. Hence only the moved label $b$ might newly trade. Comparing the original bid against the feasible bid $b$ gives $F(v-b)\le p(v-p_0)\le p(v-a)$, so $y(v-b)_+\le p d$.

In each of these cases, every old missed label that stays missed has gain drop at most $h=v-u$ per unit. If the moved label stays missed its improvement in cost gives the better per-unit loss drop $(h-d)_+$. If the moved label was covered already, the total decrement is at most $(1-y)h$. The only remaining case is when it newly trades; then $u>R$, $h=\eta$, and all other old missed labels have total mass $1-F$, while the moved label's old missed gain is at most $p d$. This gives total decrement at most $(1-F)\eta+p d\le\eta-yd$ since $\eta\ge d$. In all cases the asserted cap follows.

The new buyer mapping need not be monotone at $a$, but depends only on $v$, so independence is preserved and $u\le v$. For a single original buyer value $v$, let $\mathcal B(v)=\mathbb E\max(C,v)-\mathbb E\max(C',u)\ge0$. Set
$$
 A(v)=\begin{cases}
 0,&v\le a,\\
 \max\{h-y\min(d,h),\ \mathbf1_{u>0}[(1-F)h+\min(y(v-b)_+,pd)]\},&v>a,
 \end{cases}
 \qquad h=v-u.
$$
The second entry in the maximum is only needed when a moved label newly trades, which requires $u>\max(R,c_0)\ge0$; using $u>0$ yields a valid reserve-independent upper bound. Thus $A(v)$ bounds the raw decrement at each reserve and $A(v)\le(\eta-yd)\mathbf1_{v>a}$. Upon integration, taking reserve infima and using $\inf_R\mathbb E L'(R,u)\le(1-g)D'$ yields the exact necessary inequality
$$
            (g-\rho)D\le\int[A(v)-(1-g)\mathcal B(v)]\,dG(v).
$$
If $D'=0$, both new types are zero almost surely and the shorter loss comparison reads $0\le0$, so this argument remains valid without defining a shorter welfare ratio. Dropping the nonnegative debit and using the constant cap on $v>a$ prove (1).

### Optional seller-only debit

The benchmark debit has a pointwise floor. Since $\eta\ge d$, for $v>a$ the lowered type satisfies $u\le\max(a,v-d)$; for $v\le a$ the same inequality is immediate from $u=v$. Therefore
$$
 \max(b,v)-\max(a,u)\ge \max(b,v)-\max(a,v-d)=d
$$
for the moved label. All other first-best contributions weakly decrease. Thus $\mathcal B(v)\ge yd$ for every $v$ and
$$
 (g-\rho)D\le d\left\{\Pr(V>a)\left[\frac{F}{f_{j-1}+f_j}-y\right]-(1-g)y\right\}.
$$
For a strict failure the expression in braces is positive. Replacing $\Pr(V>a)$ by $1$ gives the valid seller-only coefficient $F/(f_{j-1}+f_j)-(2-g)y$ in the same inequality. This modest improvement is not needed for the numerical bound below.

## Milestone specialization

Let $\tau=204903/250000$, $g=231/281$, and $\epsilon=g-\tau=172257/70250000>0$. The lower bound $g\le\gamma_7$ uses the pinned **[unrestricted seven-cost theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/seven-cost/SHARP.md)** and its [rational lower certificate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/seven-cost/DIAGONAL-LOWER.md), not a family-only result. Consider an eight-cost strict high failure in units in which the unique buyer type above the top seller cost has value $1$. Here the buyer is the canonical finite witness from the [finite-witness theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/1df0c402e06f35e8ca4b75f5c63e80ada920e39d/finite-support/THEOREM.md), normalized to a probability law. Write $\rho<\tau$ for its ratio.

The [prefix redistribution](https://github.com/Nara3544/bellam-three-cost-welfare/blob/1df0c402e06f35e8ca4b75f5c63e80ada920e39d/unified-k/wave3/teamB_localization/PREFIX_REDISTRIBUTION.md#inductive-filter) gives $f_j>\epsilon$ for every positive rank. For the benchmark, the [nonzero benchmark estimate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/1df0c402e06f35e8ca4b75f5c63e80ada920e39d/unified-k/eight-lab/ATTAINMENT.md#a-uniform-lower-bound-on-the-benchmark) only needs one such strict witness, not an attaining limit. In detail, for the low buyer measure condition on not facing the top seller cost. Choose a reserve with original low loss at most $(1-\bar g)$ times original low benchmark, where $\tau<\bar g<g$. Indeed, for any low type $v$ at or below the top cost, no bid covering that cost earns positive profit. The raw loss at each reserve is therefore the conditional raw loss times the probability of being below the top cost. The unconditioned low benchmark is no smaller than the conditional low benchmark times that probability. The guarantee on the shorter conditional seller is at least $g$. We may take the reserve at or below the top cost since the low buyers all lie at or below that cost and higher reserves shut them all down. If there is no low buyer mass, take reserve zero. Strict failure and the unnormalized high atom of weight one imply that its raw loss exceeds $1-\tau$. For $0<e<1$, at any reserve at or below the top cost, that loss is at most $1-(1-e)\Pr(C\le e)\le e+\mathbb E C/e$. For $R\le e$ the buyer can bid $e$, and profit lower-bounds acceptance at value $1$; for $e<R$ a positive bid accepts all costs at most $e$. Taking $e=(1-\tau)/2$ gives $\mathbb E C>(1-\tau)^2/4$, hence $D>(1-\tau)^2/4$ after buyer probability normalization.

At rank $j\ge2$, both coalesced masses exceed $\epsilon$ and $F_j\le1$, so $F_j/(f_{j-1}+f_j)-f_j<1/(2\epsilon)-\epsilon$. This holds at rank $1$ as well because its coefficient is below $1$ and the common upper bound exceeds $1$. Since $\Pr(V>a)\le1$, every adjacent cost gap, in these normalized units, is strictly larger than
$$
 \frac{\epsilon(1-\tau)^2}{4[1/(2\epsilon)-\epsilon]}
 =\frac{60346079835981097041}{616875394381487750000000000}
 \;>\;\frac{97}{10^9}.
$$
This is about $9.78254\times10^{-8}$. It is a localization for any canonical strict high failure at this target, not an exclusion of all such failures or a value of $\gamma_8$.

## Reproduction

Run these commands with assertions enabled:

```sh
python3 -B verify_adjacent_merge.py
python3 -B verify_adjacent_merge_sharp.py
python3 -B audit_adjacent_merge.py
```

The refined check exercises 111,290 exact reserve/type probes; the independent [audit](AUDIT.md) also works directly in money coordinates, checks nonzero minimum seller costs and the signed debit, and constructs an exact adverse-tie seam. These are regression tests of the pointwise proof, not substitutes for it or evidence of peer review.
