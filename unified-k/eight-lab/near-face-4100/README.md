# Eight-cost diagonal near-face bounds by counting path lengths

**Result.** Let $a=(a_1,\ldots,a_7)\in(0,1)^7$ be the hazards and $x=1/(1+r)$ with $r>0$ the switch parameter of the true equal-profit threshold-tree family with eight seller costs. Put $A=\sum_i a_i$. At any global minimizer **within this family** with welfare below $204903/250000$, every hazard satisfies
$$
a_i>\frac1{4100}\qquad\text{and}\qquad a_i>\frac{A}{1500}.
$$
This is a necessary condition on a hypothetical minimizing diagonal, not a claim that such a minimizer exists below the milestone. It does not imply a pointwise exclusion for arbitrary parameters, a global bound over the diagonal family, or a bound for unrestricted sellers.

We use the [pinned scalar localization, §10](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/DIAG_STATIONARY.md#10-scalar-restrictions-using-the-tree-flow) for $177/512\le A\le403/512$ and $r>19/1000$ at such a point. [Interior attainment and strict activation](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md) give $d<Kr$ there, with $q=\prod_i(1-a_i)$, $d=(1+r)(1/q-1)-A$, and instance-specific odds $K=B/L$. Here $B,L$ are the retained welfare and lost gains before normalization. The comparison odds are $K_*=204903/45097$. The proof uses the arbitrary-index deletion in [the pinned face argument](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/DIAG_NEAR_FACE.md#1-which-limit-tree-deletion-preserves-arbitrary-index), and the unconditional [seven-cost diagonal floor $231/50$](../../../seven-cost/DIAGONAL-LOWER.md).

## 1. Tree and path derivative

Vary one hazard, of rank $k$, along $t\in[0,t_1]$, from zero to its original value, keeping all other hazards and $r$ fixed. For a nonroot node of rank $j$ and offset $z$, write $D=r+\sum_{i<j}a_i+z$ for its gain denominator. Its normalized incoming gain is $W_v=w_vD_v$, where $w_v$ is its tree weight. The root child of rank $j$ has $z=0$ and incoming gain $a_j$; normalized gain totals are $G=\sum_vW_v$, $H=\sum_v W_v/D_v$. Thus $L=qxG$ and $B=1+MH$, where $M=1-q(1+xA)=qxd$. For clarity, all sums over nodes exclude the root.

The tree follows decreasing ranks. A later edge from a parent at rank $j$ to a lower rank $i$ has child offset $a_i P(1-z)$, with $P=\prod_{i<u<j}(1-a_u)$, and factor
$$
J_i=\frac{a_i[1-P(1-z)]}{D_{\rm parent}}
$$
in the product for the child's incoming gain. This recurrence is the normalized monetary-tree recurrence of [TRUE-RADIAL §2](../../../continuous/rate/TRUE-RADIAL.md#2-the-loss-contacts-and-pole-order). Since $1-P(1-z)\le z+\sum_{i<u<j}a_u$, we have $0\le J_i\le a_i$. The offset of a rank-$j$ node depends only on hazards of rank at least $j$. In every child-offset product the factors use disjoint rank sets and have values in $[0,1]$, so induction gives $|z_v'|\le1$. The prefix sum in $D_v$ and its offset also use disjoint ranks, hence $|D_v'|\le1$. A prime denotes differentiation in $t$.

For a lower edge with gain $g_i=a_i[1-P(1-z)]$, $J_i'=(g_i'-J_iD_{\rm parent}')/D_{\rm parent}$. If $k=i$, then $g_i'=g_i/a_i$ with the divided expression interpreted as $1-P(1-z)$ (including $t=0$), and $D_{\rm parent}'=1$; it follows that $0\le J_i'\le1$ since $a_i\le D_{\rm parent}$ and $1-P(1-z)\le D_{\rm parent}$. If $k<j$ and $k\ne i$, then $D_{\rm parent}'=1$ and $g_i',J_i\in[0,a_i]$. If $k\ge j$, the numerator of $J_i'$ is $(a_iP-J_i)z'$, again of magnitude at most $a_i$. Thus whenever $r\ge R>0$,
$$
|J_i'|\le\mathbf 1_{i=k}+a_i/R.
$$
The first factor of a path is just the root incoming gain $a_j$ and has derivative exactly $\mathbf 1_{j=k}$.

## 2. A sharper sum over paths

Fix a slab $[\underline A,\overline A]$ for the **original** total hazard $A$, so that during the transport the sum of the hazards never exceeds $\overline A$. Each nonempty rank subset corresponds to at most one path. Product differentiation without dividing by a hazard shows that indicator contributions to $\sum_v|W_v'|$ total at most $\prod_{i\ne k}(1+a_i)\le(1+\overline A/6)^6$. A path with $m$ ranks has exactly $m-1$ nonroot factors, and its other contributions are at most $(m-1)\prod_{i\in S}a_i/R$. Consequently
$$
\sum_v|W_v'|\le V:=
(1+\overline A/6)^6+\frac1R\sum_{m=2}^7(m-1)\binom7m(\overline A/7)^m.
$$
For completeness, the symmetric-sum inequality used here is $e_m(a)\le\binom7m(A/7)^m$. Averaging two coordinates at fixed total increases their product and leaves their sum unchanged. Every $e_m$ is a sum of a term independent of the pair, a term proportional to that sum, and a term proportional to that product, with nonnegative coefficients. Averaging a current maximum and minimum repeatedly decreases the sum of squared deviations from the mean by half the squared range. The range therefore tends to zero, proving the inequality by continuity. Replacing $A$ by the slab upper endpoint only increases the bound. This retains the exact factor $m-1$ rather than charging once for every pair of ranks.

Two useful upper bounds for $G$ are the product sum over all nonempty rank subsets and the prefix gain estimate of FAMILY-INTERIOR §1, respectively. The latter gives $G\le A+(A^2-\sum_i a_i^2)/4\le A+(3/14)A^2$. Thus along the segment,
$$
G\le U:=\min\bigl\{(1+\overline A/7)^7-1,\ \overline A+(3/14)\overline A^2\bigr\}.
$$

## 3. Transport of the face margin

At the original point, AM–GM gives $1/q\ge P_0=(1-\underline A/7)^{-7}$. Strict activation $d<Kr<K_*r$ rearranges to
$$
(K_*+1-1/q)r>1/q-1-A>0.
$$
The last positivity follows from $\prod_i(1-a_i)^{-1}>1+A$. Thus the rearranged coefficient is positive and at most $K_*+1-P_0$. We may use the lower bound
$$
R=\max\left\{\frac{19}{1000},\frac{P_0-1-\overline A}{K_*+1-P_0}\right\}
$$
for the constant $r$ throughout transport; the checker verifies that its written denominator is positive.

Since $q'\le0$ and $M'=\frac{q}{1-t}[1-x+x(A+t)]\ge0$, strict activation at $t_1$ implies $0\le M(t)\le K_* r q(t)x$ on the whole segment. Set $Y=B-K_*L$. In differentiating $Y$, the terms $M'H$ and $-K_*q'xG$ are nonnegative. The coefficient of each $W_v'$ is $M/D_v-K_*qx$ in $[-K_*qx,0]$, and the remaining denominator derivative is bounded below by $-K_*qx\,W_v/R$ because $D_v\ge r\ge R$ and $|D'_v|\le1$. Hence $Y'\ge-K_*q(t)x(V+U/R)\ge-K_*q(0)x(V+U/R)$.

Exactly one hazard is removed at $t=0$; all surviving hazards are positive and deleting the zero-gain branch preserves $B,L$ at the same $x$. The seven-cost floor and the root gains alone yield
$$
Y(0)\ge (231/50-K_*)q(0)x(A-t_1).
$$
If $t_1\le\varepsilon$, integrating the derivative lower bound and dividing by positive $q(0)x$ therefore gives
$$
\frac{Y(t_1)}{q(0)x}\ge
(231/50-K_*)(\underline A-\varepsilon)
-K_*\varepsilon(V+U/R).
$$
The lower bound is decreasing in $\varepsilon$. Use $\varepsilon=1/4100$ in each of 1,808 adjacent closed slabs of width $1/4096$. For the proportional claim, a hazard at most $A/1500$ is at most $\varepsilon=\overline A/1500$; use 226 adjacent closed slabs of width $1/512$. Both families cover $[177/512,403/512]$ including their shared endpoints. The respective rational lower bounds are strictly greater than $6/100000$ and $82/100000$ on every slab. Either conclusion contradicts $Y(t_1)<0$ at the putative point. The coordinate $k$ was arbitrary.

## Replay

Run from this directory with Python 3 and assertions enabled:

~~~sh
python3 -B verify_near_face_4100.py
~~~

The checker uses only the standard library. It implements the two rational slab inequalities, not a search or a proof of the full welfare problem. The [independent audit](AUDIT.md) describes the dependency replays and scope.
