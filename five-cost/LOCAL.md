# Five costs: from the active contact box to the diagonal

This is a **local** lemma for [the localization argument](LOCALIZATION.md), in the model of [the preliminary bound](LOWER.md). It neither presupposes that every finite optimum has equal revenues nor proves the diagonal optimization by itself.

## 1. Exact scope and conclusion

Take
$$
 \frac{24}5\le K\le\frac{490502}{100000},\quad
 a_1,s\in[1/16,1/8],\quad a_2,a_3,a_4\in[1/16,3/16],\quad
 R_1,R_2,R_3\in[63/64,1].
$$
For a high buyer of value 1, use the ordered contact parameters
$$
 P_0=1,\quad P_i=\prod_{j=1}^i(1-a_j),\quad q=P_4,\quad
 Y_1=1-s,\quad Y_{i+1}=R_iY_i,\quad W_i=a_iY_i.
$$
There are five costs, zero with mass $q$ and $c_i=1-P_iY_i$ with mass $f_i=q a_i/P_i$ for $1\le i\le4$. Thus $F(c_i)=q/P_i$. Set
$$
 U_i=1-P_{i-1}Y_i,\quad d=\frac Mq=\sum_{i=1}^4a_i(1/P_i-Y_i),
 \qquad D_i=1-Y_i+\sum_{j<i}W_j.
$$
Here $M$ is the seller mean, $E(v)=\sum f_j(v-c_j)^+$ includes the zero cost, and $E(U_i)=qD_i$. Write $n$ for the true canonical prefix divided by $\lambda=1/(1+K)$ and
$$
 S=q\sum_{i=1}^4 W_i n(U_i).
$$
In this note $S$ denotes the high-test score, not a partial sum of the $W_i$.

**Lemma.** On the closed active domain $Ks\ge d$, if $S\ge1$ at any such point, then for the **same $K$ and $a_i$** there exists a point of at least that score with $R_1=R_2=R_3=1$, still in the box and still active. If the original point is off the diagonal, the diagonal score can be taken *strictly larger*. The switch $s$ may change. In particular, a strict high-test violation implies a strict diagonal violation. If the entire diagonal satisfies $S\le1$, every equality point of this active box is diagonal.

Localization only needs $Ks>d$, but the closed domain matters for maximizing. For fixed $K$ and $a_i$, increasing any single $R_m$ weakly decreases $d$ and strictly raises $Ks-d$. Increasing $s$ also strictly raises $Ks-d$ because
$$
 \partial_s(Ks-d)=K-\sum_i W_i/(1-s)
           \ge K-\sum_i a_i>0.
$$
Hence small positive coordinate steps, when within the box, preserve activity even on $Ks=d$.

## 2. The raw prefix is increasing through the last high cutoff

For every $c_j<v\le1$, the missed-cost threshold is
$$
 t_j(v)=c_j-\frac{a_j}{1-a_j}(v-c_j)\in[U_j,c_j).
$$
Indeed the high node profits are $qY_j$, nonincreasing from $q$ at zero. Lower buyers subtract $(1-v)F(c_j)$, preserving this order. On the preceding cost step compare the bid at the reserve with bidding $c_j$; at earlier reserves the preceding node weakly beats $c_j$ and all later nodes. At equalities the buyer chooses the lesser acceptance. This remains valid when $U_i=c_{i-1}$. In particular $t_i(1)=U_i$, so $S$ is exactly the high-test left side. Since $U_1=s$ and $s<c_1$, activation for $Ks\ge d$ is at $d/K\le s$.

On $c_{i-1}\le v\le c_i$ write $x=(v-U_i)/P_{i-1}$, taking $c_0=0$. Put
$$
 H_{ij}=\prod_{j<l<i}(1-a_l),\qquad
 G_{ij}(x)=Y_j-H_{ij}(Y_i-x)\quad(j<i).
$$
Then $E(v)/q=D_i+x=:D$, $(v-c_j)/P_j=G_{ij}(x)$, and
$$
 t_j(v)=U_j+P_{j-1}a_j H_{ij}(Y_i-x).
$$
Terms of zero gain are interpreted as zero. For $s\le v\le U_4$ the raw canonical equation is
$$
 n(v)=K+\frac{\sum_{j<i}a_j G_{ij}(x)n(t_j(v))-d}{D}.              \tag{1}
$$
We verify it agrees with the running maximum. On $[s,c_1]$ it is $K-d/v$, increasing with $n'(v)\le K/v$. Inductively assume increasingness through $c_{i-1}$ and $0\le n'(u)\le K F(u)/E(u)$ a.e. on the already treated positive region. The next raw segment joins continuously at $c_{i-1}$ by zero entry weight and continuity of earlier thresholds. It is absolutely continuous there (including any endpoints); the child maps are affine of negative nonzero slope.

Holding child values fixed, the weighted average in (1) without the $-d/D$ term has nonnegative derivative. In fact include the zero-cost weight and coefficient zero; the remaining coefficients $n(t_j(v))$ are nondecreasing in $j$ because $t_j(v)\in[c_{j-1},c_j]$. The derivative's numerator in unnormalized weights is the sum over pairs $j<l$ of $f_j f_l(c_l-c_j)$ times the difference of their coefficients (later minus earlier). For the variation of those coefficients use
$$
 n'(t_j(v))\le \frac{K}{P_{j-1}D_j},
$$
since $t_j(v)\ge U_j$ and $t_j(v)<c_j$ except at entry. It follows that a.e.
$$
 P_{i-1} D^2 n'(v)\ \ge\
 d-KD\sum_{j<i}H_{ij}a_j^2G_{ij}(x)/D_j.                             \tag{2}
$$
This is a bound for the derivative of the **raw** segment. All $G_{ij}(x)$ and $D$ are nonnegative and increasing in $x$ on that segment. The checker verifies that the right side of (2) is strictly positive at $x=W_i$ for $i=2,3$ (price $c_i$) and at $x=0$ for $i=4$ (price $U_4$). This proves increasingness through the required segment, even when the final segment has zero length. For the inductive upper bound, use the first derivative of (1), drop the nonpositive child-variation terms, and use that each child coefficient is at most the now increasing $n(v)$. This yields
$$
 E(v)n'(v)\le [K-n(v)]F(v)+\sum_{j<i} f_j n(t_j(v))\le K F(v).
$$
Thus the induction closes. Below $s$ only the clipped first expression is needed. The running maximum introduces no extra branch in (1) anywhere used here. In particular, within the closed active domain the score is given by a rational expression with strictly positive denominators, including at $Ks=d$.

## 3. A derivative disjunction suffices

The checker certifies for every point of the closed active domain at least one of
$$
 S<1,\qquad
 \min_{1\le m\le3}\partial_{R_m} S>0,\qquad
 s<1/8\ \text{ and }\ \partial_s S>0.                               \tag{3}
$$
These are derivatives of the rational expression obtained from (1); at a boundary only feasible directions are used. In particular there is **no** assertion of positive separate partial derivatives everywhere.

Fix $K,a_i$ and maximize $S$ over the compact active subset of the remaining four coordinates, assumed nonempty. If the maximum is at least 1, a maximizing point cannot have the last property of (3), because $s$ could then be raised while remaining feasible. Therefore all $R_m$ derivatives are strictly positive. Every $R_m$ must already equal 1, or increasing it is feasible and strictly improves the score. This proves the lemma, including strict improvement from an off-diagonal point of score at least 1. No choice of a finite step uniform over boundary points is required.

## 4. Replaying the finite certificate

Compile [verify_local.cpp](verify_local.cpp) using a C++20 compiler with signed 128-bit integer support on a 64-bit Linux system:
```sh
g++ -std=c++20 -O3 -fsanitize=undefined -fno-sanitize-recover=all verify_local.cpp -o verify_local
./verify_local
```

SHA-256 of the source: `dec7416e8a4dcec976636bbf453c7e8ab1c0a9a800aaaff5843729ba6bd940ae`. Replay visits 875,733 boxes to maximum depth 30; the 437,867 leaves consist of 0 inactive-only, 14,973 strict-score, and 422,894 derivative leaves. The remaining printed counts concern unresolved parent boxes that were subsequently split. The test never needs a solver, samples or a stored certificate.

The checker computes closed interval enclosures on the grid $2^{-40}$ using integer arithmetic. Shifts for products round down in C++20; adding $2^{40}-1$ before a shift rounds up, including for negative products. Reciprocals have positive denominators checked by assertions. Stored endpoints have absolute value at most $2^{59}$ by the narrowing check; their pair sums and differences fit in signed 64-bit integers, and their products and rounding offsets fit in signed 128 bits. The two rational endpoints of $K$ are rounded outward once. All actual box splits are dyadic, covering both closed children, with a depth guard that aborts rather than accepting an undecided box. A point with $Ks=d$ is never excluded by the strict inactive check.

For matching the code, indices of positive nodes start at zero in the arrays. The code's arrays `U,b,H,G,J` store respectively $D_i,W_i,H_{ij},G_{ij}(0),H_{ij}Y_i$, not the price $U_i$. The factored recurrence for the gap evaluates
$$
 G_{ij}(0)=Y_j\left(1-H_{ij}\prod_{m=j}^{i-1}R_m\right).
$$
The regularity test implements (2) at the stated upper endpoints. Starting with $x=0$ for each high cutoff, the routine `rec` evaluates (1) recursively, using child coordinate $a_jH_{ij}(Y_i-x)$ on row $j$. The row index strictly decreases. At $v=c_{i-1}$ one child may enter with zero weight; its argument is then $c_{i-1}$ on a smaller row and the denominator is positive, so the same rational formula works without a singular branch.

The four derivative coordinates are $R_1,R_2,R_3,s$. For a ratio derivative, $\partial_{R_m}Y_i=\mathbf1_{m<i}Y_i/R_m$ and
$$
 \partial_{R_m}D_i=\mathbf1_{m<i}\left(-Y_i+\sum_{m<j<i}W_j\right)/R_m,
 \qquad \partial_{R_m}d=-\sum_{i>m}W_i/R_m .
$$
For the last coordinate, $\partial_sY_i=-Y_i/(1-s)$, $\partial_sD_i=(1-D_i)/(1-s)$ and $\partial_s d=\sum_i W_i/(1-s)$. Child coordinates and $G_{ij}(x)$ use these same derivatives and the derivative of their incoming $x$. If the quotient in (1) is $A/D$, its derivative is $(A'-(A/D)D')/D$. The nonnegative clipping in the returned **value enclosure** is only interval tightening: for every active point (1) is nonnegative at every queried argument by §2. The derivative is always that of the raw rational function, not a differentiated clipping. Finally the score partials are tested after dividing by $q>0$, which is constant in those four directions. Strict lower bounds are required for the asserted derivatives, and a strict upper bound is required for the direct score exclusion. ∎
