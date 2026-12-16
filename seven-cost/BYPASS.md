# Seven costs: no all-active bypass

**Result.** In the adverse-tie true-welfare model with seven seller costs, scale a tested high value to 1 and shift the seller minimum to zero (using the shifted mean). Write $K_+=462573/100000$. For every $0<K\le K_+$, the normalized high score is at most 1 whenever every high threshold is active and the high buyer bypasses a positive cost. An explicit rational seven-cost witness has best-reserve welfare ratio strictly between 0.82224527686 and 0.82224527687 and strictly less than $K_+/(1+K_+)$. This does **not** identify the unrestricted seven-cost guarantee. The exclusion applies at this witness and at any smaller proposed threshold.

## 1. Block parameterization and pooling

Use the [canonical finite test](../finite-support/THEOREM.md), $n=N/\lambda$, $\lambda=1/(1+K)$. Costs $0=c_0<\cdots<c_6<1$ have masses $f_j>0$ and CDF levels $F_j$. Set $q=f_0$. For seller mean $M$ and gains $E(v)=\sum f_j(v-c_j)^+$, through $c_6$ the prefix $n$ is the nonnegative running maximum of
$$
 K+\frac{\sum_{0<c_j<v} f_j(v-c_j)n(\theta_j(v))-M}{E(v)}.
$$
It is at most $K+1$, by conditioning away the highest cost and applying the [six-cost theorem](../six-cost/README.md), exactly as in the [previous bypass proof](../six-cost/BYPASS.md). The score is $\sum f_j(1-c_j)n(\theta_j(1))$ over positive costs only.

Starting at the first positive cost, select the **first** index attaining the maximum of $(1-c_j)F_j$ over the remaining suffix; put all indices through it in one block and repeat. A bypass means some block has length greater than 1. Index blocks from 1 to $r\le5$, with respective lengths $m_i$, block-end CDFs $F_i^*$, $F_0^*=q$ and endpoint high profits $qY_i$. The common cutoff within block $i$ is $U_i=1-p_{i-1}Y_i$ where $p_i=q/F_i^*$. Indeed lower reserves admit the preceding endpoint bid or the reserve itself on its step; after the crossing, bids before this block endpoint in the block earn strictly less and are never selected. See the previous bypass proof for the full comparison. For the first block a nonpositive crossing would give an inactive term, excluded. Hence $1>Y_1\ge\cdots\ge Y_r>0$. The last cost of block $i$ is $1-p_iY_i\le U_{i+1}$ whenever $i<r$; all its costs exceed $U_i$.

Define
$$
 a_i=1-(p_i/p_{i-1})^{1/m_i},\quad W_i=m_i a_i Y_i,\quad
 D_i=1-Y_i+\sum_{l<i}W_l,\quad G_i=D_i-U_i,
 \qquad M'=1-q(1+\sum_i W_i).
$$
**Pooled gain.** Actual block gain at 1 divided by $q$ is at most $W_i$. Each index $j$ in the block contributes at most $(1-F_{j-1}/F_j)Y_i$. The product of the $F_{j-1}/F_j$ over the block is $(1-a_i)^{m_i}$, so AM–GM proves the bound. Block mass and the block-end cost stay fixed. The bound is realizable in this bookkeeping by equal CDF ratios within each block and all node profits $qY_i$, hence $0<M'\le M$.

At $U_i$, only preceding blocks and cost zero have positive gains. Replacing preceding block gains at 1 by the pooled bounds increases gains at $U_i$ by exactly the same amounts, since block masses are unchanged and all their costs are at most $U_i$. The enlarged total gain is $qD_i$, including zero; the enlarged gain from positive costs is $qG_i$. The total increase is bounded by $M-M'$. These are bounds on the **original** score, not monotonicity claims for the prefix of a different seller.

## 2. A capped comparison

Assign fixed shading coefficients to positive costs in nondecreasing order, between zero and $K_++1$, each dominating $n(c_j)$ if its cost occurs in the evaluation. Assign zero to cost zero. With these coefficients and $K_+$ the raw upper formula is nondecreasing in $v$: differentiate on each step, where each pair contributes $f_j f_l(c_l-c_j)$ times the later-minus-earlier coefficient to the weighted-average derivative numerator, and $-M/E$ is increasing. Thus it bounds the running envelope at every active evaluation. We use coefficients constant within each block.

After pooling at $U_i$ the denominator increases by $\delta\le M-M'$, and the numerator above the constant $K_+$ increases by at least $\delta$ because coefficients are nonnegative. This bounds the true, capped $n(U_i)$ from above even when different blocks use different coefficients: if the old raw estimate is $K_++b$, its new offset is at least a weighted average of $b$ and 1. The true offset is at most both $b$ and 1. This avoids assuming that lowering a cost with a small coefficient necessarily increases an uncapped weighted average.

First take all positive coefficients $K_++1$. Then
$$
 n(U_i)\le H_i=K_++\frac{(K_++1)G_i-M'/q}{D_i}.
$$
For $r=5$ improve the bound for $i=4,5$. The first two blocks have costs at most $U_3$, so all their coefficients can use $\min(K_++1,H_3)$; all other positive costs retain $K_++1$. In the pooled estimate for $i=4,5$ the normalized contribution of the first two blocks is
$$
 g_i=W_1+W_2-(1-p_2)\left(\prod_{l=3}^{i-1}(1-a_l)^{m_l}\right)Y_i\ge0.
$$
Consequently $n(U_i)\le H_i-(K_++1-H_3)g_i/D_i$ even if $H_3>K_++1$. Set the correction to zero in every other case. Multiply by $qW_i$ and sum: each actual high cutoff has positive prefix, and each actual high block gain is at most $qW_i$.

## 3. Exact polynomial certificate

Put $k'=462573$, $t=100000$, $T_i=tM'-(k'+t)qG_i$. After subtracting this upper score from 1 and multiplying by $t\prod D_i>0$, the required polynomial is
$$
 (t-q k'\sum W_i)\prod D_i+\sum_i W_iT_i\prod_{j\ne i}D_j
 +\mathbf1_{r=5}\sum_{i=4,5}W_i(tqD_3+T_3)g_i\prod_{j\ne i,3}D_j.
$$
The variables are $a_1,\ldots,a_r,s=1-Y_1$ and $Y_{i+1}/Y_i$ for $1\le i<r$, all in the unit interval. Certify nonnegativity on the full closed cube, without evaluating rational expressions at nonphysical boundaries. This uses **at most ten variables**, rather than twelve raw variables, for all 31 ordered compositions of 6 other than all singletons.

Use Python 3.10+, NumPy, a C++20 compiler with OpenMP and a 64-bit Linux host. Use the no-argument run for the full certificate; optional arguments select individual compositions only.

~~~sh
set -eo pipefail
python3 -B upper.py
g++ -std=c++20 -O3 -march=native -fopenmp bern.cpp -o bern
OPENBLAS_NUM_THREADS=1 python3 -B verify_bypass.py | OMP_NUM_THREADS=4 ./bern
~~~

The upper checker constructs an equal-profit seller and the threshold buyer tree, then directly compares adverse bids. The 35 cuts include all seller steps, buyer values, and every within-step crossing of a reserve bid and a feasible higher node bid. Thus the cuts, all open cells and the tail (70 probes) suffice; the 33 buyer atoms are distinct. No optimality of this family is needed.

The generator builds sparse polynomials with unbounded integers. In normalized Bernstein coordinates the conversion matrix entry for power $j$, index $i$ and degree $n$ is $\binom{n-j}{i-j}/\binom ni$ if $i\ge j$ and zero otherwise. It checks absolute row-sum bounds before signed 64-bit contractions, bounds the product of binomial divisors, then rescales all normalized coefficients by a single positive integer and rounds down by exact quotient and remainder. Signed 64-bit heuristic and pair sums are safe because input magnitudes are checked against $2^{61}$. Each de Casteljau midpoint floors pair averages (C++20 right shift or Python floor division), preserving coefficient lower bounds. First bisect the profit-ratio axes as specified by the generator, retaining each left slice and continuing on the right until the final remaining cell. For each fixed ratio Bernstein index tuple the checker certifies nonnegativity by recursive bisection in the other coordinates, verifying both children and aborting on an unresolved depth or node limit. Different index tuples may use different subdivisions because the ratio Bernstein basis functions are nonnegative. Timers and heuristic split choices do not certify signs. Both generator and checker must exit successfully, and the no-argument run must cover 31 compositions.

The reference replay used 586,249 calls with negative initial coefficients (maximum depth 30), of which 534,096 were in the five-block cases. This is a non-strict polynomial bound; the strict monetary upper witness and monotonicity in $K$ separate the unrestricted optimum from the all-active bypass branch. No claim is made here about inactive high terms or the ordered branch.
