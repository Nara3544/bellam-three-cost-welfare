# Six seller costs: excluding every all-active bypass

**Scope.** This is a separate, conditional exclusion of strict high-test violations when the high buyer has a bypass and all five positive-cost terms are active. The target is true welfare under buyer-offering with a reserve. We assume the five-cost guarantee is at least $K_+/(1+K_+)$, with $K_+=473906/100000=4.73906$. As in the [inactive-prefix argument](INACTIVE.md), the seller accepts at equality, ties favor least acceptance, and the buyer opts out at zero profit. This lemma does not treat the all-active ordered case and does not assert sharpness or characterize equality.

## 1. High buyer, first bypass, and alignment

Use the [canonical finite test](../finite-support/THEOREM.md) with the seller minimum zero and tested high value scaled to $1$. Write $0=c_0<c_1<\dots<c_5<1$, masses $f_i>0$, CDF $F$, mean $M$, and gains $E(v)=\sum f_i(v-c_i)^+$. Fix $0<K\le K_+$ and put $\lambda=1/(K+1)$. Write $n=N/\lambda$ for the scaled canonical prefix. Through $c_5$ it is the nonnegative running maximum of
$$
 K+\frac{\sum_{0<c_i<v} f_i(v-c_i)n(\theta_i(v))-M}{E(v)}
$$
where $\theta_i(v)$ denotes the actual missed-cost threshold. As in the inactive-prefix argument, the five-cost assumption gives $n\le K+1$ there: condition on $C<c_5$ and use a pointwise feasible reserve law; for $v\le c_5$ losses simply scale by $F(c_5-)$ while the benchmark is at least the scaled benchmark. The only test to check here is
$$
 \sum_{i=1}^5 f_i(1-c_i)n(\theta_i(1))\le1. \tag{1}
$$

Suppose each term is active, meaning $n(\theta_i(1))>0$. Starting at $b=1$, choose the first maximizer $m$ of $F(c_i)(1-c_i)$ over $i\ge b$ and form the block $b,\ldots,m$; restart at $m+1$. The thresholds in the block coincide at $1-F(c_m)(1-c_m)/F(c_{b-1})>0$. Indeed, when $b>1$, the preceding selected cost beats or ties every later cost at earlier reserves. On that step the reserve itself beats or ties the block maximum up to the indicated crossing. Each cost strictly before $m$ in this block has smaller profit, and no intervening bid improves on its step's initial bid. Beyond $c_m$ every open high action covers the block. This also handles equal consecutive block profits; endpoints do not affect the continuous prefix. Suppose there is a block of length at least two, and let $\ell\in\{1,2,3,4\}$ be the **start of the first such block**.

Put $q=f_0$, $a_i=f_i/F(c_i)$, $P_0=1$, $P_i=\prod_{j\le i}(1-a_j)$, so $P_5=q$ and $f_i=q a_i/P_i$. Let $qY_i$ be the high profit of the selected node in the block of $i$. With $s=\theta_1(1)$,
$$
 Y_1=1-s,\quad 1>Y_1\ge\ldots\ge Y_5>0,\quad Y_{\ell+1}=Y_\ell.
$$
Align the costs downward to $C_i=1-P_iY_i\le c_i$, preserving the masses. They are strictly increasing. Set
$$
 W_i=a_i Y_i,\quad S_i=\sum_{j<i}W_j,\quad S=\sum_{j=1}^5 W_j,\quad U_i=1-P_{i-1}Y_i.
$$
Each $U_i\ge\theta_i(1)$ with equality at block starts, and $\theta_{\ell+1}(1)=\theta_\ell(1)=U_\ell$. Since $f_i(1-C_i)=qW_i$, the aligned mean and the normalized gains at $U_i$ are
$$
 M'=1-q(1+S)\le M,\qquad D_i=1-Y_i+S_i,\qquad G_i=D_i-1+P_{i-1}Y_i.
$$
Here $D_i$ is total gain divided by $q$, $G_i$ the contribution of the positive costs divided by $q$, and $D_i\ge s>0$. We use alignment only in an ordered-coefficient **upper estimate**, not by assuming the true prefix increases under alignment.

## 2. Fixed-coefficient upper bound

Always give cost zero coefficient $0$. When $\ell=1$, assign every positive cost coefficient $K_++1$. When $\ell>1$, the first actual cost was not bypassed, so $c_1=C_1$. Because $s<c_1$ and $n(s)>0$, one has $Kqs>M$. The prefix on $(0,c_1]$ is exactly $[K-M/(qv)]^+$, so
$$
 n(c_1)=K-M/(q c_1)\le K_+-M'/(q C_1).
$$
Use the right side as coefficient for the first cost and $K_++1$ for all subsequent costs. In both cases the assigned coefficients are nonnegative, nondecreasing and dominate the actual shading coefficients, since $\theta_i(v)\le c_i$ and $n$ is nondecreasing.

Replace $K,M$ by $K_+,M'$ and use these fixed coefficients in the raw test. The weighted average with weights $f_i(v-c_i)^+$ is nondecreasing in $v$: on each step its derivative numerator is the sum over $i<j$ on that step of $f_i f_j(c_j-c_i)$ times the difference of coefficients (later minus earlier). Also $-M'/E(v)$ is nondecreasing. Thus at active thresholds the same estimate controls the running maximum. Now lower the costs to the aligned positions; only terms at the largest assigned coefficient can gain weight, so the average cannot decrease, and total gain cannot decrease. Finally raise the evaluation point to $U_i$ and use monotonicity again.

For $\ell>1$ set $C=C_1$ and for $i>1$ put
$$
 g_i=a_1\left(Y_1-Y_i\prod_{1<j<i}(1-a_j)\right)=f_1(U_i-C_1)/q,\quad g_1=0.
$$
For $\ell=1$ set $C=1$, $g_i=0$ for every $i$. Write $I=\{1,\dots,5\}\setminus\{\ell+1\}$, and $\widehat W_i=W_i$ except $\widehat W_\ell=W_\ell+W_{\ell+1}$. At each retained index the estimate is
$$
 n(\theta_i(1))\le K_++\frac{(K_++1)G_i-M'/q-(1+M'/(qC))g_i}{D_i}.
$$
Use this same estimate at index $\ell$ for index $\ell+1$ by their common threshold, even if the block has further indices. Since $f_i(1-c_i)\le qW_i$ and each original term is active, the following suffices for (1), where $K_+=k/t=473906/100000$:
$$
 \begin{aligned}
 0\le {}&(t-qkS)C\prod_{i\in I}D_i\\
 &+\sum_{i\in I}\widehat W_i
 \big[(tM'-q(k+t)G_i)C+t(M'+qC)g_i\big]\prod_{j\in I\setminus\{i\}}D_j .
 \end{aligned} \tag{2}
$$
The multiplier $t C\prod_{i\in I}D_i$ is strictly positive on the physical domain.

## 3. Polynomial certificate

The variables in (2) are $a_1,\ldots,a_5,s$ and the three ratios $Y_{i+1}/Y_i$ for $1\le i\le4$, $i\ne\ell$; use ratio $1$ at $\ell$. The verifier handles the full closed nine-dimensional unit cube, without dividing at nonphysical faces.

Run [verify_bypass.py](verify_bypass.py) with Python 3.9+ and NumPy. All monomial coefficients and normalized Bernstein coefficient numerators are built with unbounded integer arithmetic. For degree $n$ the entry converting monomial $x^b$ to normalized Bernstein index $i$ is $\binom{n-b}{i-b}/\binom ni$ for $i\ge b$, and zero otherwise. The code evaluates the three ratio axes by blocks and converts the other six by tensor contraction. These entries lie in $[0,1]$; hence every normalized coefficient has magnitude at most $B$, the sum of absolute monomial coefficients. Use the same positive scale $(2^{62}-1)/B$ across slices of each polynomial, rounding coefficients down. The rounded coefficients have magnitude at most $2^{62}-1$, so all pair sums fit in signed 64-bit integers. Subsequent de Casteljau splits at one half round each pair average down to retain valid lower bounds.

Split successively in the three ratio directions for three rounds, acting each time on the last right cell. Keep every left cell and the final right cell. For each fixed tuple of ratio-axis Bernstein indices in each cell, certify the coefficient polynomial in the other six variables by recursive bisection. Nonnegative coefficients suffice, both children of an unresolved box must pass, and the verifier aborts on reaching the depth limit with an undecided box. The partitions may differ by ratio index because the ratio Bernstein basis functions are all nonnegative.

For $\ell=1,2,3,4$ the certified leaf counts are respectively 6,984, 13,014, 12,919, 16,962; the maximum recursive depths (excluding the initial ratio cuts) are 25, 23, 24, 24. Source SHA-256: `f0b134e5d7542019fc5aaac9f1118a27a3606c1aec9d9d0bf87c9140ecdb2c21`. This proves only nonnegativity of (2), sufficient to exclude strict violations of (1). ∎
