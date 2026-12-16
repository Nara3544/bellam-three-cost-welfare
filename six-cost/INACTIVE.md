# Six seller costs: excluding every inactive high prefix

**Scope.** True welfare under buyer-offering with a reserve, nonnegative independent laws, seller acceptance at equality, adverse least-acceptance ties and opt-out at zero profit. This note excludes **strict high-test violations** in the cases with at least one inactive positive cost. It is conditional on the five-cost guarantee being at least $K_+/(1+K_+)$, where $K_+=473906/100000=4.73906$. It does not cover the all-active case or prove sharpness or uniqueness.

## 1. Setup and block alignment

Use the [canonical finite test](../finite-support/THEOREM.md) with seller minimum zero and the tested high buyer scaled to 1. Write $0=c_0<c_1<\cdots<c_5<1$, masses $f_i>0$, CDF $F$, $M=\mathbf E C$, $E(v)=\sum_{i=0}^5 f_i(v-c_i)^+$. For any $0<K\le K_+$ put $\lambda=1/(1+K)$ and $n=N/\lambda$, where $N$ is the canonical prefix. On $[0,c_5]$ it is the nonnegative running maximum of
$$
 K+\frac{\sum_{0<c_i<v} f_i(v-c_i)n(\theta_i(v))-M}{E(v)},
$$
with $\theta_i(v)$ the actual missed-cost threshold. The conditional five-cost guarantee gives $n\le K+1$ on that interval: condition on $C<c_5$ and use its pointwise feasible reserve law. For $v\le c_5$ the positive-profit actions are unchanged, raw losses scale by $F(c_5-)$ and the benchmark is at least the scaled one. The remaining high test is
$$
 \sum_{i=1}^5 f_i(1-c_i)n(\theta_i(1))\le 1.                         \tag{1}
$$

Suppose an initial $j\ge1$ of the five terms are inactive, i.e. $n(\theta_i(1))=0$ for those indices. Missed-cost thresholds are nested, so this describes all inactivity. The case $j=5$ is immediate. Put $r=5-j$ and $s=\theta_{j+1}(1)$, so $n(s)>0$. Define $q=F(c_j)$ and $w=\sum_{i=0}^j f_i c_i/q$.

For the high buyer group indices into consecutive blocks: starting at $l$, take the first maximizer $m$ of $F(c_i)(1-c_i)$ among $i\ge l$ and form the block $l,\ldots,m$, then start at $m+1$. The common threshold of indices in that block is
$$
 \max\{0,1-F(c_m)(1-c_m)/F(c_{l-1})\}.
$$
Indeed when $l>1$ the preceding selected node $c_{l-1}$ weakly dominates all later nodes at earlier reserves. On its step the reserve itself beats or ties the block maximum exactly up to the displayed crossing. Inside the bypassed steps each node before $m$ has strictly smaller profit and no intermediate bid can improve on that node's profit; once the reserve is beyond $c_m$ every open high action covers that block. This proves the threshold formula independent of endpoint inclusion. Thus $j$ ends a block and $c_j\le s<c_{j+1}$. Put $h=w/s$, $A=1-h$; $0\le h<1$. Activation gives $E(s)=q(s-w)>M/K$.

Relabel the active suffix as $i=1,\ldots,r$. Let $a_i=f_{j+i}/F(c_{j+i})$, $P_0=1$, $P_i=\prod_{l\le i}(1-a_l)$, so $P_r=q$. Let $qY_i$ be the high profit of the selected node of the block containing $j+i$. Then $Y_1=1-s$ and $1>Y_1\ge\cdots\ge Y_r>0$. Align the active nodes downward to prices $C_i=1-P_iY_i$, preserving masses $q a_i/P_i$. These prices are strictly increasing, with $C_1>s$. Write
$$
 W_i=a_iY_i,\quad S_i=\sum_{l<i} W_l,\quad S=\sum_{i=1}^r W_i,\quad
 U_i=1-P_{i-1}Y_i .
$$
Thus $U_i\ge\theta_{j+i}(1)$, with equality at each block start. The aligned seller mean and normalized gains at $U_i$ are
$$
 M'=1-q(1+S-w)\le M,\quad D_i=1-Y_i+S_i-w,\quad
 G_i=S_i-Y_i+P_{i-1}Y_i,
$$
where $D_i$ is total gain divided by $q$ and $G_i$ the aligned suffix gain divided by $q$. Here $M'>0$, $D_i\ge s-w>0$. We only use this alignment in an upper estimate, not as a monotonicity assertion about the true prefix.

## 2. A uniform bound for the inactive costs at lower buyer values

Let $b=M'/(K_+q)>0$. In particular $A s>b$. For each $1\le i\le j$,
$$
 n(c_i)\le
 \min\left\{K_++1,\ jK_+\left[1-\left(\frac{b}{A c_i}\right)^{1/j}\right]^+\right\}.  \tag{2}
$$
For completeness replace every low shading cutoff by its own cost in the raw canonical recursion, replacing each resulting coefficient by the recursively obtained value at that cost, and take the positive part. This defines a majorant $H$: the weighted average of those ordered coefficients with weights $f_i(v-c_i)^+$, including zero with coefficient zero, is nondecreasing in $v$ by the pairwise derivative formula. On each cost step the derivative numerator is the sum over pairs $i<l$ of $f_i f_l(c_l-c_i)$ times the difference between the coefficients at $l$ and at $i$ (later minus earlier). The mean term $-M/E(v)$ is also increasing. Induction thus gives an increasing majorant even for the running maximum. Its activation is at $E=M/K$.

If $H(c_i)>0$, subdivide from activation to $c_i$ at each cost. For $u\le v$ in one piece the unnormalized weighted-average numerator increases by at most $H(u)[E(v)-E(u)]$, since the cost coefficients on that step are at most $H(u)$. Therefore $H(v)-H(u)\le K[1-E(u)/E(v)]$. Pad the at most $i$ pieces to $j$ pieces using repeats. The ratios have product $M/[K E(c_i)]$; AM–GM gives $H(c_i)\le jK[1-(M/(K E(c_i)))^{1/j}]$. Convexity and $E(0)=0$ give $E(c_i)/q\le A c_i$. Replacing $K$ by $K_+$ and $M$ by $M'$ proves (2), also below activation by the positive part and the previously proved cap.

For every $u\ge s$ the total pre-shutdown shading numerator of these $j$ costs, divided by $q$, is bounded using (2) by
$$
 L(u)=\eta_j K_+ w (A u/b-1),\qquad
 \eta_j=(j/(j+1))^{j+1}.                                              \tag{3}
$$
Indeed, put $z=A u/b$ and $t=A c_i/b$. The terms with $t\le1$ contribute zero. For $1<t\le z$ use
$$
 \frac{z-t}{t}\,j(1-t^{-1/j})\le
 (z-1)\max_{0\le y\le1} j y^j(1-y)=(z-1)\eta_j .
$$
Multiplication by $K_+ f_i c_i/q$ and summation proves the bound.

## 3. Comparison preserving the original running maximum

Use the right side of (2), *including the cap*, as the fixed coefficients for the low positive costs, zero for cost zero and $K_++1$ for each active-index cost in an upper envelope. These coefficients are ordered. Replacing all actual shading coefficients by these respective upper bounds and replacing $K,M$ by $K_+,M'$ gives a raw expression nondecreasing in $v$, as in §2. Therefore this upper bound applies also to the original running maximum wherever $n>0$. Lowering the active costs to $C_i$ only adds weight at the greatest coefficient $K_++1$ and increases $E$, so the upper bound cannot decrease. Evaluate it at each $U_i$, which is at least the original threshold. Only now use (3) to get
$$
 n(\theta_{j+i}(1))\le
 K_++\{L(U_i)+(K_++1)G_i-M'/q\}/D_i.
$$
Since the original threshold is active and $f_{j+i}(1-c_{j+i})\le q W_i$, a sufficient condition for (1) is
$$
 1-qK_+ S+\sum_i \frac{W_i}{D_i}
      [M'-q(K_++1)G_i-qL(U_i)]\ \ge\ 0.                            \tag{4}
$$
This retains exactly the original inactive terms as zero. They are not reactivated by the comparison.

## 4. Polynomial certificate

Write $K_+=k/t=473906/100000$ and $\eta_j=u/v$ with $u=j^{j+1}$, $v=(j+1)^{j+1}$. Multiply (4) by $v\,t^2 M'\prod_i D_i$, positive on the physical domain. The polynomial is
$$
 B\prod_i D_i+\sum_i W_i R_i\prod_{l\ne i}D_l,
 \qquad B=(t-qk S)v t M',
$$
$$
 R_i=(tM'-q(k+t)G_i)v t M'
        +u q w k [t M'-qk(1-h)U_i].
$$
Here $R_i$ is only a polynomial coefficient name, not a ratio. Variables are $a_1,\ldots,a_r,s$, the $r-1$ successive profit ratios $Y_{i+1}/Y_i$, and $h$. All are in $[0,1]$; put $Y_1=1-s$, $w=hs$. The verifier proves nonnegativity on the whole closed cube, without dividing at nonphysical boundary points.

Run [verify_inactive.py](verify_inactive.py) with Python 3.9+ and NumPy. The polynomial and its normalized Bernstein coefficient numerators are built with unbounded integer arithmetic. For degree $n$, the coefficient of $x^i(1-x)^{n-i}$ from monomial $x^b$ is $\binom{n-b}{i-b}$ if $i\ge b$ and zero otherwise. Divide by $\binom ni$ for normalized Bernstein coefficients. The verifier first performs the profit-ratio transformations by blocks, then the remaining directions by tensor contraction. Every normalized coefficient is bounded in absolute value by the sum $C$ of absolute monomial coefficients since each normalized basis conversion entry lies in $[0,1]$. Use the **same** positive scale $(2^{62}-1)/C$ for every slice of a polynomial, rounding each coefficient down. Each rounded value has magnitude at most $2^{62}-1$; pair sums therefore fit in signed 64-bit arithmetic. Further bisection by the de Casteljau recurrence rounds pair averages down, preserving lower bounds under convex combinations.

For $r=3,4$, first split ratio axes successively, two or three rounds respectively, applying each next cut to the last right cell. All left cells and the final right cell are retained. For $r=1,2$ no such cut is needed. In each cell and for every fixed combination of ratio-axis Bernstein indices, recursively certify the coefficient polynomial over the remaining coordinates by bisection until all its coefficients are nonnegative. The axis heuristic affects only runtime; both children are required and a depth limit aborts on an undecided box. This suffices even if the partitions differ by ratio index, by nonnegativity of each ratio Bernstein basis function.

The respective certified leaf counts for $r=1,2,3,4$ are 9, 37, 667, 8,630; maximum recursive depths (excluding the initial ratio cuts) are 6, 8, 12, 20. Source SHA-256: `eafe15dfe36e75effbd6b0edb1a0a67be062b824e68534da8f80f53844afb4da`. These are non-strict polynomial certificates, sufficient to exclude strict violations of (1). No equality classification follows. ∎
