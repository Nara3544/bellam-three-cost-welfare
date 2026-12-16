# Seven costs: mixed logarithmic ascent from a compact ordered box

**Scope.** A conditional local lemma in Bellam's true-welfare model, not a standalone lower bound. Use the canonical prefix and adverse ties of the [finite witness theorem](../finite-support/THEOREM.md). The argument does not infer finite structure from an asymptotic statement. The distinct outer reduction and diagonal calculation are not assumed here.

## 1. Definitions and conclusion

Use six positive nodes and zero. Normalize the high buyer value to 1. Write
$$
 \frac{4620}{1000}\le K\le\frac{462573}{100000},\quad
256(a_1,\dots,a_6)\in [10,22]\times [12,26]\times [14,30]\times [16,32]\times[18,34]\times[18,36],\quad R_m\in[63/64,1]\quad(1\le m\le5).
$$
Take $17/256\le s\le29/256$ **initially**. Define
$$
 P_0=1,\quad P_i=\prod_{j=1}^i(1-a_j),\quad q=P_6,\quad
 Y_1=1-s,\quad Y_{i+1}=R_iY_i,\quad W_i=a_iY_i.
$$
The zero mass is $q$, the cost $c_i=1-P_iY_i$ has mass $f_i=q a_i/P_i$, and $c_0=0$. Set
$$
 U_i=1-P_{i-1}Y_i,\quad d=M/q=\sum_{i=1}^6 a_i(1/P_i-Y_i),
 \quad D_i=1-Y_i+\sum_{j<i}W_j,
$$
where $M$ is the mean and $E(v)=\sum_{j=0}^6 f_j(v-c_j)^+$ with $f_0=q$. Thus $E(U_i)=qD_i$. Write $n(v)$ for the canonical reserve prefix divided by $\lambda=1/(1+K)$ and
$$
 S=q\sum_i W_i n(U_i).
$$
This is the true high-test left side, as shown below. Restrict to the closed active set $Ks\ge d$.

**Lemma.** For every point of the indicated initial active box with $S\ge1$, keeping $K,a_1,\ldots,a_6$ fixed there is a diagonal point $R_1=\cdots=R_5=1$ with $s\in[17/256,32/256]$, still active, whose score is at least $S$. If the initial point was not diagonal, the improvement is strict. In fact this exact checker proves strictly positive mixed derivatives on every active point in the enlarged box, without checking the score threshold at any surviving leaf. Thus a strict violation produces a strict diagonal violation, and if all the indicated diagonal scores are $\le1$, any equality in the initial active box is diagonal. The switch parameter is not fixed. The derivative test uses the **enlarged** box $s\in[17/256,32/256]$ throughout, not just the initial box.

## 2. Exact active prefix

At $c_j<v\le1$ the missed-cost threshold is
$$
 t_j(v)=c_j-\frac{a_j}{1-a_j}(v-c_j)\in[U_j,c_j).
$$
Indeed the high node profits $qY_j$ are nonincreasing, beginning with $q$ at zero. For lower buyers subtract $(1-v)F(c_j)$, preserving the order. On the preceding step compare the reserve bid to $c_j$; at earlier reserves the preceding node is feasible and weakly beats $c_j$ and every later node. Ties give lesser acceptance. In particular $t_i(1)=U_i$, proving the high-score formula. Since $s=U_1<c_1$, activation is $d/K\le s$.

For $c_{i-1}\le v\le c_i$ put $x=(v-U_i)/P_{i-1}$ and
$$
 H_{ij}=\prod_{j<l<i}(1-a_l),\quad
 G_{ij}(x)=Y_j-H_{ij}(Y_i-x)\quad(j<i).
$$
Then $D=E(v)/q=D_i+x$, $(v-c_j)/P_j=G_{ij}(x)$ and $t_j(v)=U_j+P_{j-1}a_j H_{ij}(Y_i-x)$. Terms entering at zero gain have zero coefficient. On $s\le v\le U_6$ the raw recursion is
$$
 n(v)=K+\frac{\sum_{j<i} a_j G_{ij}(x)n(t_j(v))-d}{D}.                 \tag{1}
$$
We verify increasingness, so it agrees with the clipped running maximum. On $[s,c_1]$, $n(v)=K-d/v$ increases and $n'(v)\le K/v$. Assume it is increasing through $c_{i-1}$, with $0\le n'(u)\le K F(u)/E(u)$ a.e. on the previously treated region. The next raw segment joins continuously since the entering cost has weight zero. It is absolutely continuous since all previous ones are and all child maps have negative nonzero slope.

Holding the child coefficients fixed, the weighted average in (1) without $-d/D$ has nonnegative derivative. Include the zero cost with coefficient zero. The remaining coefficients $n(t_j(v))$ are nondecreasing in $j$ since the cutoffs are in ordered steps. Differentiation in the unnormalized weights gives pairwise numerator terms $f_j f_l(c_l-c_j)$ times the difference in coefficients (later minus earlier) for $j<l$. For coefficient variation use $n'(t_j(v))\le K/(P_{j-1}D_j)$, since $t_j(v)\ge U_j$ and $t_j(v)<c_j$ except at entry. This yields a.e.
$$
 P_{i-1}D^2 n'(v)\ge d-KD\sum_{j<i} H_{ij}a_j^2G_{ij}(x)/D_j.        \tag{2}
$$
The product being subtracted increases with $x$ along the segment. The checker verifies strict positivity of the right side at $x=W_i$ for $i=2,3,4,5$ (price $c_i$), and at $x=0$ for $i=6$ (price $U_6$). Hence the raw formula is increasing through the required segment, including when the last segment is empty in its interior. For the inductive upper bound drop nonpositive child-variation terms in the first derivative, and use that all child coefficients are at most $n(v)$:
$$
 E(v)n'(v)\le [K-n(v)]F(v)+\sum_{j<i} f_j n(t_j(v))\le K F(v).
$$
This closes the induction. Only the clipped first expression is needed before $s$. The queried values are therefore given by a rational expression with positive denominators on the closed active set, even at $Ks=d$ and when two neighboring profits tie. A zero-gain child with argument equal to the current price simply lies on the preceding row.

## 3. Mixed directional test and path feasibility

For $m=1,\dots,5$ let $\alpha_1=9/16$ and $\alpha_m=0$ for $m>1$, and write
$$
 \mathcal D_m= R_m\partial_{R_m}+\alpha_m(1-s)\partial_s .
$$
The interval checker below establishes, everywhere on the enlarged closed active set, the disjunction
$$
       S<1\qquad\text{or}\qquad \mathcal D_m S>0\ \ (m=1,\dots,5).    \tag{3}
$$
These derivatives are those of the raw rational expressions. We only use them along trajectories remaining in the set. Positivity of the ordinary derivative with respect to $R_1$ alone is **not** asserted.

Follow each direction in order $m=1,2,3,4,5$. At each stage, starting with current $R_m^0$ and $s^0$, use
$$
 R_m(t)=R_m^0e^t,\qquad 1-s(t)=(1-s^0)e^{-\alpha_m t},
 \qquad 0\le t\le\log(1/R_m^0),
$$
with other ratios unchanged. A ratio already equal to 1 requires no motion. All ratios remain in range. Only the first stage raises $s$, and it keeps
$$
 s(t)\le 1-\tfrac{227}{256}(63/64)^{9/16}<32/256 .
$$
For example $(63/64)^{9/16}>(63/64)^{3/4}\ge1-(3/4)(64/63)(1/64)=83/84$, by the mean value theorem, and $227\cdot83>224\cdot84$. This proves the strict upper bound. Thus the enlarged ceiling cannot be hit, even from the largest allowed initial $s$. The lower bound is preserved as well.

Put $\ell_i=\mathbf1_{i>m}-\alpha_m$ within stage $m$. Then $\mathcal D_mY_i=\ell_iY_i$, $\mathcal D_m d=-\sum_i\ell_i W_i$. For $m>1$, $\mathcal D_m(Ks-d)=\sum_{i>m}W_i>0$. For $m=1$ it is
$$
 \alpha_1(K-a_1)(1-s)+(1-\alpha_1)\sum_{i>1}W_i>0.
$$
So the trajectory stays active from every allowed initial point, including equality. By (3) the derivative of the score is strictly positive whenever the score is at least one. A continuous differentiable path starting at score at least one cannot then drop below one: on any piece before a first downward exit it is increasing, with strictly positive right derivative at a starting equality. Thus the score strictly increases on every nontrivial stage. This proves the lemma.

## 4. Exact implementation of the derivative test

For each $m$ use dots for $\mathcal D_m$. At a recursive call on row $i$ propagate the relative derivative $\eta=\dot x-\ell_i x$ and return the weighted derivative $V_i=\dot n+\ell_i n$. The top calls have $x=\eta=0$. For a child on row $j<i$ set
$$
 u=H_{ij}(Y_i-x),\quad G=Y_j-u,\quad y=a_j u,\quad
 L=\dot G-\ell_jG=H_{ij}\eta-\mathbf1_{j\le m<i}u.
$$
Then the child's relative derivative is $\dot y-\ell_jy=-a_j L$. Also
$$
 \dot D-\ell_iD=\eta-\ell_i-\mathbf1_{i>m}\sum_{h\le m}W_h.
$$
If $A=\sum_{j<i}a_j G n_j-d$ is the numerator in (1), $n_j$ denoting that child's raw value, the exact return formula is
$$
 \dot A=-\dot d+\sum_{j<i}a_j(Ln_j+G V_j),\qquad
 V_i=\ell_i K+\frac{\dot A-(A/D)(\dot D-\ell_iD)}{D}.
$$
This relative representation avoids large interval cancellations. The score derivative is $q\sum_i W_i V_i$ at the top calls. To test strict positivity omit only the common factor $q>0$.

Run [verify_local.cpp](verify_local.cpp) on a 64-bit Linux system with C++20 and signed 128-bit support:
```sh
g++ -std=c++20 -O3 -fsanitize=undefined -fno-sanitize-recover=all verify_local.cpp -o verify_local
./verify_local
```

GCC replay with undefined-behavior sanitization exits cleanly. Replay visits 306,393 boxes to maximum depth 32. There are 7 boxes certified strictly inactive and 153,190 certified derivative leaves. No score-only pruning was needed, so positivity of all five mixed derivatives holds throughout the enlarged active box. Other printed counts describe rejected parent boxes subsequently subdivided.

Each interval endpoint is an integer multiple of $2^{-40}$. C++20 signed right shifts round down; adding $2^{40}-1$ before shifting rounds up even on negative products. Reciprocals require positive denominators. Endpoints are checked within $\pm 2^{59}$ so their sums and differences fit in 64-bit signed integers; products and rounding offsets use 128 bits. The two rational endpoints of $K$ are rounded outward. The integer midpoint split visits both closed children; the depth guard fails on undecided boxes. The strict inactive test never excludes equality.

The arrays are indexed from zero for the first positive node. The code's arrays `U,b,H,G` store respectively $D_i,W_i,H_{ij},G_{ij}(0)$, with the last computed in the factored form $Y_j(1-H_{ij}\prod_{l=j}^{i-1}R_l)$. The regularity test implements (2). Recursive calls start at $x=0$ for each threshold and strictly decrease their row number. The nonnegative tightening on the value interval is justified by §2 for every active point under consideration. Derivatives always concern the raw rational expression, not a differentiated clipping. The other two tests require a strict score upper bound or simultaneous strict lower bounds on all five directional derivatives. No floating-point comparison is used for certification. ∎
