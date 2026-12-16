# Seven costs: exactly one inactive term

**Scope.** Under the adverse-tie true-welfare model and the [six-cost guarantee](../six-cost/README.md), the seven-cost high test admits no strict violation with exactly one inactive positive-cost term, at any $0<K\le K_*=462573/100000$. This includes bypasses in the active suffix. No optimality statement for the all-active ordered branch is made.

## 1. Alignment and shifting

Use the [canonical finite test](../finite-support/THEOREM.md), with high value one and seller minimum zero. Write $n=N/\lambda$ for the normalized running prefix, $\lambda=1/(K+1)$. As in the [six-cost inactivity proof](../six-cost/INACTIVE.md), conditioning away the highest cost bounds $n$ through that cost by $K+1$, since the six-cost guarantee exceeds $K_* /(1+K_*)$.

The single inactive cost must be the first positive cost $c$. Write $q=F(c)$, let $w$ be the conditional mean of costs $0,c$, and denote the first active high threshold by $\bar s$. Nested thresholds and first-maximizer grouping as in the six-cost proof imply $0<w<c\le\bar s<1$.

Relabel the five active costs by $i=1,\ldots,5$ and set $a_i=f_i/F_i$, $p_0=1$, $p_i=\prod_{\ell\le i}(1-a_\ell)$, so $p_5=q$. Let $q\bar Y_i$ be each active cost's high profit at its block's selected endpoint. Set
$$
 \xi=\frac w{1-w},\qquad Y_i=(1+\xi)\bar Y_i,\qquad
 s=1-Y_1,\qquad W_i=a_iY_i,\quad S=\sum_iW_i,
$$
$$
 D_i=1-Y_i+\sum_{\ell<i}W_\ell,\qquad U_i=1-p_{i-1}Y_i,\quad
 M=1-q(1+S).
$$
Here $1>Y_1\ge\cdots\ge Y_5>0$ because $\bar s=1-\bar Y_1>w$. In particular $U_i\ge s>0$ and $D_i\ge s$. Also $M>0$, since $q^{-1}=\prod_i (1-a_i)^{-1}>1+\sum_i a_i>1+S$.

For the high test use the same alignment as in the six-cost proof: move each active cost downward to $1-p_i\bar Y_i$, without changing masses. Its gain at 1 becomes $qW_i/(1+\xi)$ and its aligned cutoff $\bar U_i=(U_i+\xi)/(1+\xi)$ is at least its original cutoff. Thus $\bar U_1=\bar s=(s+\xi)/(1+\xi)$. The aligned mean and gains at $\bar U_i$ are
$$
 \bar M=\frac{M+\xi}{1+\xi},\qquad
 \bar E_i=\frac{qD_i}{1+\xi},\qquad
 \bar E_{i,\mathrm{active}}=\frac{q(D_i-U_i)}{1+\xi}.
$$
These identities retain the true positive mean $w$ of the two low costs.

## 2. One shading coefficient for every cutoff

Below $c$ the only positive gain comes from zero, and its coefficient vanishes. Thus
$$
 n(c)=\left[K-\frac{\mathbf E C}{q(c-w)}\right]^+
 \le K_*(1-t),\qquad
 t=\min\!\left\{1,\frac{M+\xi}{K_*q\, a(1+\xi)c}\right\},\qquad a=\frac{s}{s+\xi}=1-\frac{w}{\bar s}.
$$
Indeed $c-w\le ac$ and $\bar M\le\mathbf E C$. This is one common $t$ for the entire suffix. The low positive cost has mass $qw/c$. At each $\bar U_i$ its shading term divided by $q/(1+\xi)$ is therefore bounded by
$$
 \xi K_*(1-t)\left[\frac{K_*q\,t U_i}{M+\xi}-1\right].
$$
If $t=1$ the low coefficient is zero. Otherwise substitute its definition and use $a(U_i+\xi)\le U_i$, which follows from $U_i\ge s$.

To justify the running comparison, assign fixed coefficients $0,K_*(1-t),K_*+1,\ldots,K_*+1$ to the costs before alignment, in that order. These dominate the true low shading coefficients, and the coefficients are nondecreasing. The resulting upper raw prefix is increasing on every cost step by the ordered weighted-average derivative and the mean term, and is continuous for positive buyer values. It thus dominates the running maximum at active evaluations. Lowering active prices adds only weight at the largest coefficient and reduces the seller mean, so this comparison still holds after alignment. It bounds the true prefix at each original active high threshold by
$$
 H_i=K_*+
 \frac{(K_*+1)(D_i-U_i)-(M+\xi)/q
      +\xi K_*(1-t)[K_*q\,t U_i/(M+\xi)-1]}{D_i}.
$$
In particular each $H_i$ is positive. Hence the actual score $J$ is at most $q\sum_iW_i H_i/(1+\xi)$.

## 3. Eliminating two parameters

Define
$$
 L=\sum_i W_i/D_i,\quad G=\sum_iW_iU_i/D_i,\quad
 A=1-(2K_*+1)qS+(K_*+1)qG+ML,
$$
$$
 B=M(1+L),\quad C=K_*qML,\qquad E=(K_*q)^2G,\qquad h=\frac{\xi}{M+\xi}.
$$
Expanding the score bound gives
$$
 (1-h)(1+\xi)(1-J)\ \ge\
 (1-h)A+h[B+C(1-t)]-h(1-h)Et(1-t).
$$

It is enough to prove the following **three-coordinate cone test** on the ten suffix coordinates only:
$$
 A\ge0,\qquad
 \left(2\sqrt A+\sqrt{4B+\tfrac{19}{12}C}\right)^2\ \ge\ E.                 \tag{1}
$$
To see this, first note $C/B=K_*q L/(1+L)\le K_*<240/49$. Therefore
$$
 (\sqrt B+\sqrt{B+C})^2\ge 4B+\tfrac{19}{12}C,
$$
by squaring $2\sqrt{B(B+C)}\ge 2B+7C/12$. The sufficiency now follows, for $0<h,t<1$, by
$$
 \frac{A/h+(B+C(1-t))/(1-h)}{t(1-t)}
 \ge \left(\frac{\sqrt A}{\sqrt{t(1-t)}}+
             \sqrt{\frac B{1-t}+\frac{B+C}{t}}\right)^2
 \ge \left(2\sqrt A+\sqrt B+\sqrt{B+C}\right)^2 .
$$
The endpoints follow directly or by continuity. Thus the same inequality controls all possible inactive masses and all possible low shading parameters simultaneously, without subdividing either one.

## 4. Exact verification

Set $k'=462573$, $u=100000$, $Z=\prod_i D_i$. Certify three polynomials
$$
 X=48uZA,\quad Y=u Z (48B+19C),\quad
 T=-\left\lceil 12(k')^2/u\right\rceil q^2 ZG.
$$
Here $T\le-12u Z E$ on the physical domain. The certificate proves membership in
$$
 X,Y\ge0,\qquad X+Y+T+2\sqrt{XY}\ge0.                                   \tag{2}
$$
Dividing by $12u Z$ gives (1). The cone (2) is convex by concavity of the geometric mean and is coordinatewise upward closed. Thus it suffices to check triples of corresponding lower Bernstein controls in (2) on subdivisions. Merely checking individual nonnegative polynomial values at grid points would not suffice.

The ten cube axes are $a_1,\dots,a_5,s,Y_2/Y_1,\dots,Y_5/Y_4$. The common multidegree is $(8,7,6,5,4,6,5,4,3,2)$, giving 38,102,400 controls per polynomial. No division by $D_i$ at nonphysical boundary points is needed. Convert with exact unbounded sparse integer arithmetic followed by signed 64-bit tensor contractions, each guarded using its maximum absolute input and maximum absolute row sum. The normalized Bernstein conversion uses the same binomial matrix as [the bypass proof](BYPASS.md). Multiply all normalized coefficients by $10^8$ and round down using quotient and remainder with checked bounds.

The generator bisects each ratio axis in order four times, always retaining the left cell and continuing with the right cell. The last right cell is also retained, giving 17 cells. For each cell and each of the 360 ratio-control tuples the checker bisects the remaining six axes adaptively; each choice is applied simultaneously to all three coordinates. Floor rounding of pair averages throughout the computation preserves coordinatewise lower bounds. The generator's in-place bisection preserves the right boundary of each de Casteljau row while saving the left boundary separately. C++20 arithmetic right shifts handle negative odd pair sums. The checker bounds all absolute input magnitudes by $2^{59}$, so $X+Y+T$, trial heuristics and pair sums fit signed 64 bits. For $X+Y+T<0$ the comparison $4XY\ge (X+Y+T)^2$ fits signed 128 bits. For each selected split both children must be certified; failing a depth or work limit aborts. The depth and call counts refer to calls whose initial coefficient triples did not immediately pass (2).

~~~sh
set -eo pipefail
g++ -std=c++20 -O3 -march=native -fopenmp cone.cpp -o cone
OPENBLAS_NUM_THREADS=1 python3 -B verify_inactive_one.py | OMP_NUM_THREADS=3 ./cone
~~~

The reference replay passed all 17 ratio cells with 53,949 calls whose initial triples failed the cone test, and maximum such depth 26. Both processes exited successfully. This is a non-strict bound at $K=K_*$. For $K<K_*$ every dominated active prefix has extra slack at least $K_*-K$ in the raw comparison; using $n\le K+1$ gives the sharpened score bound $J\le (K+1)/(K_*+1)$. This excludes equality with a single inactive term at the seven-cost witness threshold or below.
