# Seven costs: quantitative logarithmic localization inside the matched box

This certificate covers the entire matched-hazard interior, not the complementary outer case. It uses the hypotheses of [MASS.md](MASS.md), the exclusion $s>1/38$ from [SMALL-SWITCH-TAIL.md](SMALL-SWITCH-TAIL.md), and the [logarithmic convexity lemma](log_bregman.md). The latter's final optional refinements are not needed. Use the actual unrelaxed forced majorant at $k=462573/100000$, which bounds the true active canonical score at every $K\le k$.

## 1. Statements

Let $Y_1\ge\cdots\ge Y_6>0$, $W_i=a_iY_i$, $V=1+\sum W_i$, $s=1-Y_1$, $A=\sum a_i$, $q=\prod(1-a_i)$. Let $D_i=1-Y_i+\sum_{\ell<i}W_\ell$, $Z_i=D_i+W_i$, $z_i=Z_i/V$. For the forced score $F$ put
$$ R=(1-F)/(kqV). $$
Define the **matched** diagonal switch $s^*$ by
$$
 z_1=\frac{s^*+a_1(1-s^*)}{1+A(1-s^*)}.
$$
It lies in $[s,1-\sum W_i/A]$ by the logarithmic lemma. Define the matched box
$$
 (10,12,14,16,18,18,19)/256\ \le\ (a_1,\ldots,a_6,s^*)\
 \le\ (22,26,30,32,34,36,28)/256.                                  \tag{A}
$$
For all such hazards and switches, **if $R<0$ then**
$$
 17/256<s\le28/256,\qquad Y_j/Y_{j-1}>63/64\quad(2\le j\le6).
$$
Thus the physical point lies in the exact local-ascent initial box.

Two standalone Bernstein certificates used here or on the outer branch are:
1. The diagonal normalized deficit at all hazards and diagonal switches in the open unit cube satisfies $R^*\ge-\varepsilon$, where $\varepsilon=172/462573$.
2. The diagonal normalized deficit is nonnegative outside (A).

Here a diagonal trial uses $Y_i^*=1-s^*$, $V^*=1+A(1-s^*)$. The second statement concerns the **diagonal** score, not all physical profiles outside (A).

## 2. Inner tangent

Put $p_j=\sum_{i\le j}a_i$, $B_j=\sum_{i\ge j}a_i$, $b_i=1+B_{i+1}$, $\Delta_j=Y_{j-1}-Y_j$ for $j\ge2$. For any diagonal trial with the same hazards, write $g_i=\partial R/\partial z_i$ at the trial, $H=\sum_i b_i g_i$, and
$$
 \mu_j=\frac{(1+p_{j-1}-a_1)\sum_{i\ge j} b_i g_i+
 B_j\sum_{1<i<j}(p_i-a_1)g_i}{b_1}.
$$
The logarithmic lemma gives
$$
 R\ge R^*+\frac{H}{b_1}z_1^*\log(z_1/z_1^*)+\sum_{j=2}^6\mu_j T_j,
 \qquad T_j\ge z_j^*\frac{\Delta_j}{Z_j}\ge0 .
$$
The radial logarithm vanishes at the matched trial. The [inner checker](verify_inner_tangent.cpp) covers (A) by closed subboxes and accepts each by one of three tests:

- At the matched trial, $R^*\ge0$ and all $\mu_j\ge0$.
- At an alternative switch $\hat s\in\{22,24,26,28\}/256$ with $\hat s\ge s^*$, the corresponding $R^{\rm alt}\ge0$, $\mu_j^{\rm alt}\ge0$, $H^{\rm alt}\le0$. Since $z_1^{\rm alt}\ge z_1$, the radial term is nonnegative and this again forces $R\ge0$.
- At the matched trial all $\mu_j>0$ and both quantitative bounds below pass at all $j\ge2$.

First put $y_j=(1-s^*)(63/64)^{j-2}$. The required bound is
$$
 \mu_j z_j^* y_j/64
 \ \ge\ \varepsilon[1-(63/64)y_j+(37/38)p_j] .                        \tag{B}
$$
If $j$ were the first ratio at most $63/64$, then $Y_{j-1}\ge y_j$ and
$Z_j\le1-Y_j+(37/38)p_j$. The quotient
$(Y_{j-1}-Y_j)/(1-Y_j+(37/38)p_j)$ increases as $Y_j$ decreases; at $Y_j=(63/64)Y_{j-1}$ it increases with $Y_{j-1}$. Thus (B) yields $\mu_j T_j\ge\varepsilon$, contradicting $R<0$.

Second, require
$$
 \mu_j z_j^*(2/256)b_1
 \ \ge\ \varepsilon z_1^*V^* B_j(1+p_j).                              \tag{C}
$$
The matched relation and $V=V^*+A(s^*-s)-\sum_{j=2}^6 B_j\Delta_j$ give the exact identity
$$
 b_1(s^*-s)=z_1^*V^*\sum_{j=2}^6 B_j\Delta_j .
$$
Using $Z_j\le1+p_j$, (C) proves $\sum\mu_jT_j\ge\varepsilon(s^*-s)/(2/256)$. Hence $R<0$ forces $s>s^*-2/256\ge17/256$.

## 3. Derivative calculation and arithmetic

At a diagonal trial suppress stars and set $Y=1-s^*$, $d=1/q-V$, $e_i=V\ell_i$ in the notation of the logarithmic lemma. Then $e_0=d/k$, $e_i=(1-a_i)e_{i-1}+a_i Z_i$. To calculate the derivatives, first set $h_6=0$ and recurse backwards
$$
 h_{i-1}=(1-a_i)h_i+ W_i(1/D_i+B_{i+1}/Z_i).
$$
Set $m_1=0$, $Q_i=\prod_{\ell\ge i}(1-a_\ell)$ and recurse forwards
$$
 m_{i+1}=(1-a_i)m_i+e_{i-1}a_i W_i(D_i+Z_i)/(Z_i D_i^2),
$$
$$
 g_i=a_i\left(m_i+\frac{1+h_0}{kQ_i}+1+h_i
      -e_{i-1}\left[\frac{B_{i+1}Y}{Z_i^2}
             +\frac{1+p_iY}{D_i^2}\right]\right).
$$
Indeed the reverse derivative for $\ell_i$ is $1+h_i$, that for $r_i$ is $m_i+(1+h_0)/(kQ_i)$, using $\ell_0=(r_1/q-1)/k$ and $\frac{d}{dx}[x^2/(1-x)]=(1-x)^{-2}-1$ at $x=W_i/Z_i$. The diagonal is substituted only **after** computing unconstrained $z_i$ derivatives.

The C++20 checker represents an enclosure as $c+\sum_{j=1}^7 d_j\xi_j+[-e,e]$, $|\xi_j|\le1$, with integer coefficients on the $2^{-40}$ grid. The same $\xi_j$ is used throughout each box. Products retain the affine terms, allowing eight rounding units and the absolute errors $|c_a|e_b+|c_b|e_a+\operatorname{rad}(a)\operatorname{rad}(b)$ where $\operatorname{rad}(a)=e_a+\sum|d_{a,j}|$. For inversion with $c>r=\operatorname{rad}(a)$ use
$$
 1/(c+h)=1/c-h/c^2+h^2/[c^2(c+h)],\qquad |h|\le r.
$$
The nonnegative remainder lies in $[0,r^2/(c^2(c-r))]$; recenter at its rounded midpoint. The lower enclosure of $1/c^2$ is used for the linear coefficients; charge the full enclosure width times $r$, the upper coefficient times $e$, and eight rounding units. Products use signed 128-bit intermediates; stored magnitudes are checked against $2^{59}$, leaving headroom for sums. Nonpositive-denominator or range exceptions can only force subdivision. Both children of a split must pass.

## 4. Exact replay

The outer diagonal test uses [the existing generator](verify_diagonal_localization.py) at $k$ with [the contact rectangle checker](verify_radial.cpp). The global $R^*$ bound uses [a variant generator](verify_radial_bound.py) that adds $172qV$ to the polynomial's initial base $100000(1-F)$ before denominator clearing, so the polynomial tests precisely
$100000(1-F)+172qV\ge0$. Its [checker](verify_radial_bound.cpp) never defers a box. Both use the directed Bernstein arithmetic described in [DIAGONAL.md](DIAGONAL.md) and have shape $(9,8,7,6,5,4,8)$.

~~~sh
set -o pipefail
g++ -std=c++20 -O3 -march=native -fopenmp verify_radial.cpp -o verify_radial
OPENBLAS_NUM_THREADS=1 python3 -B verify_diagonal_localization.py | ./verify_radial
g++ -std=c++20 -O3 -march=native -fopenmp verify_radial_bound.cpp -o verify_radial_bound
OPENBLAS_NUM_THREADS=1 python3 -B verify_radial_bound.py | ./verify_radial_bound
g++ -std=c++20 -O3 -march=native -fsanitize=undefined -fno-sanitize-recover=all verify_inner_tangent.cpp -o verify_inner_tangent
./verify_inner_tangent
~~~

Reference counts:

- Contact: 64,633 monomials; 2,596 sign leaves, 208 inside, depth 56, 2,803 internal calls.
- Global lower bound: 64,649 monomials; 1,231 sign leaves, zero inside, depth 49, 1,230 internal calls.
- Inner tangent: 135,407 nodes, depth 25; 51,534 quantitative, 13,766 nonnegative and 2,404 alternative-switch leaves.

The exterior of (A) for **physical** profiles needs a separate argument.
