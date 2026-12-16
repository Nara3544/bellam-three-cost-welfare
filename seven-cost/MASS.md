# Seven costs: localization of every hazard and the total mass parameter

Under the active ordered hypotheses of [PROFIT-DROP.md](PROFIT-DROP.md), every strict violation for $K\le k=462573/100000$ satisfies
$$
 \boxed{0<a_i<1/4,\quad 3/8< A=\sum_i a_i <3/4,\quad t=1-S/A<9/32,\quad S=\sum_i W_i .}
$$
Here $a_i=f_i/F_i$ is a conditional mass, not the unconditional atom $f_i$. This is an independent necessary condition; the seven-cost reduction does not follow from it alone.

## Interpolating the two gain bounds

Use $t_i=1-Y_i$, $W_i=a_iY_i$, $X_i=\sum_{\ell<i}W_\ell$, $D_i=X_i+t_i$, $G_i=X_i-(1-P_{i-1})Y_i$, $s=t_1$, $y=1-t=S/A$. Let $C=k+1$, $\beta=2/5$,
$$
 L=\sum_i W_i/D_i,\qquad H=\sum_i W_i G_i/D_i,\qquad
 B=(1+S/t)^{1/6},\qquad L_*=6(B-1).
$$
Pick constants $\underline d\in[0,d]$, $r\in[0,\underline d/k]$ where $d=q^{-1}-1-S$. Activation implies $r\le s\le t$. The ordered capped canonical comparison in [SMALL-SWITCH.md](SMALL-SWITCH.md) yields $J/q\le kS+CH-\underline d L$, as well as $J/q\le CS$. Write $m$ for **any** upper bound on $\sum_iW_i X_i/S=(S^2-\sum_iW_i^2)/(2S)$; usually use $m=5S/12$.

First, as in SMALL-SWITCH, the elementary quadratic AM–GM bound gives
$$
 H\le A\left(\beta m+(1-\beta)\frac{tm}{t+m}\right)-r(S-tL).
$$
Indeed the positive part is obtained by Jensen under weights $W_i/S$ with $1/Y_1\le1/y$. The negative part uses $s/Y_1\ge r$, $\sum_i W_iX_i/D_i\ge S-tL$ and nonnegativity of $X_i/D_i$.

For the other bound, write $A_i=\sum_{\ell<i}a_\ell$. Then
$$
 yG_i\le\sum_{\ell<i}W_\ell(t_i-t_\ell)+\beta X_i^2 .
$$
To see this, $1-P_{i-1}\ge A_i-\beta A_i^2$ by AM–GM padded to five terms and a quadratic Taylor upper bound, so
$G_i\le\sum_{\ell<i}a_\ell(t_i-t_\ell)+\beta A_i^2Y_i$.
Under weights $a_\ell/A$ over **all six** costs, both $Y_\ell$ and $(t_i-t_\ell)_+$ are decreasing, so their covariance is nonnegative. This proves the comparison for the first term. Also $X_i\ge A_i\max(y,Y_i)$ by order, which handles the second.

Now apply [the logarithmic penalty and its quadratic companion](logarithmic_penalty.md). In that note's notation put $P=\sum_i W_i\sum_{\ell<i}W_\ell(t_i-t_\ell)/D_i$, $V=\sum_i a_i(t_i-t)^2$, and $\Delta=\sum_i\log(1+W_i/D_i)-\log(1+S/t)$. We have
$$
 P+V\le t(S+t)\Delta,\qquad
 \sum_iW_i X_i^2/D_i\le S(m-t)+t^2L+(1+0.172/t)V .
$$
The latter uses $3-2\sqrt2<0.172$. AM–GM and $\log u\le u-1$ imply $0\le\Delta\le (L-L_*)/B$; in particular $L\ge L_*$. With $w=\max(t,\beta(t+0.172))$, combine the estimates to get
$$
 H\le\frac{\beta\,[S(m-t)+t^2L]+w(S+t)(L-L_*)/B}{y}.
$$

For any lower endpoint $0\le L_0\le L_*$ set
$$
 F_1=A\left(\beta m+(1-\beta)\frac{tm}{t+m}\right)-r(S-tL_0),\quad
 c_1=rt,\qquad
 F_0=\frac{\beta[S(m-t)+t^2L_0]}y,\quad
 c_0=\frac{\beta t^2+w(S+t)/B}y.
$$
Both bounds have the form $H\le F_i+c_i(L-L_0)$; for the second this weakens $L_*$ to $L_0$. Any convex interpolation with $\theta\in[0,1]$ and $C(\theta c_0+(1-\theta)c_1)\le\underline d$ thus proves
$$
 J/q\le kS-\underline d L_0+C(\theta F_0+(1-\theta)F_1).
$$
This argument does not require $F_0$ or $F_1$ to be nonnegative.

## Two-dimensional enclosure

For a general point use $q\le(1-A/6)^6$. Once $3/8<A<3/4$ is established, suppose some $a_i\ge z=1/4$. AM–GM on the other five gives
$$
 q\le(1-z)(1-(A-z)/5)^5,
$$
because the same product as a function of the singled-out coordinate decreases above $A/6$. In either bound, write $Q(A)$ for the right side. Then $1/Q(A)-1-A(1-t)$ increases in both arguments as $(1/Q)'\ge1$. This provides a boxwise lower $\underline d\ge0$, truncating negative lower enclosures to zero.

In the singled-out case $W_i\ge z-At+(A-z)r$ since the other five $t_\ell$ are at least $r$. By Cauchy on their weights, we can improve $m$ to
$$
 m=5S/12-\frac{3}{5S}\left(z-At+(A-z)r-S/6\right)_+^2 .
$$

Run `python3 -B verify_mass.py` under Python 3.10+ with assertions enabled. The [integer checker](verify_mass.py) recursively covers closed rectangles in $A,t$ on the $2^{-36}$ grid. It uses both children of every split, enclosing $S$, $m$, $\underline d$ as above. The root lower bound $b\le B$ comes from 22 exact bisections; each accepted value is tested by integer powers. It takes the constants $L_0=6(b-1)$ and $r=\lfloor\underline d/k\rfloor_{\rm grid}$. The latter is held fixed even in signed products. It accepts a box by the cap $CS$, by the activation exclusion $\underline d>k\,t_{\max}$, or by the interpolation. In the latter case it rounds slopes and intercepts up, uses $\theta=0$ or $1$ when possible, and otherwise rounds the admissible mixing weight down with upper slopes and upper $C$. Only when the upper $F_0$ is below the upper $F_1$ does it increase $\theta$. Every accepted score bound is compared with a lower bound for $1/q$.

| Excluded region | Certified leaves | Calls | Maximum depth |
|---|---:|---:|---:|
| $A\le3/8$ | 559 | 1,117 | 20 |
| $A\ge3/4$ | 290 | 579 | 18 |
| $3/8\le A\le3/4,\ t\ge9/32$ | 590 | 1,179 | 17 |
| $3/8\le A\le3/4,\ t\le9/32,\ \max a_i\ge1/4$ | 4,054 | 8,107 | 15 |
