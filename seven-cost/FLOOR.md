# Seven costs: the small-atom deletion lemma

Under the active ordered hypotheses of [MASS.md](MASS.md), any violation for $K\le k=462573/100000$ must have
$$
 \boxed{a_i>1/128\quad\text{for all six positive costs}.}
$$
The key comparison deletes an **arbitrary** step while preserving every other price and every surviving high switch. It uses the [global six-cost forced inequality](SIX-FORCED-AUX.md) at $k'=2367/500$, **not** just the six-cost true-value theorem. It does not assume an unrestricted seven-cost reduction.

## 1. Preliminary localization

Write $A=\sum a_i$, $E=\sum W_i$ (this is $S$ in MASS), $t=1-E/A$, $q=\prod(1-a_i)$, $d=1/q-1-E$. Suppose $a_r=z\le z_0=1/128$. By MASS, $3/8<A<3/4$ and $t<9/32$. We first establish the extra conditions
$$ E>E_0=7/20,\qquad d>d_0=3/25. $$
Use the same interpolation as in MASS, but bound
$$
 q\le(1-z_0)(1-(A-z_0)/5)^5,\qquad
 m\le5E/12-\frac3{5E}(E/6-z_0(1-r_*))_+^2 ,
$$
where $r_*\le d/k$ is the constant lower bound in each checker box. The first product **increases** in the singled-out coordinate below $A/6$, and the second bound follows from $W_r\le z_0(1-r_*)$ by Cauchy on the other five weights. Use the right side as the mean abscissa enclosure in MASS. The exact checker below discards a box if both displayed extra conditions hold or if a strict violation is impossible.

## 2. A price-preserving deletion

Take the unrelaxed forced state $h$ of [the ordered recurrence](../six-cost/ORDERED.md) at $k$, with cost denominators $Z_i$ left unchanged. Thus
$$
 e(v)=\sum_i f_i(v-c_i)^+/q,\qquad
 h(v)=k+\frac{\sum_{0<c_i<v} f_i(v-c_i)h(c_i)/q-d}{e(v)} .
$$
The zero atom enters $e$ but not the numerator. By activation $h(s)>0$, and the forced state is increasing, bounding the true score above. At cost $c_i$ write $Z_i=e(c_i)$ and at its high switch $D_i=e(U_i)$. Use $y=Y_r$, $w=zy$, $S=\sum_{i<r}W_i$, $T=\sum_{i>r}W_i$, $E=S+w+T$, $D=D_r=S+1-y$, $Z=Z_r=D+w$.

Delete $a_r,Y_r$ and replace each subsequent $Y_i$ by $(1-z)Y_i$. The profits remain nonincreasing. The products $P_i$ for surviving later costs increase by a factor $1/(1-z)$, so all surviving prices and high switches stay fixed. Write tildes for this six-cost instance at $k'=k+\delta$, $\delta=10827/100000$. Then $\tilde q=q/(1-z)$; normalized masses $f_i/q$ stay unchanged before $r$ and multiply by $1-z$ after $r$. Hence
$$
 \tilde d=(1-z)d-z Z,\qquad
 \tilde e(v)=
 \begin{cases}
 e(v),&v\le c_r,\\
 (1-z)e(v)+z Z,&v\ge c_r .
 \end{cases}
$$
The gain formula follows by continuity at $c_r$ and the scaled slopes on every later price interval. The mean formula follows by $\tilde d=1/\tilde q-1-S-(1-z)T$.

Let $\Delta(v)=\tilde h(v)-h(v)$. Below and at $c_r$, induction over price intervals gives
$$ \Delta(v)\ge \delta+z(d+Z)/e(v)\qquad(0<v\le c_r). $$
Above $c_r$ we claim
$$
 \Delta(v)\ge\delta+z\frac{d+Z-k(e(v)-Z)}{\tilde e(v)}
 \ge \delta-\frac{zk}{1-z}>0.                                      \tag{1}
$$
To prove this, assume $\Delta(c_i)\ge0$ at all earlier surviving costs. Subtract the two raw forced recurrences, dropping the terms with nonnegative earlier differences. This gives
$$
 \tilde e(v)(\Delta(v)-\delta)
 \ge z\left[d+Z-Z(h(v)-h(c_r))-\eta\frac{v-c_r}{P_{r-1}}\right],
 \quad \eta=k-L_{r-1}/Z ,
$$
where $L_0=d$, $L_i=(1-a_i)L_{i-1}+a_i k Z_i$. Indeed the pre-$r$ numerator at $c_r$ equals $d+Z(h(c_r)-k)$, its slope is $A_{r-1}/P_{r-1}$ in the ordered recurrence notation, and $h(c_r)=A_{r-1}+\eta$. The deleted atom has $(1-z)f_r/q=z/P_{r-1}$.

It remains to bound the last two subtractions by $k(e(v)-Z)$. On each interval following $c_j$ with $j\ge r$, put $p=P_j/P_{r-1}$. Differentiating their sum with respect to $e$ gives
$$
 \frac{Z L_j}{e^2}+\eta p
 \le \frac{L_j}e+\eta p
 \le p L_{r-1}/Z+(1-p)k+\eta p=k .
$$
The second inequality uses the convex-combination recurrence for $L_j$ and $Z\le Z_\ell\le e$ for $r\le\ell\le j$. Integrate continuously from $c_r$. This proves (1) and closes the induction.

## 3. Score comparison

Write $F=q\sum W_i h(U_i)$ and $\tilde F$ for the corresponding six-cost forced score. Under the strict-violation hypothesis $F>1$, while $\tilde F\le1$ by SIX-FORCED-AUX. Set $L=\sum_{i<r}W_i/D_i$. For the prefix, use $\tilde q/q=1/(1-z)$, the lower bound for $\Delta$ and $h(U_i)\ge k-d/D_i$. In the suffix the factor $1-z$ in the new $W_i$ cancels the changed zero mass. Rewrite (1) as
$$
 \Delta(v)\ge\delta+z\left[-\frac{k}{1-z}+
 \frac{d+(1+k/(1-z)) Z}{\tilde e(v)}\right].
$$
Since $\tilde e(v)\le1+E$ for $v\le1$, summing these inequalities gives
$$
 \frac{\tilde F-F}{qz}\ge
 \frac\delta z(E-w)+\frac{kS+ZL}{1-z}
 -\frac{kT}{1-z}+\frac{[d+(1+k)Z]T}{1+E}-y h(U_r).
$$
Moreover $h(U_r)\le(1+S)(k-d/D)$. Indeed its earlier coefficients are at most $h(U_r)$, so $h(U_r)U_r\le kD-d$. As $P_{r-1}^{-1}\ge1+\sum_{i<r}a_i\ge1+S$, we have $U_r=1-P_{r-1}y\ge D/(1+S)$. Finally $y(1+S)\le1-D+2S$, $0\le k-d/D\le k$, and $ZL\ge S$. Use $T=E-w-S$ and cancel the $2kS$ to conclude
$$
 \frac{\tilde F-F}{qz}\ge
 U+S+\frac{[d_0+(1+k)D](E_0-z_0-S)_+}{1+E_0}
 -(1-D)(k-d/D),\qquad
 U=\left(\frac\delta{z_0}-\frac{k}{1-z_0}\right)(E_0-z_0)>0 .
$$
Here $(E-w-S)/(1+E)$ increases with $E$ and decreases with $w$. If $D\ge1$ the result is already positive. Otherwise substitute $d_0$ for $d$ in the last term. The minimum over $S\ge0$ is at $S=0$ or $S=E_0-z_0$. Both endpoints have form
$$
 a-k-d_0+bD+d_0/D\ge a-k-d_0+2\sqrt{b d_0}>0,
$$
with respectively $(a,b)=(U+(E_0-z_0)d_0/(1+E_0),k+(1+k)(E_0-z_0)/(1+E_0))$ and $(U+E_0-z_0,k)$. Both strict signs are checked by squaring rational numbers. This contradicts $\tilde F\le1<F$.

## Replay

Run `python3 -B verify_floor.py` with Python 3.10+ and assertions enabled, in addition to the dependencies above. The [checker](verify_floor.py) uses the same directed integer enclosures as MASS, with the two displayed tiny-coordinate substitutions, followed by rational arithmetic for both endpoint tests. Output: 698 leaves, 1,395 calls, depth 17, PASS 1/128.
