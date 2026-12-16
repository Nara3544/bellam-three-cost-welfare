# Ordered-profile logarithmic penalty for profit variation

Suppose \(0<a_i<1\), \(0<Y_m\le\cdots\le Y_1<1\), \(t_i=1-Y_i\), \(W_i=a_iY_i\), \(X_i=\sum_{j<i}W_j\), \(D_i=X_i+t_i\), \(S=\sum W_i\), \(A=\sum a_i\), \(t=1-S/A\). Thus \(t=\sum a_i t_i/A\). Define \(T(z)=t_i\) for \(X_i\le z<X_i+W_i\) and
\[
 V=\sum_i a_i(t_i-t)^2,\qquad
 R=t(S+t)\int_0^S\frac{(t-T(z))^2}{(z+t)^2(z+T(z))}\,dz,\qquad
 H=\sum_i\log(1+W_i/D_i)-\log(1+S/t).
\]
Let \(P=\sum_i W_i\sum_{j<i}W_j(t_i-t_j)/D_i\). The following estimates control all jumps by the logarithmic gap even when \(t_i<t\) in early rows:
\[
 \boxed{P+V+R/2\ \le\ t(S+t)H.}
\]

## Proof

At each jump \(i\ge2\) write \(X=X_i,\ \Delta=t_i-t_{i-1},\ u=t_i\). Since \(D_j\ge X+u\) for all \(j\ge i\), changing the order of summation gives
\[
 P=\sum_{\rm jumps} X\Delta\sum_{j\ge i} W_j/D_j
 \le \sum_{\rm jumps} \frac{X\Delta(S-X)}{X+u}.
\]
The weighted mean identity is \(\int_0^S(t-T)\,dz=\sum W_i(t-t_i)=V\).
Expand
\[
 \frac1{z+T}-\frac1{z+t}
 =\frac{t-T}{(z+t)^2}+\frac{(t-T)^2}{(z+t)^2(z+T)}.
\]
Writing \(t-T(z)=V/S+\sum_{\rm jumps}\Delta((S-X)/S-\mathbf1_{z\ge X})\) and integrating yields exactly
\[
 t(S+t)H=V+R+\sum_{\rm jumps}\frac{X\Delta(S-X)}{X+t}.
\]
For \(u\ge t\) the contribution on the right already dominates the matching term of the upper bound on \(P\). For \(u<t\) the shortfall is
\[
 \frac{X\Delta(S-X)(t-u)}{(X+u)(X+t)}.
\]
For each \(z\) we have
\[
 (t-T(z))^2\ \ge\ 2\!\!\sum_{\rm jumps:\,X>z,\ u<t}\!\!\Delta(t-u).
\]
Indeed these are disjoint right-endpoint rectangles under \(t-v\) on the segment from \(T(z)\) to \(t\) when \(T(z)<t\), and otherwise the sum is empty. Since \(T(z)\le u\) for \(0\le z<X\),
\[
 \int_0^X\frac{dz}{(z+t)^2(z+T(z))}
 \ge\frac1{X+u}\int_0^X\frac{dz}{(z+t)^2}
 =\frac{X}{t(X+t)(X+u)}.
\]
Summing these contributions, \(R/2\) covers the entire shortfall because \(S+t\ge S-X\). This proves the estimate.

## Quadratic companion

For \(L=\sum W_i/D_i\), the exact identity is
\[
 \sum_i W_i X_i^2/D_i
 =\tfrac12(S^2-\sum_i W_i^2)-tS+t^2L+
 \sum_i W_i(t-t_i)(X_i-t)/D_i.
\]
The last term is bounded above by
\[
 \frac{S-t}{S+t}\,V+\frac{3-2\sqrt{2}}{t}\,(1-t_1)V.
\]
To see this, replace \(D_i\) by \(X_i+t\) in that last term, leaving the remainder
\(W_i(t-t_i)^2(X_i-t)/[(X_i+t)D_i]\).
The replaced sum is at most \((S-t)V/(S+t)\) by opposite covariance of \(t-t_i\) and the increasing \((X_i-t)/(X_i+t)\) under the weights \(W_i\). For \(X_i>t\), the remainder coefficient is bounded by \((X_i-t)/[X_i(X_i+t)]\le(3-2\sqrt2)/t\); negative terms can be dropped. Finally \(\sum W_i(t-t_i)^2\le(1-t_1)V\). These inequalities give an analytic simplification of a necessary condition only. They do not settle the remaining localization problem.

A sharper coefficient for \(V\) in this quadratic companion is
\[
 1-\frac{2mt}{S}\left((1+S/t)^{1/m}-1\right)
 +\frac{1-t_1}{(\sqrt{2t}+\sqrt{t+t_1})^2}.
\]
Indeed the opposite-covariance estimate uses the actual weighted mean
\(1-(2t/S)\sum W_i/(X_i+t)\), and the product of \(1+W_i/(X_i+t)\) telescopes to \(1+S/t\); apply AM–GM. In the remainder use \(D_i\ge X_i+t_1\) and maximize \(z/[(z+2t)(z+t+t_1)]\) for \(z=X_i-t\ge0\).
