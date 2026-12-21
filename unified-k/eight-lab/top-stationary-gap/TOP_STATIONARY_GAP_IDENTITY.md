# Highest-two fixed-survival stationarity via stable divided differences

Exact identity for a true threshold-tree staircase. The quadratic gap and proof certificate, if available, are separate. This note alone does not identify the diagonal minimum or the unrestricted eight-cost value.

## 1. Physical split

Let \(a=(a_1,\ldots,a_i,u,v)\), with \(r\) fixed, \(C=(1+r)/q\), \(A=\sum_j a_j\), \(d=C-1-r-A\), and \(\kappa=(C+dH)/G\) the actual odds at the point. Vary \(u\) keeping \((1-u)(1-v)\) fixed. Use
\[
v'=-(1-v)/(1-u),\quad A'=(v-u)/(1-u),\quad d'=-A'.
\]
Take \(D=d/\kappa\) at the physical point and freeze it when evaluating the raw branch function \(n(t)=n_i(t)\) of LAST-SPLIT. The exact decomposition at fixed \(D\) is
\(G-DH=[G-DH]_{\rm prefix}+u n(0)+v n(u)\).
Recalling that \(F_\kappa=C+dH-\kappa G\) varies with \(d\) while \(\kappa\) is held constant,
\[
\begin{aligned}
F_\kappa'(u)/\kappa
&=-n(0)-v'n(u)-vn'(u)-\frac{v-u}{1-u}\frac{H}{\kappa}\\
&=n(u)-n(0)-u n'(u)
  -(v-u)\left[n'(u)+\frac{n(u)+H/\kappa}{1-u}\right].\tag{1}
\end{aligned}
\]
At the point \(F_\kappa'=G\,\partial_u[(C+dH)/G]\). In particular a global interior minimizing diagonal is stationary for (1), even though it need not be stationary for the fixed comparison residual at a different \(K\). The full direction is an open direction in the positive hazard domain, not a claim about constrained stationarity at an ordering boundary.

When \(D\le r\) and \(\kappa\le91/20\), UNIFORM and ENDPOINT imply \(n'>0\), \(n''<0\) throughout the physical step \([0,u]\), with the endpoint derivatives from within that step. Thus the denominator
\[
W=n'(u)+[n(u)+H/\kappa]/(1-u)
\]
is strictly positive. Put \(Q=e+t\), \(e=r+\sum_{j=1}^i a_j\). The numerator \(n(u)-n(0)-u n'(u)\) is \(\int_0^u t[-n''(t)]\,dt>0\). This gives strict ordering of the top two at such a stationary point and the exact size equation \(v-u=u^2 E_i(0,u)/W\), where \(E_i\) is defined below. Also \(t\mapsto Q^2 n'(t)\) is nonincreasing, by ENDPOINT. Since
\[
-n''(t)\ge\frac{2(e+u)^2 n'(u)}{(e+t)^3},
\]
direct integration gives the analytically improved lower bound \(E_i(0,u)\ge n'(u)/e\).

## 2. Stable recursion, any finite prefix

For any evaluation sites \(t_0,t_1\) in a physical step of one and the same prefix, let \(S_i(t_0,t_1)=n_i[t_0,t_1]\) and \(E_i(t_0,t_1)=-n_i[t_0,t_1,t_1]\). Brackets are divided differences, extended to coincident points by the usual derivative limit; \(E_i=({S_i}-n_i'(t_1))/(t_1-t_0)\). The formulas below work for either ordering of \(t_0,t_1\). For each child let \(h_j=a_j P_i/P_j\), \(s_{jk}=h_j(1-t_k)\), \(g_{jk}=a_j-s_{jk}\), \(N_{j0}=n_{j-1}(s_{j0})\), \(S_j^{\rm c}=S_{j-1}(s_{j0},s_{j1})\), \(E_j^{\rm c}=E_{j-1}(s_{j0},s_{j1})\). Set \(Q_k=e+t_k\).

For the empty prefix,
\[
S_0=D/(Q_0 Q_1),\qquad E_0=D/(Q_0 Q_1^2).
\]
For a nonempty prefix,
\[
\begin{aligned}
S_i&=\frac{D+\sum_j[(h_j(1+e)-a_j)N_{j0}-Q_0 h_j g_{j1}S_j^{\rm c}]}{Q_0 Q_1},\\
E_i&=\frac{S_i+\sum_j h_j^2(S_j^{\rm c}+g_{j1}E_j^{\rm c})}{Q_1}.\tag{2}
\end{aligned}
\]
For the first formula take the first divided difference of
\(Q n_i=Q-D+\sum_j g_j n_{j-1}(s_j)\).
Its right side is \(1+\sum_j(h_jN_{j0}-h_jg_{j1}S_j^{\rm c})\), while the left is \(n_i(t_0)+Q_1 S_i\). Substitute \(n_i(t_0)\) from the original recurrence and use \(Q_0 h_j-g_{j0}=h_j(1+e)-a_j\). For the repeated-right second difference, the left is \(S_i-Q_1 E_i\). The right term from \(g_j n_{j-1}(s_j)\) is \(-h_j^2(S_j^{\rm c}+g_{j1}E_j^{\rm c})\) by the product formula and the affine child map. This proves (2) without dividing a small interval by \(u^2\). For the required comparisons \(S_i,E_i\ge0\), since in each child the entire included interval is within the physical step preceding its rank's cost, and ENDPOINT applies there. Similarly \(n_i(t)\in[1-D/Q,1+p_i]\) and \(n_i'(t)\le(p_i+D/Q)/Q\) by the derivative of \(Q n_i\) and \(\sum_j h_j(1+p_{j-1})=p_i\) from LAST-SPLIT.

An exact Fraction replay comparing (1) to the physical full tree at its own odds, and (2) to independently evaluated literal path sums with two derivatives, is in verify_top_gap_replay.py. It evaluates ascending, descending and coalescing sites for 160 profiles.