# Seven costs: every ordered interior profit ratio exceeds 3/4 in any strict violation

Assume the active ordered hypotheses of [PROFIT-DROP.md](PROFIT-DROP.md). This note strengthens its threshold to $\rho=3/4$, for every $0<K\le k=462573/100000$. As before the claim is about the true canonical test, not every surrogate. It needs neither a small-switch nor a diagonal localization result.

## Split variables and two reductions

Fix $1\le j\le5$, $n=6-j$, $Y_{j+1}\le\rho Y_j$. Preserve $a,b,S,t,A,B,Z$ as in PROFIT-DROP, but now $V$ means the **actual** tail weight. Write
$$
 y=1-t=S/a,\quad g=V/b,\quad h=g/y,\quad 0<h\le\rho,\quad
 d_0=AB-1-S-V,\quad Z=A(B-1),\quad C=k+1 .
$$
By order $s=1-Y_1\le t$, and $g/\rho\le Y_j\le y$. Put $L=\sum_{i\le j}W_i/D_i\ge L_0=j[(1+S/t)^{1/j}-1]$ using the integral in [SMALL-SWITCH.md](SMALL-SWITCH.md). Let $P,T$ denote the actual contributions of prefix and tail, respectively, divided by $q$. Then $0\le d_0\le d<ks\le kt$. We may exclude a violation whenever either comparison below holds:
$$
 T\le \delta S+Z+(Z-V)L_0,\qquad P+T\le AB,\qquad\delta=11/100.
$$
The first comparison follows from prefix conditioning in PROFIT-DROP, since $1/q-1/P_j\ge Z$ and $d-d_p\ge Z-V\ge0$. The second follows from $AB\le1/q$. It remains to bound $P,T$.

Whenever a constant $c\ge0$ bounds the normalized low coefficients up to a target, the raw running test there is bounded at an active argument $v$ by
$$
 k+c-\frac{cv+d}{e(v)},\qquad e(v)=E(v)/q.
$$
Indeed the capped raw expression equals $k+[c(e(v)-v)-d]/e(v)$, and is increasing because $e(v)/v$ is nondecreasing. The universal choice $C$ follows from six-cost conditioning. At the last prefix cost $c_j$ this gives
$$
 n(c_j)\le c_*=\min\left(C,k+C-\frac{C(1-g/(\rho A))+d_0}{1+S-g/\rho}\right).
$$
Here $c_j=1-P_jY_j\ge1-Y_j/A$ and $e(c_j)=1+S-Y_j$. The fraction $[C(1-z/A)+d_0]/(1+S-z)$ increases with $z$ since $A\ge1+a\ge1+S$, so use $z=g/\rho$. All coefficients contributing to $P$ are at most $c_*$ by monotonicity. If $n=1$ this also holds for the whole tail test, since its only high switch is below $c_6$.

## Prefix

Put $x=(j-1)S/(2j)$, $\beta=(j-2)/(2(j-1))$ for $j\ge2$ and
$$
 H=a\left[\beta x+(1-\beta)\frac{tx}{t+x}\right].
$$
Use $H=0$ for $j=1$. Then
$$
 P\le k S+c_* H-d_0L_0.
$$
If $c_*t\le k$, one may subtract the further quantity $c_*d_0(S-tL_0)_+/k$. To see this, repeat the SMALL-SWITCH Jensen argument with at most $j-1$ earlier costs. Explicitly, $P_{i-1}\le1-X_i/Y_1+\beta(X_i/Y_1)^2$ follows from AM–GM and the quadratic Taylor upper bound on $(1-z/(j-1))^{j-1}$ on $0\le z\le j-1$. Hence
$$
 G_i/D_i\le\frac{\beta X_i+(1-\beta)X_it_i/(X_i+t_i)}y-\frac{d_0}{k}\frac{X_i}{D_i},
$$
using $1/Y_1\le1/y$, $s/Y_1\ge d_0/k$. Jensen applied with weights $W_i/S$ to the two positive terms gives the bound $H$ for their weighted sum without normalization. Opposite covariance gives $\sum W_i X_i/D_i\ge(S-tL)_+$. The expression $-d_0 L-c_*d_0(S-tL)_+/k$ is nonincreasing in $L$ under the stated condition, justifying substitution of $L_0$. For $j=1$ the last correction vanishes. The proof works unchanged if $c_*$ is replaced by any larger nonnegative enclosure satisfying the same condition; otherwise simply omit the correction.

## Tail

Always $T\le CV$. Put
$$
 x'=\frac{n-1}{2n}V,\qquad m=S+x',\qquad z=m+1-g .
$$
Under tail weights $W_i/V$, the mean of $X_i$ is at most $m$ by Cauchy, and that of $t_i$ is at most $1-g$ by $\sum_{i>j} a_iY_i^2\ge V^2/b$. Thus $\sum_{i>j}W_i/D_i\ge V/z$. The same positive-term Jensen bound as in the prefix, now with at most five earlier costs, gives
$$
 T/V\le k+C\left[\frac25 m+\frac35\frac{(1-g)m}{1-g+m}\right]/y-d_0/z .
$$
The square bracket divided by $y$ may be replaced by 1 since $G_i\le D_i$. Also every tail $U_i\ge1-\rho y/A$, giving
$$
 T/V\le k+C-\frac{C(1-\rho y/A)+d_0}{z}.
$$
For $n=1$ the only switch has $D_6=1+S-g$, $G_6=S-g+P_5 g\le S-g+g/A$, so we use instead
$$
 T/V\le k+\frac{c_*(S-g+g/A)-d_0}{1+S-g}.
$$

## Exact replay

Run `python3 -B verify_profit_drop_strong.py` with Python 3.10+ and assertions enabled. The [standalone checker](verify_profit_drop_strong.py) covers $[0,j]\times[0,n]\times[0,1]\times[0,\rho]$ in $(a,b,t,h)$ by recursive binary subdivision. Its floors and ceilings use arbitrary-precision integers on the $2^{-32}$ grid. Both children must pass. The lower bounds on $d_0$ and $Z-V$ use the lower $a,b,t$ and upper $h$ since $A',B'\ge1$ and $A,B\ge1$. The lower root $L_0$ is obtained by exact division at $j=1$, otherwise by 21 bisections accepting only an endpoint verified with integer powers. For $c_*$ use a lower $g/\rho$, the upper $S$ and lower $A,d_0$; at zero lower $h$ the checker simply uses $C$. The last ratio in the $n=1$ case divides an upper numerator by the lower denominator for a nonnegative numerator, otherwise by the upper denominator. Nonnegative clipping of upper bounds only weakens them.

| j | Certified leaves | Calls | Maximum depth |
|---|---:|---:|---:|
|1|8,791|17,581|29|
|2|15,149|30,297|27|
|3|37,197|74,393|29|
|4|161,679|323,357|38|
|5|82,997|165,993|37|

This gives a necessary localization condition, not a proof of the unrestricted seven-cost value.
