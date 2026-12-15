# A one-parameter comparison proof for the unrestricted welfare lower bound

This is a separate proof for **true welfare**, not the estimate for relaxed welfare. It needs the canonical fixed-point theorem for true losses ([CANONICAL.md](../CANONICAL.md)), but no form of extremizer, top price, or continuity of seller densities. It is sufficient to use the least-acceptance choice among buyer profit maximizers, including opt-out at zero profit, since any other choice increases achieved gains. All seller laws are nonnegative with finite mean.

## 1. An explicit upper comparison for the canonical reserve

Fix a candidate guarantee $g$, write $a=(1-g)/g$, $A=1/a$. A zero seller mean is trivial. Rescale prices to $a\,\mathbb E C=1$, so the mean is $A$. Put $E(r)=\int_0^r F(p)\,dp$. For each $s>0$ there is a unique $r(s)$ with $E(r(s))=s$. Write
$$x(s)=1/F(r(s)).$$
This is finite, nonincreasing, right continuous and at least 1. On any compact positive level interval $r$ is Lipschitz, with a.e. derivative $x$ (e.g. use the right derivative $F$ of $E$). Thus $r(t)-r(s)=\int_s^t x$. At zero the limiting price might be positive; the inequality needed here is
$$\int_0^t x\le r(t)\le t+A,$$
the last step following from $E(r)\ge r-A$.

The canonical prefix $N$ at loss $1-g$ vanishes through $r(1)$. Its update is the clipped running maximum over $v>r(1)$ of
$$g-g/E(v)+S_N(v)/E(v),\qquad S_N(v)=\int_{R<v} L(R,v)\,dN(R),$$
where $L$ is the actual lost gain from trade. The operator preserves pointwise order and its iterates from zero converge on every finite horizon. The update can act on nonnegative continuous nondecreasing prefixes without a unit mass restriction. The canonical theorem gives a guarantee of $g$ as soon as $N\le1$ everywhere.

Define a comparison prefix $M$ by zero up to $r(1)$ and density $gD(z)\,dz$ in level coordinates above it, where
$$D(z)=\frac1z-\frac{x(z)}{z^2}\int_1^z\frac{ds}{x(s)}\ \ge\ \frac1{z^2}.$$
The inequality is monotonicity of $x$. For a buyer of level $S=E(v)>1$, at a reserve $r(z)<v$ the actual gains dominate those from trading precisely at the reserve, which are $z+[r(S)-r(z)]/x(z)$. The latter gains integrated against $D$ equal $S-1$. Indeed the integral starts at zero and has derivative
$$ S D(S) + x(S)\int_1^S D(z)/x(z)\,dz =1$$
a.e., since $D(z)/x(z)$ is the derivative of $z^{-1}\int_1^z 1/x(s)\,ds$. Differentiation is justified by local absolute continuity and Fubini. Thus $S_M(v)\le S M(v)-g(S-1)$, so the raw update for $M$ is at most $M(v)$. The running maximum obeys the same bound. Hence $N\le M$ by iteration. By monotonicity of the shade functional (the missed-price cutoffs in CANONICAL.md), $S_N(v)\le S_M(v)$.

Use the *actual* optimal profit
$$P(z)=\sup_{z\le s\le S}\frac{\int_s^S x(u)\,du}{x(s)}.$$
This is the true price menu because $s=E(p)$ for each feasible bid $p\in[r(z),v]$. Even with jumps, if the least optimal price is $p$, actual gains are $P(z)+E(p)\ge P(z)+z$. Therefore
$$ S_N(v)/g\le \int_1^S (S-z-P(z))D(z)\,dz=:J(S).$$
It suffices to prove
$$J(S)\le 1+aS\qquad \text{for every }S>1. \tag{1}$$
Indeed then the canonical raw value at every such $v$ is at most $g-g/S+g(1+aS)/S=1$, and lower values cannot create a positive initial prefix. This argument does not truncate the buyer support. Beyond any true upper seller cost $T$, $x=1$ automatically, so no fictitious price restriction is imposed.

## 2. The scalar profit floor and compact parameter range

For $1\le z<S$, $0<P(z)\le S-z$: all ratios in its definition are at most $S-s$ by monotonicity. For $p=P(z)$, $Y(s)=\int_s^S x$ satisfies $x(s)\ge Y(s)/p$ on $[z,S]$. Since $Y(S-p)\ge p$ and $Y'=-x$ a.e., integrating the differential inequality back to $z$ gives $Y(z)\ge p\exp((S-z)/p-1)$. This includes $S-z=p$, when the integration interval is empty. Also $\int_0^z x\ge z x(z)\ge zY(z)/p$, hence
$$(z+p)\exp((S-z)/p-1)\le S+A. \tag{2}$$
The left side strictly decreases in $p\in(0,S-z]$ by its logarithmic derivative $1/(z+p)-(S-z)/p^2<0$. It ranges from infinity to $S$, so the unique equality root is a proven lower bound for the profit. At $z=S$ profit and loss are zero, and no root is needed.

The gap $G(z)=S-z-P(z)$ is nonnegative and nonincreasing. For $z\le t\le S$, offers from $s\in[z,t)$ have profit at most $t-s+\int_t^S x/x(t)\le t-z+P(t)$; later offers have profit at most $P(t)$. Thus $P(z)\le t-z+P(t)$, proving the claim. Writing $d=S-z-p$, the elementary inequality $\exp(d/p)\ge1+d/p+d^2/(2p^2)$ in (2) gives $A\ge d^2/(2p)$, hence $G(z)\le\sqrt{2AS}$. Moreover $\int_1^z x^{-1}\ge z-1-A$ because $1-1/x\le x-1$ and $\int_0^z(x-1)\le A$. Consequently $D(z)\le\min(1/z,(1+A)/z^2)$ and $\int_1^S D\le\log(1+A)+1<3$ for $A\le4$ (use $e^2>5$). In particular (1) holds for $S\ge 1152$ whenever $A\le4$: $3\sqrt{2AS}\le aS$ for $S\ge18A^3$. Near $S=1$ one may use $J(S)\le\int_1^S(S-z)\,dz=(S-1)^2/2$; in particular all $S\le2$ pass.

For $L\le S\le U$, keep the actual seller curve $x$ through $S$, then extend by 1 above $S$ up to $U$ if needed. This preserves $\int_0^U x\le U+A$; the value at the single join point may either be kept, or changed to 1. With the former convention, the feasible profits at $z\le S$ increase by at most $U-S$, since the extra part divides by $x(s)\ge1$ on old offers, and new offers are worth at most $U-S$. Thus the extended gaps weakly increase, $D$ stays unchanged a.e. below $S$, and the added integrand is nonnegative. It suffices to bound $J(U)\le 1+aL$ uniformly over all nonincreasing $x\ge1$ with this budget. This comparison is only an analytic enlargement for the certificate; it does not assert the original seller must have ended its support there.

## 3. A finite dual check on each parameter interval

For fixed $U>1$ choose any mesh $1=t_0<\cdots<t_n=U$, widths $h_i=t_{i+1}-t_i$. On each cell set $C_i=(U-t_i-p_i)/t_i^2$, where $0<p_i\le U-t_i$ is any certified floor from (2) at $t_i$, i.e. $(t_i+p_i)\exp((U-t_i)/p_i-1)\ge U+A$. The trivial $p_i=0$ can also be used. Then $0\le G(z)/z^2\le C_i$ on this cell by gap monotonicity. Set $f=\log x$, nonnegative nonincreasing with $f(1)\le\log(1+A)$. Choose piecewise constant $w_i\ge0$ such that $\int_1^{t_j}w\le1-1/t_j$ at every endpoint. The same holds at intermediate points by concavity of $1-1/t$. Because $P$ is nonnegative nonincreasing, $\int_1^U P(z)/z^2\,dz\ge\int_1^U w(z)P(z)\,dz$; use the layer cake formula. Each $P(z)$ is at least the own-reserve profit $\int_z^U\exp(f(t)-f(z))\,dt$.

Splitting $D(z)=z^{-2}+z^{-2}\int_1^z[1-\exp(f(z)-f(s))]\,ds$ (the integrand in brackets is nonnegative) gives
$$
J(U)\le U-1-\log U+\int_1^U C(t)(t-1)\,dt
-\int_{1<s<t<U}(w(s)+C(t))\exp(f(t)-f(s))\,ds\,dt.
\tag{3}
$$
We have used the true price menu both for the root floors and for the weighted profit term; no identification of bid and reserve is assumed.

For $\mu\ge0$ add the nonnegative quantity $\mu[U+A-e^{f(1)}-\int_1^U e^{f(t)}dt]$ to (3). This follows from $\int_0^1 x\ge x(1)$. Choose positive reference values $X_i$ on cells and $X_*=X_0$ for the point 1. Bound every exponential below by its tangent at the corresponding reference log; for example $e^{f(t)-f(s)}\ge (X_j/X_i)[1+f(t)-f(s)-\log(X_j/X_i)]$ in cells $i,j$. The resulting upper bound equals
$$
 U-1-\log U+\sum_i C_i h_i(t_i-1+h_i/2)+\mu(U+A)-V
 +b_*[f(1)-\log X_*]+\int_1^U b(t)[f(t)-\log X(t)]\,dt,
\tag{4}
$$
where $V$ is the total weighted exponential cost at the reference:
$$
 V=\mu(X_*+\sum_i h_iX_i)+\sum_{i<j}h_i h_j(w_i+C_j)X_j/X_i+\tfrac12\sum_i h_i^2(w_i+C_i).
$$
Here $b_*=-\mu X_*$ and for $t=t_i+u$ in cell $i$,
$$
 b(t)=\sum_{j>i}h_j(w_i+C_j)X_j/X_i
 -\sum_{j<i}h_j(w_j+C_i)X_i/X_j
 -\mu X_i +(w_i+C_i)(h_i-2u).
$$
This coefficient is the outgoing minus incoming pair contribution, minus the budget derivative. The same-cell integral of its last term is zero. For the still unknown $f$ use
$$
 b_*f(1)+\int b(t)f(t)dt
 \le \log(1+A)\max\{0,\sup_{1\le s\le U}(b_*+\int_1^s b(t)dt)\}.
\tag{5}
$$
Indeed every positive superlevel set is a prefix, possibly just the initial point. On each cell the primitive is a concave quadratic whose maximum can be checked at the endpoints and, if applicable, its unique stationary point. All remaining quantities in (4) are explicit finite sums. Any rational trial $X,w,\mu,p$ may be used once the indicated inequalities are checked. No numerical optimizer needs to be trusted.

## 4. Replay with integers only

Run `python3 verify.py proof.json` without optimization flags. A record is $[U,\mu,\text{rows}]$, each row $[t_{i+1},X_i,p_i,W_i]$ with $W_i=h_iw_i$ the cell weight, not its density. Every stored integer represents the indicated number times $Q=10^{12}$. The checker enforces the mesh, budget on weights, $\mu\ge0$ and $X_i\ge X_{i+1}\ge 1$ and also uses $X_n=1$, $X_*=X_0$. In all formulas below the letters denote the true unscaled values. The formula for $C_i$ is rounded **up** to the next multiple of $1/Q$, still valid because it multiplies a nonnegative difference in (3). For $p_i>0$ its floor test uses the order-16 Taylor sum as a rational **lower** bound on $\exp((U-t_i-p_i)/p_i)$; its argument is nonnegative. The Horner integer polynomial for that sum is multiplied by $16!\,p_{\rm int}^{16}$.

Here are the algebraic simplifications connecting (4) to the checker. For any mesh endpoint $s$, let $G_s=b_*+\int_1^s b$ (a primitive, distinguished from the gap $G(z)$ in §2). All pair interactions entirely to its left cancel, so
$$
G_s=Y_sR_s + D_sB_s-\mu M_s,\quad
Y_s=\int_s^U X,\quad R_s=\int_1^s w/X,\quad
D_s=\int_s^U CX,\quad B_s=\int_1^s 1/X,\quad
M_s=X_*+\int_1^s X.
$$
These symbols with subscript $s$ are just prefix and suffix sums at the reference curve, unrelated to the reserve density $D(z)$. On a cell the primitive differs from its linear chord by $(w_i+C_i)u(h_i-u)\le P_i/4$ where $P_i=h_i(W_i+h_i C_i)$. Thus (5) is bounded above by
$$2\max\big(0,\max_i[\max(G_{t_i},G_{t_{i+1}})+P_i/4]\big),$$
using $\log(1+A)<2$. By summation by parts the reference-log correction remaining in (4) is
$$
-b_*\log X_*-\int b\log X
=-\sum_i G_{t_{i+1}}\log(X_i/X_{i+1})
\ \le\ \sum_i\max(0,-G_{t_{i+1}})(X_i-X_{i+1})/X_{i+1}.
$$
Finally, the cross-cell part of $V$ equals $\sum_i(W_iY_{t_{i+1}}+h_iD_{t_{i+1}})/X_i$, and its same-cell part is $\frac12\sum_iP_i$. For $U=2^ky$, $1\le y<2$, compute $\log U=k\log 2+\log y$ from below by keeping the first 12 positive terms in $\log s=2\sum_{i\ge1,\ i\text{ odd}}((s-1)/(s+1))^i/i$, rounding down each term. This is the only non-polynomial function still required.

All products use unbounded Python integers. Inverse references $1/X_i$ are bracketed with floor and ceiling multiples of $1/Q$. Use lower inverses for the cost $V$ and the lower primitive (for the reference-log correction), upper inverses for the upper primitive (for (5)). The checker keeps $Y_s,M_s,B_s,R_s$ at scale $Q^2$, $D_s$ at $Q^3$, $P_i$ at $Q^3$, and primitive bounds at $Q^5$. Its final upper is rounded outwards at scale $4Q^5$. Each check enforces strict inequality against $1+(21/79)L$ by cross multiplication. The first left endpoint is 2, each following one is the previous right endpoint, and the last right endpoint is 1152. The other ranges were proved analytically in §2.

## Result

The frozen comparison proves $g=79/100$ for true welfare. No numerical optimality claim is made. A successful replay reports 54 intervals, 8640 mesh cells, and minimum strict margin (rounded down to units of $10^{-12}$) 13768529398. The margin refers to (1), not an increment that may be added to the guarantee.

- `proof.json`: 473213 bytes, SHA-256 `6991fc47f10d6438568bcc1ee251143e9b8a0a78c7d7a391788f3efafdfb8b44`.
- `verify.py`: 3384 bytes, SHA-256 `2a9bf48a73528685df04392aa5696e7d9044dc515b6a5ea22449cc54071d4c72`.

The numerical solver used to pick trial weights is neither needed nor trusted.
