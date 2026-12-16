# Equal-revenue mesh upper bound: independent audit by an explicit finite buyer

**Verdict and scope.** The upper bound from the equal-revenue mesh calculation passes. This appendix proves only the upper bound for arbitrary finite sellers, not its converse. It does not require finite-seller extremality, existence of an optimal finite buyer, or smoothness of finite reserve prefixes. The inputs are the unrestricted theorem and the continuous flat-loss family's analytic formulas (in particular [FAMILY](../global/FAMILY.md)). Write $\gamma_k$ for the infimum welfare ratio with at most $k$ seller cost values and an unrestricted independent buyer; $\Gamma$ is the unrestricted infimum. The seller accepts equality; at profit ties use the optimal action with least acceptance, including opt-out at zero profit. Gains and prices are nonnegative, and all distributions constructed below are compactly supported. Welfare equals the final owner's valuation, including seller retention on no trade.

## 1. Continuous reference and support count

Scale the top seller cost to $T=1$ and fix the minimizing Bellam parameters $0<a<T<H$. The estimates also hold uniformly for parameters in a sufficiently small fixed closed neighborhood of this pair. Put $F(s)=(H-T)/(H-\max(a,s))$ on $[0,T]$, continued by $1$ above $T$. Let $p=F(0)$, $f(s)=(H-T)/(H-s)^2$ on $[a,T]$, $E(v)=\int_0^v F(s)\,ds$, and $m=T-E(T)$. The continuous buyer measure in units of one high buyer is $M=\delta_H+Q$, where $Q$ is atomless on $[a,T]$ with density $w(s) f(s)/E(s)$ and $w(s)=\int(v-s)^+\,dM(v)$. Set $b=Q([a,T])$, $B=\int(m+E(v))\,dM(v)$, $Z_2(s)=\int((v-s)^+)^2\,dM(v)$, $g=\rho(H,a)$, and $\lambda=1-g$. By the family's flat loss $\int E\,dQ=\lambda B$ (evaluate at the reserve $T$). At the minimizing pair, $g=\Gamma$.

Take $a=c_0<c_1<\cdots<c_n=T$. The finite seller has exactly $k=n+1$ positive-probability cost values: mass $p$ at zero, mass $u_i=F(c_i)-F(c_{i-1})$ at $c_i$ for $1\le i\le n$. In particular $c_0=a$ is a deadline, **not** an extra seller atom. Write $F_n,m_n,E_n$ for this seller's CDF, mean and expected first-best gains. Put $\Delta_i=c_i-c_{i-1}$, $h=\max_i\Delta_i$, $\eta=\sum_i\Delta_i^2$.

The finite buyer below is not assumed to have only $k$ types. The result concerns support of the seller. Truncation of the horizon to $[a,H]$ here is by construction: the high buyer is exactly $H$ and all its descendants stay in $[a,T)$. There is no ignored tail, excluded high buyer, or need to prove that any chosen randomized reserve serves types above $H$.

## 2. Actual bids, including seam values

For $a\le v\le H$, at $R\ge v$ the buyer opts out: her maximum profit is zero even at $R=v$. At $R<v$, offering $R$ already guarantees strictly positive expected profit because $p>0$. Cost zero always trades in this open regime. For every $i$ with $c_i<v$, define
$$
 t_i(v)=c_i-\frac{\Delta_i(v-c_i)}{H-c_i}.
$$
Then $c_{i-1}\le t_i(v)<c_i$. Among prices at least $c_i$, when the reserve is below $c_i$, the node $c_i$ is optimal: $(v-c_j)F(c_j)=(H-T)+(v-H)F(c_j)$ is nonincreasing in $j$, and prices between nodes cannot beat the left node. If $R\in[c_{i-1},c_i)$, compare that price to $R$ at height $F(c_{i-1})$. The low offer wins up to and including $R=t_i(v)$, using $F(c_i)/F(c_{i-1})=1+\Delta_i/(H-c_i)$ and the least-acceptance convention. For $R<c_{i-1}$ one can offer $c_{i-1}$ (including $a$ at $i=1$), at least tying $c_i$ with strictly smaller acceptance. At $c_i\le R<v$ the cost necessarily trades. Thus the true loss for every nonnegative reserve is exactly
$$
 L_n(R,v)=E_n(v)\mathbf1_{R\ge v}
   +\sum_{i:c_i<v}u_i(v-c_i)\mathbf1_{R\le t_i(v)}. \tag{A}
$$
At $v=c_i$ the zero-gain atom creates no edge. At $v=H$ every cutoff is the left endpoint $c_{i-1}$, first one $a$; for the lowest buyer $v=a$, there are no positive-node edges. At $R=0$ bidding zero is strictly preferred to every positive node, since the feasible offer at $a$ weakly beats all nodes and zero strictly improves it. Exactly cost zero trades, giving $E_n(v)-pv$, as in (A). In particular no cutoff at zero was silently discarded.

## 3. Finite buyer, normalization, and exact payoff

Start with unit mass at $v=H$. For each tree node of mass $\beta$ and value $v$, create one child of value $t_i(v)$ and mass $\beta u_i(v-c_i)/E_n(t_i(v))$ per active index $c_i<v$. The denominator is at least $pa>0$. The indices strictly decrease along a path, so including the root there are at most $2^n$ nodes by subset coding; coincident nodes can be added. Call the resulting measure $M_n=\delta_H+Q_n$ and $b_n=Q_n([a,T])$. Draw the buyer independently according to $M_n/(1+b_n)$.

For any function $P$ on this finite support, summing the parent-child equations yields
$$
 \int \sum_{i:c_i<v}u_i(v-c_i)P(t_i(v))\,dM_n(v)
   =\int E_n P\,dQ_n. \tag{B}
$$
The second term in (A) summed over all parents is therefore $\int E_n(v)\mathbf1_{R\le v}\,dQ_n(v)$. Together with shutdown this gives
$$
 \int L_n(R,v)\,dM_n(v)
 =\int E_n\,dQ_n+
   E_n(R)Q_n(\{R\}) + E_n(H)\mathbf1_{R\ge H}.
$$
Both indicators include the seam. A deterministic designer minimizes this expression at $R=0$; hence no issue about reserve attainment arises. The first-best expectation after normalization is
$$
 \frac{B_n}{1+b_n}
 =\frac{m_n(1+b_n)+E_n(H)+\int E_n\,dQ_n}{1+b_n},
$$
and both numerator and denominator of the loss ratio use the same normalization. The actual optimized ratio for this independent pair is exactly $r_n=1-\int E_n\,dQ_n/B_n$. Consequently $\gamma_{n+1}\le r_n$. No equality with the worst-buyer value of this fixed seller is needed.

## 4. Resolvent estimates and the first variation

All estimates on $[a,H]$ are uniform over the indicated neighborhood and arbitrary meshes as $h\downarrow0$. In particular $p,a,H-T$ are bounded away from zero, $H$ is bounded, and $f$ is bounded and Lipschitz on $[a,T]$. For functions $P$ let
$$
 KP(v)=\int_a^T(v-s)^+P(s)f(s)\,ds,\qquad
 K_nP(v)=\sum_{i:c_i<v}u_i(v-c_i)P(t_i(v)).
$$
Both $K/E$ and $K_n/E_n$ have sup operator norm at most $1-p<1$ by $K1=E-pv$, $K_n1=E_n-pv$, and $E,E_n\le v$. With $\|P\|_{\rm Lip}=\sup|P|+\operatorname{Lip} P$,
$$
 |m_n-m|+\|E_n-E\|_\infty=O(\eta),\qquad
 \|(K_n-K)P\|_\infty\le C\eta\|P\|_{\rm Lip}.
$$
Indeed rightward mass transport costs at most $\sum_i u_i\Delta_i=O(\eta)$, and each active cutoff lies in its node's cell. A partial cell cut by $v$ has positive-part weight at most its width. The finite measures have uniformly bounded total mass: putting $P=1$ in (B) gives $p\int v\,dM_n=E_n(H)$, hence $\|M_n\|\le H/(pa)$.

For any Lipschitz test $\psi$, let $P$ solve $(E-K)P=\psi$ by contraction after dividing by $E\ge pa$. Then $\|P\|_{\rm Lip}\le C\|\psi\|_{\rm Lip}$ since $KP$ is Lipschitz with constant at most $\|P\|_\infty$. From $E\,dQ=w f\,ds$ and Fubini,
$\int(E-K)P\,dM=E(H)P(H)$; the finite counterpart is (B). Subtract to obtain
$$
 \left|\int\psi\,d(M_n-M)\right|
 \le C\eta\|\psi\|_{\rm Lip}. \tag{C}
$$
In particular $B_n=B+O(\eta)$.

Define $N$ by $(E-K)N=gE-\lambda m$ on $[a,H]$. Integrating against $M$ gives $N(H)=1$, since $B-\int E\,dQ=m(1+b)+E(H)=gB$. This uses no clipped prefix and no arbitrary target. For identification with the active prefix, the activation on the initial flat CDF interval is $\lambda m/(gp)$, strictly inside $(0,a)$ near the minimizing parameters. Indeed the enclosure in FAMILY gives $0.564<p<0.565$, $0.134<a<0.135$, $m<0.29$, $g>0.801$, and $\lambda<0.199$, hence $\lambda m<gpa$. This margin persists for fine meshes since $m_n=m+O(\eta)$ and $r_n\to g$ by (C). No contact with activation can occur at the first cutoff. Differentiation gives $(E^2N')'=gEf$ on $(a,T)$ and zero on $(T,H)$, with $N'(a)=\lambda m/(pa^2)>0$; $N'$ is continuous and uniformly Lipschitz through $T$ because $E$ and $F$ are continuous there and the integral has no terminal atom. All derivative values at $a$ are from the right.

Put $U=gE_n-\lambda m_n-(E_n-K_n)N$. Equation (B), $N(H)=1$, and the exact buyer payoff give the identity
$$
 \int U\,dM_n=(g-r_n)B_n .
$$
By the preceding cell bounds, $\|U\|_\infty=O(\eta)$. Also $\operatorname{Lip} U=O(h)$: $E_n'-E'=F_n-F=O(h)$ a.e.; differentiating each active summand of $K_nN$ gives
$$
 u_i\left[N(t_i(v))-(v-c_i)\frac{\Delta_i}{H-c_i}N'(t_i(v))\right].
$$
The second part sums to $O(h)$ and the first approximates $(KN)'$ to $O(h)$ including any incomplete cell; newly active summands enter continuously with weight zero. Thus (C), $B_n=B+O(\eta)$, $B$ bounded away from zero and $\eta\le(T-a)h$ yield
$$
 r_n-g=-\frac1B\int U\,dM+O(h\eta). \tag{D}
$$
This argument uses neither a differentiable fixed point for the finite buyer nor smooth dependence on the mesh's aspect ratio.

## 5. Coefficient and upper bound

Define $Y(s)=Q((s,T])$,
$$
 D(s)=\lambda b+\int_{(s,T]}(g-N(v))\,dQ(v),
 \qquad J(s)=(1+Y(s))N(s)+D(s)-w(s)N'(s).
$$
First replace $N(t_i(v))$ by $N(c_i)$ in the residual. For $\phi=F_n-F$, the resulting integral against $M$ equals
$$
 \int_a^T\phi(s)\left[\lambda(1+b)+\int_{(s,H]}(g-N(v))\,dM(v)\right]ds
       +\int_{(a,T]}w(s)N(s)\,d\phi(s)
 =\int_a^T\phi(s)J(s)\,ds .
$$
The $H$ atom subtracts $\lambda$ in the bracket; $w'=-(1+Y)$. In the integration by parts both endpoint values of $\phi$ vanish, but its final jump **is** included in $d\phi$; the zero atom is unchanged. Therefore the posting term is $-\frac12\sum f(c_i)J(c_i)\Delta_i^2+O(h\eta)$. The true cutoff correction is
$$
 \sum_i u_i\int_{(c_i,H]}(v-c_i)[N(t_i(v))-N(c_i)]\,dM(v)
 =-\sum_i f(c_i)N'(c_i)\frac{Z_2(c_i)}{H-c_i}\Delta_i^2+O(h\eta).
$$
The contribution of the upper atom to $Z_2(c_i)$ is exactly $(H-c_i)^2$, including the first deadline $a$ and the last cell at $T$. Both remainders are bounded by $C\sum_i\Delta_i^3$ using $N'$ Lipschitz, $u_i=f(c_i)\Delta_i+O(\Delta_i^2)$, and the uniform boundedness and regularity of the ODE solution for $w$.

Hence, writing
$$
 A(s)=f(s)\left[J(s)+\frac{2N'(s)Z_2(s)}{H-s}\right],
$$
equation (D) gives $r_n=g+\sum A(c_i)\Delta_i^2/(2B)+O(h\eta)$.

For completeness $N(a)>0$, $N'>0$, $N(H)=1$, and $D=\lambda Q([a,s])+\int_{(s,T]}(1-N)\,dQ\ge0$. Also $2Z_2/(H-s)-w\ge (H-s)(1-b/8)$ by $2z^2-z\ge-1/8$ for $z=(v-s)/(H-s)$ and the unit high atom. FAMILY gives $1+b=W(b_0,h_0)\le1+(1+h_0)\log(h_0/b_0)$ for $b_0=a/(H-a)>.06$ and $h_0=b_0+\log(1/p)<.7$, so $b<5.1$. These strict margins show $A$ is uniformly positive and Lipschitz on the reference interval.

At the minimizing parameters, equalize cell integrals of $\sqrt A$. Then $h=O(1/n)$ and $\sqrt{A(c_i)}\Delta_i=n^{-1}\int_a^T\sqrt A+O(n^{-2})$. Consequently
$$
 \gamma_{n+1}\le r_n=\Gamma+\frac{1}{2nB}\left(\int_a^T\sqrt{A(s)}\,ds\right)^2+O(n^{-2}).
$$
Thus $\limsup k(\gamma_k-\Gamma)\le(\int_a^T\sqrt A)^2/(2B)$, with $k=n+1$. An unrestricted matching lower bound is a separate question; nothing about that bound is certified here.
