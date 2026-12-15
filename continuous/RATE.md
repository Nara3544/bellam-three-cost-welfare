# A one-sided rate: the finite-seller error is at least of order $1/k$

**Theorem.** In Bellam's true-welfare model with independent nonnegative finite-mean laws, let $\gamma_k$ be the worst best-reserve welfare ratio for at most $k$ seller costs, and let $\Gamma$ be the corresponding infimum without the finite-support restriction. Then
$$
                  \liminf_{k\to\infty} k(\gamma_k-\Gamma)>0.
$$
In particular there is a constant $c>0$ independent of $k$ with $\gamma_k-\Gamma\ge c/k$ for all $k\ge1$, using strict separation for the finitely many small $k$. This note proves the lower bound. The [matching upper bound](RATE-UPPER.md) establishes order $1/k$ without determining $\Gamma$. The proof uses adverse buyer ties (least acceptance, opt-out if zero profit is optimal); the same infimum values hold under other measurable profit-maximizing buyer tie rules by downward buyer perturbation.

We use the [finite support test](../finite-support/THEOREM.md), [attainment and semicontinuity](ATTAINMENT.md), and §§1–2 of the [adjacent strictness proof](ADJACENT.md). Those sections use only finite-seller attainment and the canonical finite witness; they do not rely on this rate estimate.

## 1. Uniform facts about normalized finite extremizers

Fix $k\ge2$. Let $\lambda=1-\gamma_k$. Take an attaining seller and the one-high canonical buyer constructed in ADJACENT §2. Normalize the high value to $H=1$ by scaling all prices. Write $T$ for the largest seller cost, $F$ and $G$ for the seller and buyer laws, $m=\mathbb E C$, $E(v)=\mathbb E(v-C)^+$, $D=\mathbb E\max(C,V)$, and $q=\Pr(V=1)$. All other buyer values are at most $T<1$. Use $L(R,v)$ for first-best gains minus actual gains. Let $\alpha=1/11$: with independent equiprobable costs $0,1$ and values $0.4,1.5$, minimum loss is at least $0.1$ and first best is $1.1$. Thus $\lambda\ge\alpha$.

The following bounds hold:
$$
 T\le1-\lambda,\qquad T\ge\lambda,\qquad
 q\ge\alpha^2,\qquad
 \int_{v<1} E(v)\,dG(v)=\lambda D\ge\alpha^3.
 \tag{1}
$$

First delete the seller's top atom by conditioning on $C<T$; the resulting seller still has at most $k$ costs. In original probability units, at any $R$ no retained-seller loss is reduced: if the old positive-profit least bid is below $T$ it remains least optimal after deletion (all lower prices have unchanged unnormalized profits, and bids at or above $T$ cannot increase positive profit); if the old bid covers all sellers no retained gains can increase. A zero-profit optimum still opts out. The removed atom of mass $f>0$ had potential loss at most $fq(1-T)$ and benchmark $f[T+q(1-T)]$. Just as in [SUPPORT §1](SUPPORT.md), extremality therefore implies
$$
                 (1-\lambda)q(1-T)\ge\lambda T.
$$
This gives the first bound. The binding canonical high-type test gives $\lambda\le T-m\le T$, since every reserve in its supporting interval $[0,T]$ permits the high buyer a bid at $T$ earning $1-T$ whereas total potential gains are $1-m$. This yields $q\ge\alpha^2$. Finally the canonical reserve has a positive atom at $T$ by ADJACENT §2. The aggregate loss at this reserve must equal $\lambda D$ by averaging optimality. At $T$ the high buyer trades efficiently and all lower buyers shut down. Since $D\ge q$, (1) follows. Also $1-q\ge\alpha^3$ as $E(v)\le1$ on the low support.

A useful uniform tail bound is
$$
       \int_{t<v<1} E(v)\,dG(v)\le \Pr(C>t)
       \quad(0\le t<1).
       \tag{2}
$$
Indeed retain the buyer atoms as a tree of occurrences even if some values coincide. In the construction (E)–(F) of the finite-support test, a low child $u$ of a parent $v$ has weight $w_u$ satisfying
$$
   w_u E(u)=w_v f_i(v-c_i),\qquad u\le T_i(v)\le c_i<v
$$
for one seller index $i$; each parent uses each such index at most once. Omitted children have zero weight. The identity holds also for direct children of the unit high root and after common normalization. A child $u>t$ must therefore be funded by a cost $c_i>t$. Summing over parents and using $v\le1$ and $\sum w_v=1$ proves (2). For $d_t=\Pr(C>t)<\alpha^3$, (1) and monotonicity of $E$ imply
$$
 E(t)\ge\alpha^3-d_t,\qquad
 \Pr(t<V<1)\le\frac{d_t}{\alpha^3-d_t}.
 \tag{3}
$$

## 2. A compact limit with a genuine upper tail

Suppose the theorem fails. Along a sequence $k\to\infty$ we have $k(\gamma_k-\Gamma)\to0$. Take normalized extremizers as above, indexed by $k$. Their laws are supported in $[0,1]$, $D_k\ge\alpha^2$, and $T_k\le1-\alpha$. Pass to weakly converging marginal subsequences with independent limit. The continuous benchmark converges. For every fixed reserve the upper semicontinuity of adverse loss under joint marginal motion ([ATTAINMENT, §§2–3](ATTAINMENT.md)) shows that the limit reaches the unrestricted worst ratio; the sequence was chosen before fixing any reserve.

Let $S$ be the limit seller's essential maximum. It is positive, since a deterministic seller has an efficient reserve, and $S\le1-\alpha$. **The limit seller has no atom at $S$.** This uses only the top-atom incompatibility in [FINITE-STRICT](FINITE-STRICT.md): for the *same* globally minimizing seller one may choose a worst buyer of one-high form, and a top atom would force that high type to bid $S$ for all reserves sufficiently close to $S$ from below, contradicting [SUFFIX](SUFFIX.md). No assumption that $T_k\to S$ or that the finite extremizers are smooth is made.

Fix $\varepsilon=\alpha^3/100$. Since the limiting seller has no top atom, choose a **fixed** $\delta>0$ with $S-3\delta>0$, $S+\delta<1$ and limiting mass on $[S-3\delta,1]$ small enough that, eventually,
$$
 F_k(S-3\delta)\ge0.9,\qquad
 \Pr_k(S-3\delta<V<1)\le\varepsilon .
 \tag{4}
$$
Here and below $\Pr_k$ uses the corresponding law of the indicated variable. This follows by the closed-set upper bound for weak convergence and (3), taking the limiting seller mass smaller than, for example, $\alpha^3\varepsilon/4$. Also
$$
             \Pr_k(S+\delta<V<1)\longrightarrow0
 \tag{5}
$$
by (3) since $\Pr_k(C\ge S+\delta)\to0$. This is the step that prevents vanishing seller mass far above $S$ from supporting nonvanishing low buyer mass there.

Put $u=S-\delta$, $w=S-\delta/2$ and $z=S-\delta/4$. We have $T_k>z$ eventually, since $z<S$. For the rest of the proof suppress the index $k$ unless needed.

## 3. Filling the suffix envelope

For $r\in[0,T]$ let
$$
 P(r)=(1-r)F(r),\quad B(r)=\max_{r\le p\le T}P(p),\quad
 g(r)=B(r)/(1-r).
$$
A maximizing price exists by upper semicontinuity. Call $r$ a contact if $P(r)=B(r)$. At any reserve $r$, the old least high maximizing price $p_r$ is a contact no smaller than $r$. The suffix record $B$ is nonincreasing, and $g\ge F$ is nondecreasing. Indeed for $r<s$, if $p_r\ge s$ then $B(s)=B(r)$; otherwise $g(r)\le F(p_r)\le F(s)\le g(s)$. Moreover
$$
 0\le g(s)-g(r)\le\frac{s-r}{1-s}\le (s-r)/\alpha.
 \tag{6}
$$
The first upper inequality follows from $B(s)\le B(r)$ and $g(r)\le1$. Thus $g$ is Lipschitz, $g(T)=1$, and for every $a\in[u,w]$
$$
    g(a)\le \max\!\left\{F_k(z),\frac{1-z}{1-w}\right\}\le 1-\eta
 \tag{7}
$$
for some fixed $\eta>0$ eventually. To see this, split maximizing prices at $z$, and use $\limsup F_k(z)\le F_\infty(z)<1$ since $z<S$.

If there is a contact in $[u,w]$, choose one as $a$. Otherwise put $a=u$. Replace $F$ on $[a,T]$ by $g$ and leave it unchanged elsewhere. The resulting $\widetilde F$ is a valid CDF, possibly with an upward jump at $a$. It need not have finite support; it is a legal unrestricted competitor. Let
$$
 D_0(v)=\int_0^v(\widetilde F-F),\qquad
 \Delta=D_0(T)=m-\widetilde m>0.
$$
A direct area bound is
$$
                 \Delta\ge\frac{\alpha\eta^2}{2k}.
 \tag{8}
$$
Indeed split $[a,T)$ at all its interior seller atoms into at most $k$ intervals $[x_i,x_{i+1})$ of constant $F$. On one such interval set $h_i=g(x_{i+1})-g(x_i)$. Because $F\le g(x_i)$ there and $g$ is $1/\alpha$-Lipschitz, the enclosed area is at least $\alpha h_i^2/2$ (the triangle beneath the final rise). Summing and applying Cauchy–Schwarz with $\sum h_i=1-g(a)\ge\eta$ proves (8). This uses a uniform *upper* Lipschitz bound on the filled CDF and positive total rise, not a purported lower bound on the original density.

## 4. Comparison at every reserve, including a crossing component

We claim that for all sufficiently large $k$ the aggregate **raw** loss at every reserve does not decrease under this modification. All prices that have changed have high profit at most the old suffix maximum. At any reserve the high buyer's maximum profit is unchanged: for $R\le T$ this follows from the definition of $B$; at $R>T$ the full-acceptance region is unchanged. At a positive-profit optimum $p$, actual gains equal profit plus $E(p)$. Let $\widetilde L$ denote the new loss.

**Reserves $a\le R\le T$.** The new high least bid is $R$, and the old least bid $p_R$ satisfies $B(R)=P(p_R)$. The change in high loss is
$$
 \widetilde L(R,1)-L(R,1)
 =\Delta-D_0(R)+E(p_R)-E(R)
 \ \ge\ \int_R^{p_R}g(s)\,ds\ \ge\ g(R)(p_R-R)=:A_R .
 \tag{9}
$$
For a low value $R<v<1$, the new least bid is likewise $R$, because $(v-s)g(s)=B(s)(v-s)/(1-s)$ decreases strictly on the positive-profit region $s\ge R$. Old positive profit exists since $F(R)\ge0.9$. If its old bid was $p\ge R$, the possible reduction in low loss is at most the increase in maximal profit $\widetilde\pi-\pi$:
$$
 L(R,v)-\widetilde L(R,v)
   =\widetilde\pi-\pi+\widetilde E(R)-E(p)-D_0(v)
   \le\widetilde\pi-\pi.
$$
This includes $p=R$. For $v\le p_R$, $\widetilde\pi=(v-R)g(R)\le A_R$. For $v>p_R$, the old bid $p_R$ gives
$$
 \widetilde\pi-\pi
 \le B(R)\left(\frac{v-R}{1-R}-\frac{v-p_R}{1-p_R}\right)
 =A_R\frac{1-v}{1-p_R}\le A_R.
$$
Shutdown types $v\le R$ have loss increase $D_0(v)\ge0$. Since (4) bounds the affected low mass by $\varepsilon<q$, the aggregate change is nonnegative. For $R>T$ it is plainly nonnegative: low types shut down, while the high either trades efficiently or shuts down.

**Reserves $R<a$, whenever an old high least bid is at or below a contact cut $a$, or is strictly below a noncontact cut $a$.** The high bid and its achieved gains remain unchanged, so its loss rises by $\Delta$. For a low $v>a$, the old high bid $p_R\le a$ is feasible and offers high profit at least $B(a)$. The profit of that bid for $v$ is at least as good as every filled bid at or above $a$, because $(v-s)/(1-s)$ is strictly decreasing for $s<v$ and $v<1$. Equality at $p_R=a$ requires a contact cut where its acceptance is unchanged. Hence earlier low choices are unchanged; possible loss rises by $D_0(v)$, never falls. Types $v\le a$ have unchanged positive-profit possibilities. This exhausts the case of a contact cut since then $a$ itself realizes $B(a)$.

**Remaining reserves $R<a$ when there is no contact in $[u,w]$.** We have $a=u$, and $p_R\ge w$ whenever $p_R\ge a$ since $p_R$ is a contact. The new high least bid is $a$: the old maximizer $p_R\ge a$ gives $B(R)=B(a)$, and no bid below $a$ could tie for the high optimum, or $p_R$ would have been smaller. Using (9) with $a$ in place of $R$, its loss increases by at least
$$
                g(a)(p_R-a)\ge 0.9\,\delta/2 .
$$
Low $v\le a$ have unchanged possible gains and actions. For $a<v\le S+\delta$ distinguish two cases. If $R\le S-3\delta$, the feasible old price $S-3\delta$ already gives profit at least
$$
     0.9[v-(S-3\delta)]>v-a,
$$
strictly beating every filled price at or above $a$. The old optimum thus persists. If $R>S-3\delta$, old profit is positive and all costs below $R$ trade; old missed gains are at most $v-R\le4\delta$. This bounds the possible loss decrease for each such low type. Any low type with $S+\delta<v<1$ can reduce raw loss by at most $1$. Hence in this branch the aggregate increase is at least
$$
      0.45\,q\delta-4\delta\varepsilon-\Pr_k(S+\delta<V<1)>0
$$
eventually by (1), (4) and (5). This handles a single long jump crossing the chosen cut, even when there is no conveniently located contact and an affected low buyer may switch from an earlier bid.

## 5. Contradiction

For each buyer, the benchmark changes by $D_0(v)-\Delta\le0$, and for $v\le a$ it falls by exactly $\Delta$. Their probability is at least $1-q-\varepsilon\ge\alpha^3-\varepsilon$ by (1) and (4). The old aggregate loss is at least $\lambda D$ at every reserve. The new benchmark $\widetilde D$ is positive since the high type has positive mass, and at most $D\le1$. By the definition of the unrestricted worst ratio and the all-reserve comparison,
$$
 \gamma_k-\Gamma
 \ \ge\ \frac{\lambda D}{\widetilde D}-\lambda
 \ \ge\ \alpha(\alpha^3-\varepsilon)\Delta
 \ \ge\ \frac{\alpha^2(\alpha^3-\varepsilon)\eta^2}{2k}.
$$
Here $\delta,\eta$ were chosen once from a single weak limit and are independent of $k$ along the alleged countersequence. This contradicts $k(\gamma_k-\Gamma)\to0$. No numerical value of the uniform constant is asserted.
