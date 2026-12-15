# Every extra seller cost strictly lowers the worst-case guarantee

Consider [Bellam's buyer-offering model with a reserve](https://arxiv.org/html/2612.03036v2#S2). The seller cost $C$ and buyer value $V$ are independent, nonnegative, and have finite means. A price $p\ge R$ trades exactly when $C\le p$. The buyer chooses a price maximizing $(v-p)F(p)$ or opts out, where $F$ is the seller CDF. In case of a tie take the smallest acceptance probability (in particular, opt out at zero optimal profit). Let $m=\mathbb E C$, $E(v)=\mathbb E(v-C)^+$, and $W(v)=m+E(v)$. Write $L(R,v)$ for first-best gains minus realized gains. Let $D=\mathbb E W(V)=\mathbb E\max(C,V)>0$. Write
$$
 \gamma_k=\inf_{|\operatorname{supp}(C)|\le k,\,V}
       \sup_{R\ge0}\frac{D-\mathbb E L(R,V)}{D}.
$$
The buyer distribution is otherwise unrestricted. This is the **actual welfare guarantee**, not the value of a particular equal-loss family.

**Theorem.** For every integer $k\ge1$,
$$
                 \gamma_{k+1}<\gamma_k .
$$
In particular, the adverse-tie minimum for at most $k$ costs is attained with *exactly* $k$ costs. The same strict inequalities of infima hold for all well-defined profit-maximizing buyer tie rules. This result gives neither a formula for the constants nor a proof of any proposed extremal family.

The key is that after selection of a suitable worst buyer the last seller atom can be split at one new price. No equal-profit alignment of the other seller costs is assumed.

## 1. Existence for the bounded seller class

The guarantee $\gamma_1=1$ follows by setting the reserve to the seller cost. For $k\ge2$ the worst normalized loss $\lambda=1-\gamma_k$ is positive. For instance, take each of costs $0,1$ and values $0.4,1.5$ independently equiprobable: at $R\le0.4$ the high buyer strictly prefers a partial bid to full trade, and at $R>0.4$ the low buyer is shut out.

The compactness argument in [ATTAINMENT, §§1–4](ATTAINMENT.md) applies without alteration to a minimizing sequence for **at most** $k$ seller costs, since this seller class is closed under weak limits. Indeed, if a limit had $k+1$ support points, disjoint open neighborhoods of those points would all have positive probability eventually, a contradiction. More explicitly, normalize the sum of means to 1, extract weak marginal limits and a limit $D_0\in[1/2,1]$ of denominators. For every fixed reserve the cited loss semicontinuity and tail bound imply that the limiting loss is at least $\lambda D_0$, whereas the limiting law's benchmark is at most $D_0$ by truncation and is positive since it dominates this loss. Hence the limiting pair attains $\gamma_k$. This argument does **not** require $\gamma_k$ to equal the unrestricted constant.

Fix such a seller with $s\le k$ genuine atoms. It cannot be deterministic. Its fixed-seller optimal loss is $\lambda\in(0,1)$; by [the finite-witness theorem](../finite-support/THEOREM.md) one can use a finite worst buyer and the canonical probability on reserves. Write $T>0$ for the largest cost and $a<T$ for the penultimate cost. The finite-witness theorem shifts the origin by the least seller cost for its recursion; whenever needed, shift its buyer values, cutoffs and reserves back to the original coordinates, retaining the original seller mean. For this cutoff argument it suffices to use reserves at least the smallest seller cost, because any lower reserve gives the same loss as that smallest cost. Equivalently, conduct all cutoff cancellations in coordinates shifted by the smallest cost.

**No worst buyer for this seller is supported on $[0,T]$.** Otherwise condition the seller on $C<T$. For each $v\le T$ any positive-profit offer is strictly below $T$, and all such profits are multiplied by the same constant upon conditioning. Zero-profit opt-out remains optimal if applicable. Thus, in original probability units, loss at every reserve is unchanged: the deleted atom contributed no possible gains, and the retained trade sets are identical. The benchmark in these units falls from $D$ to $D-\Pr(C=T)T>0$, since the buyer has positive mean and retained seller mass is positive. The infimum loss ratio therefore strictly increases, contrary to extremality for at most $k$ costs.

## 2. A worst buyer with one high value and no low value above the last shading cutoff

We use the notation (B)–(F) of [the finite-witness theorem](../finite-support/THEOREM.md). At target $\lambda$ the pointwise canonical test passes. Let $N$ be its continuous envelope through $T$. In fact $N(T)<1$: if $N(T)=1$, the nonzero measure $Q_T$ in (E) has
$$
 \int [L(R,v)-\lambda W(v)]\,dQ_T(v)
         \ \ge\ 1-\mathbf1_{\{R<T\}}\ \ge\ 0
$$
at every reserve. After normalization this would be a worst buyer supported on $[0,T]$, impossible by §1.

Take a finite worst buyer and any of its positive-mass atoms $H>T$; there is at least one. The pointwise feasible canonical reserve law, using $dN$ plus mass $1-N(T)$ at $T$, has expected loss at most $\lambda W(v)$ for each buyer type. Each deterministic reserve has aggregate loss at least $\lambda D$ against the worst buyer. Averaging in both orders forces equality on every positive-mass buyer type, in particular
$$
 \sum_{i=2}^s \Delta_i(H) N(T_i(H)) = \lambda H,
 \qquad \Delta_i(H)=\Pr(C=c_i)(H-c_i)
$$
where $c_1<\cdots<c_s=T$ and $T_i(H)$ is the pre-shutdown cutoff for missing cost $c_i$. This identity uses that the mass at $T$ trades efficiently with the high type.

Now replace **only the buyer** by the probability obtained by normalizing the following measure
$$
        \delta_H+\sum_{i=2}^s\Delta_i(H)\,Q_{T_i(H)}.
$$
The usual cancellation in (E)–(F) still works at equality: for $R<H$ the high loss dominates the sum of $\Delta_i(H)\mathbf1_{\{R<T_i(H)\}}$, and for $R\ge H$ those indicators vanish while the high loss is nonnegative. The combined measure thus has nonnegative slack against $\lambda$ at every reserve and is a worst buyer. Every $Q_x$ is supported at values at most $x$ and nested missed-cost sets give $T_i(H)\le T_s(H)=:b$. In particular all its low values are at most $b$. Write $q$ for the normalized high mass. We have $0<q<1$: a high-only buyer admits efficient trade at $T$.

At all reserves strictly above $b$ and at most $T$, the high buyer trades with all sellers. No assertion at the endpoint $b$ is needed. In fact $b<T$: writing $p=\Pr(C<T)=F(a)<1$, for $R<T$ sufficiently close to $T$ the partial profit is at most $(H-R)p<H-T$, while bidding $T$ earns $H-T$. Thus, for every $b<r<T$,
$$
                (H-r)F(r)<H-T.
$$
Equality cannot occur: either a partial bid would strictly beat $T$, or a lower price attaining the same profit would be chosen under adverse ties. Moreover, any old optimal partial price at any reserve is at most $b$; a price strictly between $b$ and $T$ earns too little whenever it is feasible.

## 3. Split the last seller atom

Fix **any**
$$
        \max\{a,b\}<t<T,\qquad z=\frac{H-T}{H-t}.
$$
Then $p<z<1$. Move probability $z-p$ from $T$ down to $t$, leaving all other masses fixed. The new seller has $s+1$ distinct costs, and its mean falls by
$$
                  \delta=(z-p)(T-t)>0 .
$$
Keep the buyer from §2, of benchmark $D$. Every low type $v\le b<t$ has exactly the same positive-profit opportunities, including the same gains on all trades, or continues to opt out. Possible gains are unchanged as well. Its raw loss is therefore unchanged and its benchmark falls by $\delta$.

For the high buyer every newly affected bid in $[t,T)$ earns at most $(H-t)z=H-T$, the old full-trade profit. Consider each reserve:
* If $R\le T$ and the old high buyer shaded, its old least optimizing price was at most $b<t$. This price remains optimal and least, including any tie with the new bid at $t$. Its actual gains on retained trade ranks are unchanged while first-best gains rise by $\delta$, so loss rises by $\delta$.
* At any reserve at which the old high buyer traded efficiently, loss could not decrease from zero. This includes $T\le R<H$.
* At $R\ge H$ the high buyer opts out under either law, so its loss rises by $\delta$.

The high benchmark is unchanged at $H$. Thus the aggregate raw loss has not decreased at **any** reserve, while first-best welfare falls to $D'=D-(1-q)\delta>0$. Consequently
$$
       1-\gamma_{k+1}\ \ge\
       \frac{\lambda D}{D-(1-q)\delta}\ >\ \lambda = 1-\gamma_k .
$$
This proves the strict step, without requiring the old minimizing seller to use all $k$ atoms. The one-to-two step was already established in §1. It follows that an attaining seller cannot have fewer than $k$ costs, and the exactly-$k$ and at-most-$k$ infima coincide.

For arbitrary tie conventions the adverse infimum is unchanged by the uniform downward buyer perturbation (A) of [the finite-witness theorem](../finite-support/THEOREM.md), applied at each fixed seller. This preserves support of the seller and gives the strict ordering of the corresponding infima; it does not assert attainment for favorable ties.
