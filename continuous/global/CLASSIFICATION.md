# All minimizing adverse pairs, conditional on the one-high classification

**Statement.** Assume the unrestricted one-high theorem: every compact globally minimizing pair with exactly one buyer value $H$ strictly above the largest seller cost $T$ has
$$
 F(s)=\frac{H-T}{H-\max(a,s)},\qquad 0\le s\le T,\qquad \ell<a<T,
 \tag{1}
$$
where $\ell$ solves $E(\ell)=\lambda m/\gamma$, $m=\mathbf E C$, $E(v)=\mathbf E(v-C)^+$, $\gamma=\Gamma$, $\lambda=1-\gamma$. This is the conclusion of the [bridge](BRIDGE.md) and [one-switch theorem](../POSTING.md), not an assumption about arbitrary nonextremal sellers.

Then **every** adverse minimizing pair of independent nonnegative finite-mean laws with positive benchmark is, up to common positive scaling, a minimizing member of [Bellam v2, §5](https://arxiv.org/html/2612.03036v2#S5). Each minimizing seller admits **exactly one** minimizing buyer distribution. No numerical uniqueness of the minimizing parameters is needed.

## 1. Every extremal seller is compact, and the high value is already determined

Take any minimizing pair $(F,G)$, without prior support restrictions. The seller cannot be deterministic since a reserve equal to the known cost would be efficient, and thus $m>0$. Its fixed-seller minimax loss is exactly the global $\lambda>0$: the given buyer attains it and no buyer against this seller can exceed it. The [finite-horizon theorem](../HORIZON.md) supplies a compact minimizing buyer for the **same** seller. If $F$ had positive probability above that buyer's highest value, capping those costs at the value would strictly reduce the benchmark, while keeping all positive-profit decisions, shutoffs and missed gains at every reserve unchanged. Since the guaranteed loss fraction is positive, this contradicts optimality. This is the initial truncation argument of [the support theorem](../SUPPORT.md). Thus the original $F$ already has an essential maximum $T>0$.

For this compact seller the support theorem gives $N(T)<1$ for its canonical prefix at target $\lambda$, and then constructs a compact one-high minimizing buyer for the same $F$. Use that construction **before** any optional move of seller costs to zero. By the one-high theorem, $F$ already has (1), including the zero atom, flat lower region and absence of any other atoms. In particular it is not necessary to deduce the original support from the support of a different, modified law.

Now return to the **original** buyer $G$, possibly unbounded. The canonical law $dN$ below $T$ padded at $T$ to mass one is pointwise feasible for every finite buyer type. Indeed replacing any reserve at or above $T$ by $T$ keeps $v\le T$ shut out and trades efficiently for $v>T$. Its average must meet the target exactly against $G$, since every reserve incurs at least the target; all losses are integrable by the finite means. Thus for $G$-almost every buyer value the pointwise constraint binds. For $v>T$ the padded atom incurs no loss.

For the seller (1), at $H$ the high-type constraint is tight by the one-high minimizing buyer. It is **strict at every other $v>T$**, as follows. For $T<v<H$ the buyer posts at every open reserve, so its ratio of padded expected loss to first best $v$ is
$$
 \int_{(0,T]}(1-c/v)\,N(c)\,dF(c).
$$
This is strictly increasing in $v$ through $H$: at $H$ the integral is $\lambda>0$ and $N(0)=0$. For $v>H$ the positive profit profile on $[a,T]$ is strictly increasing as $(v-p)/(H-p)$ is strictly increasing there, and the price $T$ dominates all offers above it. At any $R\in[a,T]$ this repairs all losses. For $R<a$ the buyer may still trade only with cost zero, but the following independent argument rules out tightness, without requiring a direct comparison of that residual loss.

If any $v>T$ has equality $S_N(v)=\lambda v$, the [constructive buyer tree](../TREE.md) gives a compact globally minimizing buyer consisting of this one high value $v$ and lower values at most $T$, all against the fixed $F$. This implication uses only the exact primal high equality: place a root of mass one at $v$, push its missed-cost budgets to their active cutoffs, use the same geometric transition kernel and telescope the pointwise inequalities of that proof. The root inequality holds with zero slack term $S_N(v)-\lambda v$, and all threshold locations are at most $T$. It does not assume an atom at $v$ in the original $G$. The one-high theorem would then give $F(s)=(v-T)/(v-s)$ on a nontrivial terminal interval. On the intersection with the terminal interval in (1), any $s<T$ gives
$$
 (v-T)/(v-s)=(H-T)/(H-s)\quad\Longrightarrow\quad v=H.
$$
This argument in fact rules out every other high equality by itself. In particular even an arbitrary original buyer with diffuse or unbounded high support has all its mass above $T$ concentrated at $H$. There must be positive mass above $T$, since otherwise the original pair is compact with upper buyer endpoint at most $T$, contrary to the strict endpoint separation of the support theorem. We can henceforth write the original buyer in units of one high atom as $\delta_H+Q$.

## 2. Every low type and all endpoints

Tightness of the original buyer against the same padded law implies $Q([0,\ell))=0$: for $v<\ell$, even total missed gains $E(v)$ are strictly below $\lambda(m+E(v))$. By §1 of the one-switch proof, the canonical prefix for (1) has a strictly positive density throughout $(\ell,T)$ and a strictly positive padding atom at $T$. It follows that the aggregate adverse loss equals its constant target for Lebesgue-almost every reserve in $(\ell,T)$ and also at $T$. Every reserve, including those below $\ell$, incurs at least the target.

For $0\le R\le T$ the aggregate loss is exactly
$$
 D(R)=\int_{[0,R]} E(v)\,dQ(v)+\int_{(R,T]} w(c)\,dF(c),\qquad
 w(s)=H-s+\int_{[0,T]}(v-s)^+dQ(v).
 \tag{2}
$$
Indeed every open buyer posts, acceptance at equality excludes the rank $R$ from missed costs, and equality of buyer value and reserve counts as shutdown. The second term is continuous for $0<R\le T$ because $F$ has no positive atom. The first term is right continuous with left limits. Hence equality almost everywhere implies equality everywhere in $[\ell,T)$ by right continuity, with equality at $T$ already supplied by the pad. At $T$ and throughout $(\ell,T)$ the first term can therefore have no positive jump. At $\ell$ its possible jump is also zero: $D(\ell-)$ is at least the target by the all-reserve bound while $D(\ell)$ equals it, and an atom at $\ell$ could only increase loss. Since $E(v)>0$ throughout $[\ell,T]$, this excludes **all** low atoms, including an atom at either endpoint.

Taking Stieltjes differences of (2) on the constant interval now gives
$$
 E(s)\,dQ(s)= w(s)\,dF(s)\qquad(\ell<s<T).
$$
Thus $Q$ has no mass below $a$ and has a bounded density on $[a,T]$ equal a.e. to $wF'/E$. The definition of $w$ implies $w(T)=H-T,\ w'(T)=-1$ and $w''=wF'/E$ a.e. Since the coefficients are bounded on $[\ell,T]$, the linear terminal system has a unique solution. The low measure is uniquely fixed in high-unit normalization and hence so is the original probability distribution. This is exactly the flat-loss buyer of the one-switch proof and Bellam's equation (5). Conversely any minimizing family member attains the unrestricted ratio by the one-high theorem. ∎
