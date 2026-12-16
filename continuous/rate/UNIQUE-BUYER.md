# A sharp buyer-support lemma for a finite staircase seller

**Conditional statement.** Use the true-welfare, independent nonnegative laws of [ADJACENT](../ADJACENT.md); all means are finite, the benchmark is positive, the seller accepts at equality and the buyer takes the least acceptance in ties, including opt-out at zero profit. Let $k=m+1\ge3$, $g=\gamma_k$, $\lambda=1-g$. Fix any attaining seller with exactly $k$ costs
$$
 0=c_0<c_1<\cdots<c_m=T,\qquad f_i>0,\quad F_i=\sum_{j\le i}f_j.
$$
Write $M=\sum f_i c_i$, $E(v)=\sum f_i(v-c_i)^+$ and $W(v)=M+E(v)$. Let $N$ be its continuous canonical reserve prefix at target $g$ on $[0,T]$, and let $\ell$ solve $E(\ell)=\lambda M/g$. Call $h>T$ **tight** if
$$
 \sum_{i=1}^m f_i(h-c_i)N(\theta_i(h))=\lambda h,
$$
with $\theta_i$ the actual missed-cost cutoff. Assume the following two properties:

1. At **every** tight $h>T$, $(h-c_1)F_1=\cdots=(h-c_m)F_m<hF_0$.
2. For one such tight $H$, put $a=H-(H-T)/F_0$ and $b=c_{m-1}$. Then $\ell<a$ and $N$ is strictly increasing on $[\ell,b]$.

Under these conditions the seller has a **unique adverse worst buyer law**, even among all distributions, not just among finite witnesses. It consists of precisely $1+2^{k-2}$ distinct values. No strict increase of $N$ above $b$ is required.

## 1. High types

By [ADJACENT §§1–2](../ADJACENT.md), there is a finite worst buyer with a high atom, $N(T)<1$, and the probability measure $dN+(1-N(T))\delta_T$ meets target $g$ for each buyer value. Against any worst buyer law $\nu$ each deterministic reserve has loss at least $\lambda D$, $D=\int W(v)\,d\nu(v)$. Averaging in either order forces pointwise tightness for $\nu$-almost every type, and aggregate equality at almost every reserve for this canonical measure, in particular at $T$. These averages exist by finite means.

Consequently every high atom of a finite worst buyer is tight, providing the required existence. Conversely any tight $h>T$, whether or not it was initially an atom, produces a finite worst buyer with just this one high type. Specifically add to $\delta_h$ the finite measures $f_i(h-c_i)Q_{\theta_i(h)}$ from (E)–(F) of the [finite witness theorem](../../finite-support/THEOREM.md) and normalize. At $R<h$ the high loss is at least the sum of $f_i(h-c_i)\mathbf 1_{\{R<\theta_i(h)\}}$; for $R\ge h$ these indicators vanish. Combining with (E) and tightness gives aggregate slack above $\lambda D$ nonnegative for every $R$. This is a worst law because the target is feasible; it has positive mass at $h$, and each added measure has support at most $T$. Thus a result proved for all high types selected by ADJACENT applies to arbitrary tight $h$, by selecting this high atom from that finite law if necessary.

By property 1 any tight $h$ solves
$$
 h(F_2-F_1)=c_2 F_2-c_1 F_1 .
$$
Since $F_2-F_1>0$, the only tight high type is $H$. Thus an arbitrary worst law $\nu$ is carried by $[0,T]\cup\{H\}$. It has positive mass at $H$ by ADJACENT §1, which excludes every worst law carried by $[0,T]$ by conditioning away the top seller cost. It has no mass on $[0,\ell)$: there $E(v)<\lambda W(v)$, so even losing all gains is strictly slack.

## 2. The balance of the low measure, including both seams

For $c_i<v\le H$ the missed-cost cutoff is
$$
 t_i(v)=c_i-\frac{f_i}{F_{i-1}}(v-c_i),\qquad
 t_1(H)=a,\quad t_i(H)=c_{i-1}\ (i\ge2).
$$
Indeed the node profits at $v$ are the high profits minus $(H-v)F_i$, so they are nonincreasing. At earlier reserves the preceding node is feasible and weakly beats every bid covering rank $i$. In $[c_{i-1},c_i)$ compare the reserve itself with the node $c_i$. Equality selects smaller acceptance. Hence the missed set while open is exactly $[0,t_i(v)]$, and the cutoff is in $[c_{i-1},c_i)$; in particular $t_i(v)\ge a>\ell$. Positive-gain edges from low parents $v\le T$ have $i<m$, so their cutoffs are strictly below $b$. High-parent cutoffs are at most $b$, including $t_m(H)=b$. This shows $0<\ell<a<c_1\le b<T<H$ and accounts for all endpoints.

Define two finite measures
$$
 \mu(dv)=\mathbf1_{\{v\le T\}}E(v)\nu(dv),\qquad
 \eta(A)=\sum_{i=1}^m\int_{v>c_i} f_i(v-c_i)
                 \mathbf1_{\{t_i(v)\in A\}}\,d\nu(v).
$$
The edge measure $\eta$ is supported on $[a,b]$. For $0\le R\le T$ the aggregate loss is exactly
$$
 \mathcal L(R)=\mu([0,R])+\eta([R,b]),                                  \tag{1}
$$
where the second term is zero for $R>b$. The shutdown side includes the endpoint $R=v$; each incoming edge includes its own cutoff, also an endpoint. In particular $\mu([0,T])=\mathcal L(T)=\lambda D$. For $b<R<T$, (1) is at most this value and must also be at least this value. Letting $R$ decrease to $b$ proves $\mu((b,T])=0$, including the possible atom at $T$.

On $(\ell,b)$ equality $\mathcal L(R)=\lambda D$ holds on a dense set, since $N$ is strictly increasing there and equality holds canonical-almost everywhere. At every common continuity point of the two measures in that interval, (1) is continuous and thus
$$
 \mu((R,b])=\eta((R,b]).
$$
Common continuity points are dense. Taking decreasing sequences of such points extends the tail equalities to every $R\in[\ell,b)$, hence $\mu|_{(\ell,b]}=\eta|_{(\ell,b]}$, including the entire possible atom at $b$. This argument does not assume equality precisely at a seam where adverse loss can spike. Finally at $R=0$, (1) is just $\eta([a,b])$, because $E(0)=0$. It must be at least $\lambda D=\mu([\ell,b])$. Since $\eta([a,b])=\mu((\ell,b])$, there is no atom at $\ell$, and equality holds at reserve zero as well. We have proved $\mu=\eta$.

## 3. Triangular recursion, distinct nodes and uniqueness

Every parent $v$ sends to each $t_i(v)$ with $0<c_i<v$ the weight
$$
                   \frac{f_i(v-c_i)}{E(t_i(v))}
$$
times its own weight. The denominator is positive since all children are at least $a>0$. Write $\mathcal T$ for the positive linear operation sending measures to these weighted children. Then $\mu=\eta$ and the exclusion of $[0,\ell)$ give
$$
             \nu=\nu(\{H\})\delta_H+\mathcal T\nu .                       \tag{2}
$$
No atom assumption was made in deducing (2). The operation is bounded on finite measures on $[a,H]$, since all cutoffs are at least $a$ and $E(a)>0$. On any edge the number of positive costs strictly below the value drops by at least one: $t_i(v)<c_i<v$. Thus $\mathcal T^{m+1}=0$ there, and (2) forces the unique normalized law proportional to
$$
             \sum_{j=0}^{m}\mathcal T^j\delta_H .
$$

No two different paths from $H$ lead to the same value. The incoming edge of rank $i$ lies in $[c_{i-1},c_i)$, disjoint from the corresponding intervals for other ranks. Within rank $i$ the affine map $t_i$ has nonzero slope, so a child determines its parent uniquely. Tracing backwards forces the paths to coincide; a shorter path cannot end at $H$ along a nonempty edge, since all children are strictly below $T$. This remains valid for every choice of positive masses and strict staircase nodes, without a genericity assumption.

All nonroot descendants have value $<H$. A node in $(c_{i-1},c_i)$ has precisely the child ranks $1,\ldots,i-1$, each landing strictly inside its own step because the parent is below $H$. Thus its subtree size, counting itself, is $S_i=1+\sum_{j<i}S_j=2^{i-1}$. A node at $c_i$ has the same child ranks and subtree size $S_i$; the cost $c_i$ itself has zero gain and creates no child. The root children are exactly $a$ and $c_1,\ldots,c_{m-1}$. All weights are strictly positive. The total number of distinct values is therefore
$$
 1+1+\sum_{i=1}^{m-1}2^{i-1}=1+2^{m-1}=1+2^{k-2}. \qquad\square
$$

This result is uniqueness of the adverse buyer **conditional on the attaining seller**, not uniqueness of the seller itself. Separate applications must verify properties 1–2; staircase shape for one selected high type alone is not enough.
