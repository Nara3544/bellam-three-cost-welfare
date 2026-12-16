# Recovering equality cases in the five- and six-cost proofs

**Dependencies.** Use the completed sharp-value reductions for $k=5$ and $k=6$, including their outer and local certificates. Here the six-cost local lemma is the version with $K\in[4.734,4.73906]$. No precision beyond the noncircular brackets of those reductions is needed. This note supplies hypotheses 1–2 of [the conditional uniqueness theorem](UNIQUE-BUYER.md); it does not assume any strict Bernstein signs or a unique diagonal minimizer.

For an attaining seller, [ADJACENT](../ADJACENT.md) gives exactly $k$ atoms. Its smallest cost is zero: otherwise subtract the minimum from all prices and costs and floor shifted buyer values at zero. All loss amounts at corresponding reserves are unchanged while the positive benchmark falls strictly, contradicting attainment since $\gamma_k<1$.

Take **any** tight high value and use its units to make it $1$. Write $m=k-1$, $K=\gamma_k/(1-\gamma_k)=K_D$ and $K_+$ for the upper comparison odds. The exact brackets are
$$
 k=5:\quad 24/5\le K<490502/100000,\qquad
 k=6:\quad 2367/500\le K<236953/50000 .
$$
Here $K_+$ is the strict upper endpoint in each case; put $\delta=K_+-K>0$. For the actual high thresholds the score equals one:
$$
 S=\sum_{i=1}^m f_i(1-c_i)n_K(\theta_i(1))=1,\qquad
 n_K=N/\lambda,\quad\lambda=1/(1+K).
$$
At least one term is active. Let $I$ be the original active indices; $\sum_{i\in I}f_i(1-c_i)>0$.

## 1. Strictness before polynomial certification

The key is a **uniform additive** $\delta$ in comparing the raw expressions for a fixed active term. For an original active cutoff $u$, $n_K(u)>0$ is the supremum of its raw formula over $0<v\le u$ (not the zero part). If the fixed upper expression $B$ used in a comparison is nondecreasing and satisfies
$$
 \psi_K(v)=K+
 \frac{\sum_{0<c_j<v} f_j(v-c_j)n_K(\theta_j(v))-M}{E(v)}
 \ \le\ B(v)-\delta ,
$$
then $n_K(u)\le B(u)-\delta$. This applies at all active cutoffs simultaneously without modifying the set $I$, even if prefix activity would expand when $K$ is changed. A zero or negative comparison value at an earlier point does not invalidate the argument, since we only take this supremum at an active endpoint.

- **Inactive terms, both k.** If $I$ is a proper suffix, use exactly the *original* inactive prefix and the original masses and prices first. Replace its shading coefficients by the capped low majorants at $K_+$ and aligned mean $M'\le M$ from the corresponding inactive proof. Use zero for the zero cost and $K_++1$ on the active indices. With the same original $E$, replacing the outer additive $K$ by $K_+$ and $M$ by $M'$ gives the stated comparison with $\delta$. The fixed coefficients are ordered; the proof's weighted-average derivative gives a nondecreasing $B$. Only afterwards lower the suffix costs, increase the evaluation points and use the respective total low shading estimates. All these steps are weak upper bounds on $B(u)$, so none spends the $\delta$. The inactive costs make zero actual contribution.
- **All active with bypass, both k.** Use the same procedure with $K_++1$ at every positive cost in the five-cost case and at the first-bypass-index-one branch for six costs. In the other six-cost branches only the unchanged first cost uses $K_+-M'/(q c_1)$: it bounds $n_K(c_1)=K-M/(q c_1)>0$ because the original first threshold is active and below $c_1$. The fixed coefficients remain ordered. Lowering prices affects only nodes at the greatest coefficient. The paired terms retain the earlier upper cutoff as in the bypass certificate. No subsequent step lowers $B(u)$.
- **All active and ordered, five costs.** Use the two capped first-node bounds $\min\{H_{K_+}(c_i),K_++1\}$ and $K_++1$ for the remaining positive costs, then drop the caps only after evaluation. As before $B$ is nondecreasing and its additive gap is $\delta$. The extra physical shortcut already gives $S\le169(K_++1)/1000<1$ wherever it is used.
- **All active and ordered, six costs.** Use the forced upper expression $h$ at $K_+$ of the ordered proof. Here $h$ increases everywhere positive in its argument, and $h(c_i)>0$ since the first high threshold $s<c_1$ is active. The comparison $n_K(\theta_j(v))\le n_K(c_j)\le h(c_j)$ proved there gives $\psi_K(v)\le h(v)-\delta$ with the original $E,M$. The later replacement of the $A$-state increments is only a weak upper estimate.

Thus wherever the relevant outer polynomial certificate applies the actual score satisfies
$$
 S\ \le\ S_{\rm upper}-\delta\sum_{i\in I}f_i(1-c_i)\ <\ 1
$$
because $S_{\rm upper}\le1$. More explicitly the bound $B(u)\ge n_K(u)+\delta>0$ permits the increase of high weights to aligned weights, if required, **after** separating the additive gap measured in the original weights. If a pair is combined, use its common upper cutoff for the two original positive margins. This establishes strictness from a non-strict polynomial certificate, without claiming the polynomial itself is strictly positive.

## 2. Inside the local box

Equality is consequently possible only in the designated ordered, all-active box. The first cutoff is $s>0$, $s<c_1$, and $Ks>M/q$ with $q=f_0$. Hence the original activation $\ell=M/(qK)$ is strictly below $s$ in these units. The local five-cost derivative disjunction and the six-cost mixed ascent both show that an off-diagonal score **at least** one yields a strictly greater diagonal score. The enlarged switch interval $s\le35/256$ is permitted on the six-cost transported diagonal. That strict increase is impossible, since on the transported active diagonal the true raw recursion telescopes to $1-S=B-K_D L\ge0$ for the genuine witness tree.

It follows that the **original** point is diagonal: all positive-node high profits agree and equal $q(1-s)<q$. The actual high switch is $a=s$ in normalized units. The local regularity tests give a strictly positive raw derivative almost everywhere on $[s,U_m]$; on $[\ell,s]$ the raw expression is $K-M/(qv)$, strictly increasing. Continuity and absolute continuity on each step establish strict increase of the canonical $N$ through $U_m=c_{m-1}$; the terminal step in the test may be a single point and is not needed beyond that. These properties are invariant under scaling back. Both hypotheses of the conditional uniqueness theorem therefore hold for every attaining seller, at **every** tight high value.

## 3. Consequences

For each fixed attaining seller, its unique adverse worst buyer has exactly nine distinct values for five costs and seventeen for six costs. These are also the respective least buyer cap sizes giving the unrestricted infimum under any well-defined tie convention, by [the separate support argument](SHARP-BUYER-SUPPORT.md). In both cases the diagonal infimum is attained: an attaining seller exists, and the associated unique buyer is precisely its diagonal tree. If a separate theorem establishes uniqueness of the diagonal minimizing parameters, this also yields uniqueness of the entire adverse pair up to common price scale; that last conclusion is conditional on that additional theorem.

**Application of the separate diagonal certificates.** The [five-cost](../../five-cost/) and [six-cost](../../six-cost/) diagonal certificates establish the respective unique minimizing parameters. Normalize each tight high buyer to one. Then the mapping from normalized seller to parameters is injective: (a_i=f_i/F_i) and (x=(1-T)/F_0), with the inverse seller masses and costs as in the tree formulas. The normalized buyer is then uniquely determined by the threshold tree. Thus in the adverse tie convention the entire attaining pair is unique up to simultaneous positive rescaling for both k=5 and k=6.
