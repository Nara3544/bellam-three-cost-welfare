# Canonical reserve densities and a sharp local differential bound

This strengthens the [arbitrary-seller canonical construction](CANONICAL.md) and its [finite-horizon attainment corollary](HORIZON.md). For every \(0<\lambda<1\) and finite-mean nonnegative seller of positive mean \(m\), its compact-prefix canonical \(N\) is locally Lipschitz, and
\[
 0\le N'(u)\le(1-\lambda)\frac{F(u)}{E(u)}
 \quad\text{for a.e. }u>\ell,\qquad N'(u)=0\quad(u<\ell).
\]
When the target equals the fixed-seller minimax loss fraction \(\beta\in(0,1)\), its exact canonical optimal probability reserve has compact support and an absolutely continuous (indeed bounded-density) law. This is not a stronger numerical guarantee. It permits arbitrary seller and buyer atoms under adverse ties, and reserve prices above any finite maximal seller cost.

## 1. One-sided true shading inequality

As in the canonical note let \(S_N(v)=\int_{[0,v)}L(R,v)dN(R)\), for any continuous nondecreasing prefix \(N\) vanishing through its initial cutoff. For \(v>u\) and an already open reserve \(R<u\), trade acceptance is nondecreasing in the buyer value by the two affine optimality inequalities. All newly included trades are nonnegative-gain at the larger value. Thus actual gains are nondecreasing and \(L(R,v)-L(R,u)\le E(v)-E(u)\); ties at the old value do not require any differentiability. For a newly opened reserve \(u\le R<v\), if \(E(v)>0\) then profit is positive and the optimum price is at least \(R\). Every cost at most \(u\) is therefore traded, contributing at least \(E(u)\) in gains. If \(E(v)=0\), neither type has any gains or shade at all. Thus its new pre-shutdown \(L(R,v)\) is likewise at most \(E(v)-E(u)\). Integrating the two comparisons and using strict prefixes of the atomless construction gives
\[
 S_N(v)-S_N(u)\le N(v)[E(v)-E(u)] .
\]
It would be false to compare the *raw full loss* upward across \(v=R\) as if shutdown had persisted, but the expression above truncates at \(R<v\) and its new reserve contribution has exactly the proper sign. This yields a one-sided bound for all \(u,v\), not merely at points of differentiability.

## 2. Lipschitz running maximum and density

Let \(N\) be the canonical fixed point, let \(\rho=1-\lambda\), and set \(\Psi(u)=\rho-[\lambda m-S_N(u)]/E(u)\) for \(u\ge\ell\), with \(\Psi(\ell)=0\). It is upper semicontinuous and left continuous. From §1 and the identity
\[
 \Psi(v)-\Psi(u)=\frac{S_N(v)-S_N(u)
               +(\rho-\Psi(u))[E(v)-E(u)]}{E(v)}
\]
we have
\[
 \Psi(v)-\Psi(u)\le [N(v)+\rho-\Psi(u)]\frac{E(v)-E(u)}{E(v)}
 \qquad(\ell\le u<v).
\]
On any compact prefix with \(v\le H\), the first factor is bounded above (use \(S_N\ge0\), \(\Psi(u)\ge\rho-\lambda m/E(\ell)=0\), and \(N(v)\le N(H)\)), \(E(v)\ge E(\ell)>0\), and \(E\) is 1-Lipschitz. Hence \(\Psi(v)-\Psi(u)\le C_H(v-u)\). Its running maximum with zero has the same one-sided Lipschitz upper bound: if it increases between \(u\) and \(v\), take a maximizing \(w\in(u,v]\); then \(N(v)-N(u)=\Psi(w)-N(u)\le\Psi(w)-\Psi(u)\), giving the bound. It is nondecreasing already, so that is an ordinary Lipschitz bound. The prefix below \(\ell\) is zero and continuity patches through the join.

For the density inequality, first note that if \(N(u)>\Psi(u)\), upper semicontinuity gives a right neighborhood in which \(\Psi<N(u)\), so the right derivative of \(N\) is zero there at \(u\). If \(N(u)=\Psi(u)\), choose a maximizing \(w\in(u,v]\) whenever \(N(v)>N(u)\) and apply the displayed inequality to \(w,u\). Since \(N(w)\le N(v)\), \(E(w)\ge E(u)\), and \(E(w)-E(u)\le E(v)-E(u)\), this yields
\[
 0\le \frac{N(v)-N(u)}{v-u}
 \le [N(v)+\rho-N(u)]\frac{E(v)-E(u)}{E(u)(v-u)}.
\]
The inequality is also true when \(N(v)=N(u)\). Letting \(v\downarrow u\) bounds the upper right slope by \(\rho F(u)/E(u)\), since the right derivative of \(E\) is \(F(u)\) even at a seller atom (average of its right-continuous CDF). At almost every \(u\), \(N\) is differentiable by Lipschitzness, establishing the claimed density bound. In particular it is bounded by \(\rho/E(\ell)\) where nonzero. At the nondegenerate fixed-seller optimum, earlier finite-horizon continuity proof shows \(N(V)=1\) at some finite \(V\) and stays 1 thereafter. Hence there is no residual reserve atom; the entire exact probability \(dN=N'(r)\,dr\) is compactly supported and absolutely continuous.
