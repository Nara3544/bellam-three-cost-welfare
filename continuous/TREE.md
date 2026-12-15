# A constructive exact worst buyer for a compact seller

Work in true welfare, independently distributed nonnegative costs and values, finite means, weak seller acceptance, adverse buyer ties. Let a compact nondegenerate seller have maximal cost T and fixed-seller minimax loss \(\lambda\in(0,1)\). Let its canonical prefix satisfy \(N(T)<1\), as already proved for every global-minimum seller. We use the prior [exact canonical construction and price-kernel monotonicity](CANONICAL.md) and [one-high-type minimizer](SUPPORT.md). This result is structural and does not change the numerical bound.

## 1. An exact infinite tree with geometric budget

Let \(\ell\) solve \(E(\ell)=\lambda m/(1-\lambda)\), and let \(N\) be canonical. Put \(S_N(v)=\int(v-c)N(T_v(c))dF(c)\) over \(c<v\). For each x≤T with \(N(x)>0\), let \(u(x)\in(\ell,x]\) be the earliest maximizer of
\[
 \Psi(u)=1-\lambda W(u)/E(u)+S_N(u)/E(u) .
\]
Existence follows by upper semicontinuity and compactness. The selector is nondecreasing on its domain: if the running maximum at x does not grow before a later x′, its earliest attaining point is unchanged; if it grows, the new point is after x. Thus \(u\) is Borel. The cutoff \(T_v(c)\) is jointly Borel, as it is the supremum of the rational reserves (including 0) at which \(R<c\) and the least optimal bid is below c, with supremum of the empty set set to zero. If the actual missed interval is none or only an endpoint, this equals zero, while every positive cutoff has rational interior points. Only rows \(c<v\), \(E(v)>0\) are needed; the least positive-profit bid is the Borel function \(v-\Pi_R(v)/Y_R(v)\) expressing profit and the convex profit's left acceptance slope.

Fix a high buyer H>T of an optimal one-root witness. Because \(dN\) below T plus a positive pad atom at T is pointwise feasible and tight upon averaging against that witness, its high inequality has \(S_N(H)=\lambda H\). Give the tree a root high buyer of mass 1. It sends its first generation of gain-budget measure
\[
 Q_0=(T_H)_\#[(H-c){\bf1}_{N(T_H(c))>0}dF(c)] .
\]
For every active budget node at x with \(N(x)>0\), insert buyer mass \(1/E(u(x))\) per unit budget at the value \(u(x)\). Propagate child budget via the positive kernel
\[
 K(x,\cdot)
  = (T_{u(x)})_\#\left[
   \frac{u(x)-c}{E(u(x))}
     {\bf1}_{c<u(x),\,N(T_{u(x)}(c))>0}\,dF(c)
      \right] .
\]
Every propagated threshold is strictly below the parent's value (since \(T_{u(x)}(c)\le c<u(x)\)), and its mass is at most \(1-E(\ell)/E(T)=\theta<1\): children with N>0 require \(c>\ell\), and contributions from costs \(c\le\ell\) include all \(E(\ell)\). If \(\ell\ge T\), all kernel rows are zero and no positive \(S_N(H)=\lambda H\) could hold, so the division is legitimate. Let \(Q_j=Q_0K^j\). The series of row masses and all induced low buyer masses converge absolutely since \(E(u(x))\ge E(\ell)>0\). Add the high atom and normalize at the end. The buyer support lies in \([0,T]\cup\{H\}\).

For any fixed reserve R, the local threshold argument gives
\[
 \frac{L(R,u(x))-\lambda W(u(x))}{E(u(x))}
 \ge N(x)-{\bf1}_{R<x}
       -\int\big(N(y)-{\bf1}_{R<y}\big)\,K(x,dy) .
\tag{*}
\]
Proof: expand \(L/E\) into shutdown \({\bf1}_{R\ge u}\) plus the missed-cost cutoffs. For an active child its R indicator dominates \({\bf1}_{R<y}\), regardless of whether the actual cutoff includes its right endpoint. Inactive child shading is nonnegative and can be ignored. Substitute raw equality at \(u\) and use \(u\le x\). Likewise the high buyer has
\[
 L(R,H)-\lambda H
 \ge S_N(H)-\lambda H-\int(N(y)-{\bf1}_{R<y})\,Q_0(dy).
\]
The inequality is just the exact split into shutdown and shading, dropping nonnegative shutdown and inactive contributions. Sum (*) over generations and add the high root. All consecutive row terms telescope and the last norm tends to zero since \(0\le N\le1\). Thus the normalized buyer has loss at least \(\lambda\) times first best at every deterministic reserve; its first-best benchmark is positive since \(m>0\). Thus the tree gives an exact worst buyer. This avoids passing near-optimal dual witnesses to a limit.

A useful refinement: slack is nonnegative termwise consisting of (i) high shutdown, (ii) any loss from an inactive child whose \(N(y)=0\), (iii) adverse extra shading at active right endpoints, and (iv) the nonnegative indicator difference \({\bf1}_{R<x}-{\bf1}_{R<u(x)}\) for every budget node. On any reserve law supported on minimizers these slacks vanish on average. For the canonical law, type-(iv) integrals vanish automatically (\(N(x)=N(u(x))\)), as do atomless cutoff payments and inactive N; thus this alone does not force \(u(x)=x\) or rule out plateaus.

