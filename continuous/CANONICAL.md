# Exact canonical randomized reserves for arbitrary seller laws

This extends Bellam v2 §B.1 to arbitrary supports and addresses the “Beyond levels” question in §7. No improvement of the numerical lower bound and no sharp global guarantee are claimed. The seller \(C\) is nonnegative with finite mean \(m>0\). The buyer is independent and nonnegative, of finite mean. A weakly covering price is accepted, and the adverse buyer tie convention maximizes the loss. If \(m=0\), reserve zero is efficient. Define \(E(v)=\mathbb E[(v-C)^+]=\int_0^v F(t)\,dt\), \(W(v)=m+E(v)\), and denote adverse loss by \(L(R,v)\). Fix a target \(0<\lambda<1\), put \(\rho=1-\lambda\), and let \(\ell\) be the unique price with \(E(\ell)=\lambda m/\rho>0\). It exists since \(E\) increases strictly and unboundedly once positive.

## 1. Measurable actual loss and threshold endpoints

For \(R<v\) and \(E(v)>0\) there is some \(q\in[R,v)\) with \(F(q)>0\), so optimal profit is positive. It is attained because \(q\mapsto(v-q)F(q)\) is upper semicontinuous on the compact interval \([R,v]\) by CDF monotonicity and right continuity. There is a least maximizing price \(p_R(v)\); it minimizes acceptance and welfare among profit maxima, since additionally accepted costs yield nonnegative gains. If \(E(v)=0\), loss is zero. If \(R\ge v\), adverse opt-out gives \(L(R,v)=E(v)\). While \(R<v\), the least optimal price cannot fall as the reserve rises: either the old least price remains feasible and least-optimal, or every price in the new feasible set is larger.

For a fixed \(v\) with positive gains and any cost \(c<v\), the missed set \(I_v(c)=\{R<v:p_R(v)<c\}\) is an initial interval contained in \([0,c)\). Let \(T_v(c)=\sup I_v(c)\), with zero for an empty interval. It is nondecreasing in \(c\), hence Borel, and
\[
 L(R,v)=E(v){\bf1}_{R\ge v}+
 \int_{[0,v)}(v-c){\bf1}_{R\in I_v(c)}\,dF(c),\qquad
 [0,T_v(c))\subseteq I_v(c)\subseteq [0,T_v(c)].
\]
The right endpoint can belong to the missed set, as at adverse profit ties; no assertion about its inclusion is needed. To evaluate the cutoff, take the supremum of \(p\in[0,c)\) for which \((v-p)F(p)\ge\max_{q\ge c}(v-q)F(q)\), with zero for empty. Indeed every such \(p\) is feasible at reserve \(p\), and it weakly beats every bid at or above \(c\); conversely every missed \(R\) has an optimum \(p<c\) with this property and \(p\ge R\). The right maximum is positive because \(v>c\) and \(E(v)>0\), so any such price \(p<c\) also has positive profit. This last description is optional.

For completeness \(L(R,v)\) is Borel jointly in \((R,v)\), and upper semicontinuous and left continuous in \(v\) at fixed \(R\). Write
\[
 \Pi_R(v)=\sup\bigl(\{0\}\cup\{(v-q)F(q):q\in\mathbb Q,\ q\ge R\}\bigr).
\]
Rightward rational approximation of a positive optimum preserves its profit in the limit. Thus this countable supremum is the true optimal profit. It is jointly Borel, convex and 1-Lipschitz in \(v\) for each \(R\). Its left derivative at \(v>0\) is the least acceptance slope among optimal actions, including opt-out slope zero. To see this, comparing the best action at \(v'\uparrow v\) with any optimal action at \(v\) bounds the slope of the former by each optimum slope at \(v\), and bounds the secant between them. With positive limiting profit the priced optimizers at \(v'\) lie in a common bounded interval and stay a positive distance below \(v\). On a subsequence their prices tend to \(p\in[R,v)\) and acceptances tend to \(y\le F(p)\). Profit convergence gives \((v-p)y=\Pi_R(v)>0\), forcing \(p\) optimal and \(y=F(p)\). Hence this limit is the least optimum slope, as claimed. In the zero-profit case the left derivative is zero since all smaller profits are zero.

Convex left derivatives on \((0,\infty)\) are left continuous and nondecreasing. Therefore for positive profit the associated adverse price \(p=v-\Pi_R(v)/\Pi'_{R,-}(v)\) is left continuous and lower semicontinuous, using positivity of the denominator. Its achieved gains are \(\Pi_R(v)+E(p)\), with the same properties by continuity and monotonicity of \(E\). At zero profit adverse gains are zero, so lower semicontinuity and left continuity persist (all smaller profit values are zero). Subtracting from \(E(v)\) yields the stated regularity for \(L\); joint Borel follows from the countable value-difference construction of the left derivative and explicit gain formula.

## 2. Canonical fixed point by a true contraction

For \(H>\ell\) start with the closed family of continuous, nonnegative, nondecreasing \(N:[0,H]\to\mathbb R\), zero on \([0,\ell]\). It defines an atomless Stieltjes measure \(dN\) on \([0,H]\), with \(dN([0,x))=N(x)\). By the exact threshold intervals its shaded loss is
\[
 S_N(v):=\int_{[0,v)}L(R,v)\,dN(R)
        =\int_{[0,v)}(v-c)N(T_v(c))\,dF(c)\quad(0<v\le H).
\]
Point endpoints, including zero and \(H\), have zero \(dN\)-mass. Define
\[
 (\mathcal A N)(x)=\max\left(0,\sup_{\ell<u\le x}
  \left[\rho-\frac{\lambda m}{E(u)}+\frac{S_N(u)}{E(u)}\right]\right)
\]
and use zero for \(x\le\ell\). The raw bracket extends with value zero at \(\ell\). Indeed \(S_N(\ell)=0\) and, using atomlessness and the regularity from §1, \(S_N\) is upper semicontinuous and left continuous as a function of \(v\) on this compact prefix. Its integrals against \(dN\) use bounded convergence for left limits and reverse Fatou for upper semicontinuity (the cutoff \(R=v\) contributes no atom, and \(L\le H\) on the prefix). A positive supremum is attained, by upper semicontinuity on the closed compact interval. Its clipped running maximum is continuous: left continuity rules out a new jump at a left endpoint and upper semicontinuity rules out an upward jump approaching from the right. The map stays in the stated closed family.

The map preserves pointwise order. If \(T_u(c)>\ell\) then \(c>\ell\). Costs \(c\le\ell\) have gain at least \(E(\ell)\) in total for all \(u>\ell\). The normalized difference of the shade terms for any two candidates on \([0,H]\) is therefore at most
\[
 \frac{\int_{\ell<c<u}(u-c)\,dF(c)}{E(u)}
     \,\|N_1-N_2\|_\infty
 \ \le\
 \left(1-\frac{E(\ell)}{E(H)}\right)\|N_1-N_2\|_\infty .
\]
Taking running maxima and clipping are 1-Lipschitz in sup norm, so this is a strict contraction. Starting at \(N_0=0\), the Picard sequence \(N_{j+1}=\mathcal A N_j\) increases pointwise to its unique fixed point, uniformly on \([0,H]\). Only thresholds \(T_u(c)\le c<u\) enter. Restriction to shorter prefixes is consistent either by the same initial iterates or by uniqueness (prefixes ending at or before \(\ell\) simply vanish). Thus a single locally uniform limit \(N\) exists, continuous and nondecreasing on \([0,\infty)\). No truncation of the seller distribution, moving reserve sequence, or limit exchange of aggregate suprema is used.

## 3. Pass condition, probability law, and minimality

The exact condition is \(\sup_{H<\infty}N(H)\le1\). If it holds, use \(dN\) on the finite price line plus remaining mass \(1-N(\infty)\) at reserve \(\infty\), interpreted as no trade. At a finite \(v\) the shutdown contribution is \(E(v)(1-N(v))\) (strict prefix), the pre-shutdown contribution is \(S_N(v)\), and their sum is at most \(\lambda W(v)\) by the fixed point. At \(v\le\ell\) this is trivial from \(E(v)\le\lambda m/\rho\), including \(E(v)=0\). The infinite reserve can be moved to reserve zero without worsening any value, since gains are nonnegative. Averaging over a buyer distribution is permissible because \(L(R,v)\le E(v)\le v\) and \(W(v)\) is integrable. Some finite deterministic reserve obtains the target: if every finite reserve were below it, their randomized expectation would be too.

A converse minimality statement follows without the witnesses below: any pointwise feasible probability \(\nu\), possibly with atoms, satisfies \(\nu([0,v))\ge\rho-\lambda m/E(v)+S_\nu(v)/E(v)\) when \(E(v)>0\). If \(\nu([0,x))\ge N_j(x)\) at every finite \(x\), then for each cutoff \(\nu(I_v(c))\ge\nu([0,T_v(c)))\ge N_j(T_v(c))\). Taking running maxima gives \(\nu([0,x))\ge N_{j+1}(x)\). Initial domination at zero count is trivial; all iterations yield \(\nu([0,x))\ge N(x)\). Hence the compact-prefix bound is necessary for a pointwise randomized reserve. The unmodified (with possible infinite atom) construction above realizes these minimal strict prefixes exactly. The finite modified reserve has at least those prefixes. Statements about the usual right-continuous CDF of another measure with atoms must not silently replace the strict-prefix event.

## 4. Uniform finite strict witness if the test fails

For every iterate \(j\), finite \(x\), and tolerance \(\delta>0\), build a nonnegative finite **finitely supported** measure \(Q\) satisfying
\[
 \int[L(R,v)-\lambda W(v)]\,dQ(v)
 \ \ge\ N_j(x)-{\bf1}_{R<x}-\delta\quad\text{for every }R\ge0.
\]
At \(j=0\) or \(N_j(x)=0\) use zero. Otherwise choose \(u\in(\ell,x]\) attaining the positive raw maximum in \(N_j(x)\), by the established upper semicontinuity. Push the positive shading gain weights \((u-c)dF(c)\), \(c<u\), forward by \(T_u(c)\). Only thresholds above \(\ell\) affect \(S_{N_{j-1}}(u)\). Map these thresholds down to left endpoints \(t_i\le T_u(c)\) of a sufficiently fine finite partition of \([\ell,u]\), with weights \(w_i\) totaling at most \(E(u)\). Uniform continuity of \(N_{j-1}\) ensures the normalized loss in the shade sum is at most \(\delta/2\). For each \(t_i\) use a depth-\((j-1)\) witness \(Q_i\) with tolerance \(\delta/2\) and set
\[
 Q=(\delta_u+\sum_i w_i Q_i)/E(u).
\]
Here \(\delta_u\) is unit mass at \(u\). At each reserve, the actual shaded gains at \(u\) are at least \(\sum_iw_i{\bf1}_{R<t_i}\) by the initial interval property, including any exceptional ties at the endpoint. This cancels the opposite penalties from \(Q_i\). The remaining root loss includes shutdown \(E(u){\bf1}_{R\ge u}\). After division by \(E(u)\), combine this with \(-\lambda W(u)/E(u)\) and the weighted \(N_{j-1}\) terms to obtain the raw bracket at \(u\) minus \({\bf1}_{R<u}\), with total error at most \(\delta\), since \(\sum_iw_i/E(u)\le1\). Finally \(-{\bf1}_{R<u}\ge-{\bf1}_{R<x}\). Each tree has finite depth and branching, no measurable selection or minimax argument needed.

If \(N(H)>1\) at a finite \(H\), a finite iterate also exceeds 1 there. Choose that \(j,x=H\), and \(\delta<N_j(H)-1\). The witness has strictly positive uniform slack. Normalize the finite measure to an independent buyer with strictly lower best reserve ratio than \(1-\lambda\). For any alternative tie rule, lower values by \(\epsilon\) truncating at zero. The two affine optimality comparisons imply every optimizer at the new smaller value accepts no more than the old least optimum acceptance. Thus new loss is at least old adverse loss minus \(\epsilon\), uniformly in every reserve (including \(v\le\epsilon\), where its old gains are at most \(\epsilon\)). First-best welfare cannot increase. Small \(\epsilon\) preserves the strict witness for every rule with well-defined welfare.

## 5. Interpretation

For each arbitrary-support seller, the deterministic guarantee against all buyers and the pointwise randomized criterion have the same necessary-and-sufficient test: the canonical continuous envelope \(N\) never exceeds one. If it fails, a finite buyer suffices to exhibit the strict failure; there is no claim of a uniform finite support bound in the general model. For finite sellers the initial prefix agrees with Bellam's recursion; above the top cost the continued criterion encodes exactly the high-buyer tests. This gives a way to analyze true pricing jumps, limits, and adverse ties without relaxing welfare. It does not imply that the least-favorable seller is known, that the exact global bound equals the quoted \(\rho^\ast\), or that a strict witness exists at the exact sharp boundary.

See [finite horizon and attainment](HORIZON.md), [density](DENSITY.md), and [global support restrictions](SUPPORT.md).
