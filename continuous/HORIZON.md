# Finite-horizon test and compact worst buyer for an arbitrary seller

Uses the [arbitrary-support canonical reserve theorem](CANONICAL.md), not a new global guarantee. Take a nonnegative seller with finite mean \(m>0\), CDF \(F\), and weakly covering seller acceptance. The independent buyer uses adverse welfare ties (arbitrary-tie infima agree by downward perturbation). Let \(E(v)=\mathbb E[(v-C)^+]\) and \(W(v)=m+E(v)\). Fix loss target \(0<\lambda=1-\rho<1\). Choose any finite \(h>0\) with \(F(h)\ge1-\lambda/2\), and set
\[
 V_\lambda(F)=\frac{2h}{\lambda}.
\]
For a canonical choice use the \((1-\lambda/2)\)-quantile, or the maximum of it and any positive fixed scale to ensure \(h>0\). Finite seller distributions are not assumed. Every statement below is in original price units.

## 1. Tail inequality (independent of the whole reserve law)

Take \(v\ge V_\lambda(F)\) and \(R<v\). If \(R\le h\), the buyer can bid \(h\), giving a profit lower bound \((v-h)F(h)\). Her realized gains are at least her optimal profit because every accepted cost is at most the paid price. If \(R>h\), a bid at \(R\) gives positive profit, so every optimizer bids at least \(R\) and trades with all costs at most \(h\); their gains are at least \((v-h)F(h)\) as well. Thus for every tie rule
\[
 0\le L(R,v)\le E(v)-(v-h)F(h)
 \le v[1-F(h)]+hF(h)\le\lambda v\le\lambda W(v).
\]
This applies at \(C=h\) because equality acceptance is allowed, and at \(R=h\) by the first case. It does **not** say the above if \(R=v\); there adverse shutdown contributes \(E(v)\). The bound \(W(v)\ge v\) is simply \(\max(C,v)\ge v\).

## 2. Exact finite horizon and minimal feasible prefix

The seller passes the target for every buyer if and only if its continuous canonical function at the finite horizon satisfies \(N(V_\lambda)\le1\). Necessity follows from the earlier canonical theorem (or directly its finite strict witness if the inequality fails). For sufficiency, place \(dN\) on \([0,V_\lambda)\) and place the remaining mass \(1-N(V_\lambda)\) at \(V_\lambda\). For every \(v\le V_\lambda\) it satisfies the true canonical inequalities on the entire compact interval, with all mass at a reserve equal to \(v\) correctly counted as shutdown. A finite seller atom at a shading cutoff causes no complication because the measure below \(V_\lambda\) is continuous; a cutoff of a positive-gain seller always satisfies \(T_v(c)\le c<v\). At \(v=V_\lambda\) the positive leftover atom is therefore not erroneously counted as additional shade, but is counted in \(E(v)(1-N(v))\). For every \(v>V_\lambda\), all reserve outcomes are strictly below \(v\), so §1 applies in each reservation and implies the required bound. Thus no fixed-point evaluation above \(V_\lambda\) is needed to check feasibility. If the test fails, its constructive finite buyer witness from the earlier theorem uses only values in \([0,V_\lambda]\).

A useful equivalent construction for a known horizon \(V\ge V_\lambda\) is to apply the same finite-horizon test on \([0,V]\); it gives a reserve supported there, exact pass/fail and bounded finite strict witnesses. This allows a common horizon for finitely many or a whole interval of targets.

## 3. Attainment for the fixed seller under adverse ties

Let \(\beta=\sup_G\inf_{R\ge0}\mathbb E_G L(R,V)/\mathbb E_G W(V)\), over independent buyer laws with finite mean, and with welfare-adverse ties. Assume \(\beta>0\); if \(\beta=0\), every buyer already attains the worst loss value zero. We have \(\beta<1\): a nonsharp universal lower guarantee, e.g. Bellam's \(0.784\) or the stronger recorded \(0.787\), suffices. One can instead use the elementary fixed-seller bound at reserve zero: choose \(h\) with \(F(h)>0\), then for \(v\le 2h\) baseline ratio is at least \(m/(m+2h)>0\), while for \(v>2h\) optimal profit is at least \((v-h)F(h)\), and \(W(v)\le m+v\), giving a uniform positive ratio at reserve zero.

For thresholds \(\lambda_j\uparrow\beta\) with \(\lambda_j\in[\beta/2,\beta)\), choose a single finite \(h_0\) with \(F(h_0)\ge1-\beta/4\) and a common \(V_0=4h_0/\beta\), as allowed in §2. The tests fail since their deterministic lower guarantee would contradict the definition of \(\beta\). Each strict witness is a finitely supported probability on \([0,V_0]\), and its adverse loss is at least \(\lambda_j\) times its first best for every reserve.

Probabilities on \([0,V_0]\) are compact in the weak topology. Pass to a fixed weakly converging subsequence (not chosen per reserve) with limit \(G_*\). For each fixed \(R\), the adverse \(v\mapsto L(R,v)\) is upper semicontinuous by the exact-price proof, and bounded on this compact interval. Thus by portmanteau \(\int L(R,v)dG_*(v)\ge\limsup_j\int L(R,v)dG_j(v)\). The first-best denominator is continuous under weak convergence on this interval since \(W\) is continuous, and it is bounded below by \(m>0\). Hence the limit law has loss fraction at least \(\beta\) against every fixed finite \(R\), including a reserve equal to a buyer value or seller atom (upper semicontinuity uses exactly the adverse convention). By the definition of \(\beta\), this gives equality of the worst objective and attainment by \(G_*\). It is harmless that an arbitrary alternative tie selection need not be upper semicontinuous: equality of infima follows independently from downward perturbation, not by claiming attainment for that rule.

At \(\lambda=\beta\), the finite horizon passes (otherwise a strict witness exists), so some compactly supported pointwise optimal reserve attains the value of this fixed-seller minimax game. The affirmative-criterion construction for a general feasible target allows a top horizon atom. Section 5 proves that the optimal target instead admits an atomless choice for nondegenerate sellers. These are distribution-specific statements and not a compactness assertion across the entire class of unbounded seller distributions.

## 4. Positive value condition without a global theorem

For completeness, \(\beta>0\) for every nondegenerate seller law by the following two-value construction.

Pick \(q<d\) with \(F(q)>0\) and positive probability at some costs \(>d\); take \(d\) a continuity point and let \(c_0=\inf\operatorname{supp}(C\mid C>d)\ge d\). For a small \(\epsilon>0\), the upper tail probability inside \([c_0,c_0+\epsilon)\) is positive by definition. Set high value \(v=c_0+\epsilon\) and choose a low value \(u\) strictly between \(q\) and \(d\) (so \(E(u)>0\) since \(F(q)>0\)). For reserves \(R\le u\), bid \(u\) is feasible and earns at least \((v-u)F(q)\ge(d-u)F(q)>0\). Choose \(\epsilon<(d-u)F(q)\); then every bid at least \(c_0\) earns at most \(\epsilon\), so these reserves force the high type to miss each positive-gain cost \(\ge c_0\). If \(R>u\), the low type shuts out and loses \(E(u)>0\). A two-value buyer of positive masses therefore yields strictly positive loss fraction uniformly in reserve. Existence of \(q<d\) follows from the nondegeneracy of the distribution; if values may start at zero choose \(q\ge0\) with the same property. This completes the optional positivity proof.


## 5. At the optimal target, an atomless compactly supported reserve exists

Assume the seller is nondegenerate, so \(0<\beta<1\) by §§3–4. The continued canonical \(N_\beta\), unlike a construction forced to stop at the top seller cost, is itself a full probability CDF: it reaches 1 at a finite point and remains there. In particular an exact pointwise minimax reserve can be chosen atomless even for a finite seller. This statement allows reserve locations above the largest seller cost; the usual top-cost-atom construction is still optimal but not uniquely so.

Proof: fix a common horizon \(V=4h/\beta\), where \(F(h)\ge1-\beta/4\), for all \(\lambda\in[\beta/2,\beta]\). Let \(\ell_0>0\) satisfy \(E(\ell_0)=\beta m/(2-\beta)\), the common first zero cutoff for the smallest target. View all their operators on the fixed Banach space cone of continuous nonnegative nondecreasing prefixes on \([0,V]\) vanishing on \([0,\min(\ell_0,V)]\). Define their raw supremum from \(\ell_0\) rather than the individual cutoff; for any fixed point at target \(\lambda\), the additional raw terms up to its actual \(\ell_\lambda\) are nonpositive because its own prefix vanishes there, so its previously constructed solution is also a fixed point for the larger domain. For \(V\le\ell_0\) the map is simply zero and every target in the interval would pass, inconsistent with \(\beta>0\); hence assume \(V>\ell_0\). All maps contract with the same factor \(1-E(\ell_0)/E(V)<1\) by the earlier argument. For a fixed candidate \(P\), the sup-norm difference of the two operators is at most \(|\lambda_1-\lambda_2|(1+m/E(\ell_0))\), since the input shading term is unchanged and the affine target factor is \(-\lambda(1+m/E(u))\). The fixed-point comparison therefore gives
\[
 \|N_{\lambda_1}-N_{\lambda_2}\|_{\infty,[0,V]}
 \le |\lambda_1-\lambda_2|\left(1+\frac{m}{E(\ell_0)}\right)
          \frac{E(V)}{E(\ell_0)}.
\]
In particular continuity in \(\lambda\) is uniform on this fixed finite horizon. If \(N_\beta(V)<1\), some target below \(\beta\) still passes its common finite-horizon test, contradiction. Therefore \(N_\beta(V)=1\). The full feasibility criterion implies \(N_\beta(x)\le1\) for all finite \(x\), so it cannot increase past \(V\). Atomlessness and compact support follow from its established continuation continuity. This refines the optional endpoint atom in §3; statements there about arbitrary nonoptimal feasible targets are unchanged.

The absence of atoms at the optimal solution uses the extended reserve action set allowing any finite nonnegative price. For a one-cost seller the minimax loss is zero, the continuity-in-positive-\(\lambda\) argument does not apply, and a point reserve at the sole cost suffices.


## 6. Worked reconciliation: a fair two-cost seller and an atomic worst buyer

Let the seller have costs 0 and 1 with probability \(1/2\) each. Let \(\beta\) denote a trial loss fraction and \(\rho=1-\beta\). The two-cost normalization has \(m=1/2\) and \(E(v)=v/2\) for \(v\le1\), \(E(v)=v-1/2\) thereafter. Thus the low canonical CDF is \(N(v)=(\rho-\beta/v)^+\) for \(0<v\le1\), and \(N(0)=0\). For \(1<v<2\), the high buyer misses cost 1 if and only if \(R\le2-v\) before shutdown, so its raw continued lower envelope is
\[
 \Psi(v)=\rho+\frac{(v-1)N(2-v)-\beta}{2v-1}.
\]
The exact upper requirement with no shutdown would be \((v-1)N(2-v)\le2\beta v\). Put \(x=2-v\); when \(N(x)>0\) the difference between the right and left sides times \(x>0\) is
\[
 2\beta(2-x)x-(1-x)(\rho x-\beta)
 =(\rho-2\beta)x^2+(3\beta-\rho)x+\beta.
\]
The pointwise condition with a positive interior equality occurs when the discriminant vanishes, so solve \((3\beta-\rho)^2-4(\rho-2\beta)\beta=0\), i.e. \(1-12\beta+28\beta^2=0\). Take the smaller root
\[
 \beta=\frac{3-\sqrt2}{14},\qquad \rho=\frac{11+\sqrt2}{14}.
\]
This is Bellam's two-cost value at \(f=1/2\), as can also be checked directly. At this \(\beta\) the quadratic is a nonnegative square vanishing only at \(x_*=(1-4\beta)/(2(1-3\beta))\). It follows directly from the high pointwise conditions that the finite canonical construction is feasible: its continuous part \(N(v)=(\rho-\beta/v)^+\) below 1 is followed by an atom \(1-N(1)\) at reserve 1. Buyers \(v=1\) are shut out by that atom; buyers \(v>1\) trade efficiently there. For \(v\ge2\) all shading is absent.

The double root simplifies to \(x_*=\sqrt2-1\), which lies strictly between \(\beta/\rho\) and \(1\). At \(H=2-x_*=3-\sqrt2\), \(\Psi(H)=1\) since \((H-1)N(x_*)=2\beta H\). At all \(1<v<H\), \(\Psi(v)<1\), including the clipped case \(N(2-v)=0\); hence the extended continuous CDF obtained by taking the running maximum of the above \(\Psi\), preceded by its old prefix at 1, reaches 1 at \(H\), with no atoms at either 1 or \(H\). It stays at 1 thereafter, and the high inequality is feasible there as already shown, now with no shutdown. It uses support contained in \((0,H]\) instead of stopping at 1. The needed extra mass \(1-N(1)\) is spread over \((1,H)\).

For sharpness let a buyer have high value \(H\) of unnormalized mass 1 and low value \(x_*\) of mass \(b=(H-1)/x_*\). The high loses \((H-1)/2\) on all reserves at most \(x_*\); the low loses the same amount whenever the reserve is at least \(x_*\). At equal threshold both adverse losses occur, while at \(R\ge H\) high shutdown adds rather than reduces loss. The common minimum loss is \(L=(H-1)/2\) and first best is \(W^*=H+b(1+x_*)/2\). Its ratio loss \(L/W^*\) is \(\beta=(3-\sqrt2)/14\). Indeed the pointwise mixture just constructed is tight at both buyer values, or this equality follows by a direct rational-expression simplification. Thus a worst buyer with atomic types and a seller with a zero-cost atom coexist with a wholly atomless optimal randomized reserve.
