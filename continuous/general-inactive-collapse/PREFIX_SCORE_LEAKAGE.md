# Inactive prefix score is bounded by a concave function of its selected level

**Scope.** This is a dimension-free necessary gate for a frozen maximizing canonical tree of an attaining seller in the low-odds bilateral trade setting. It does not yet exclude inactive sellers. It supplies a score ceiling on each prefix transition that can be coupled to the published denominator/weight leakage theorem, rather than reusing that theorem's debit as if it were new.

Let \(F=F_\ell\) at the last inactive positive cost \(b=c_\ell\), let \(q=f_0\), \(Q=q/F\), \(d=M/F\), \(h=d/(KQ)<c_1\) and \(L(u)=E(u)/F\), where \(K\) is the attained odds. Let \(B=L(b)=b-\mu\), \(\mu=\sum_{i\le\ell}f_i c_i/F\). Define
\[
 \kappa_0=\frac{Qb}{B}>0.
\]
The meanings of \(\ell,\mu\) and the attainment hypothesis follow LIVE_BLOCK. All retained selected arguments \(u\) exceed \(h\), so their levels exceed \(d/K>0\).

## 1. Concave envelope in selected level

At such an argument \(u\le b\), let \(n(u)\) be the actual canonical score evaluated at the *selected maximizing type*, so the raw recursion formula is an equality at that type. Every child of that type has smaller value and, by envelope monotonicity, score at most \(n(u)\). The selected recursion is
\[
 L(u)n(u)=K L(u)-d+\sum_j g_j(u)n_j,\qquad
 \sum_j g_j(u)=L(u)-Qu \quad\text{over all potential outgoing gains}.
\]
The bound includes ignored zero children as zero scores. It follows that \(Q u\,n(u)\le K L(u)-d\). This inequality concerns \(n(u)\) at a selected type and does not claim raw derivatives or envelope monotonicity stronger than already available. Furthermore \(L(u)\le Bu/b\) by convexity and \(L(0)=0\). Therefore for every selected prefix level \(x=L(u)\),
\[
 \boxed{\quad n(u)\le \min\!\left(n(b),\ \frac{K-d/x}{\kappa_0}\right)=:\Phi(x).\quad} \tag{1}
\]
The second bound is nonnegative on actual selected levels, increasing and concave in \(x>0\). Taking its minimum with a constant preserves concavity and monotonicity (or check the change from positive slope to zero at intersection). This is stronger than using \(\Phi(B)\) at every prefix transition, whenever the curved branch is active.

## 2. Couple to the existing count-free cutoff geometry

Let \(W\) be the weight of all nonroot live nodes, \(G\) their total weighted level, \(C=1/F\), \(H\) the total nonroot weight. For each first retained prefix transition from live parents write \(w_e\) parent weight, gain \(g_e>0\), selected level \(x_e\), and \(Z=\sum_e w_e g_e\). Its total transition score is \(J_0=\sum_e w_e g_e n(u_e)=C+dW-KG\). Let \(U=(C+dW-KG^+)_{+}\) for a valid gain upper bound, so \(J_0\ge U\). Define as in the strengthened prefix leakage theorem
\[
 L_0=(1-Q)b-\mu,\quad
 \beta=\frac{(B-d/K)/(b-h)}{2(V_{\max}-c_1)(1-Q)},\quad
 \delta(Z)=\beta(Z/W)(Z/W-L_0)_+.
\]
Here \(V_{\max}\) is any upper bound on actual live parent values, and \(b<V_{\max}\le1\) may always be arranged. The theorem gives the gain-weighted mean of \(x_e\) at most \(B-\delta(Z)\). Consequently \(\delta(Z)<B\), and concavity and monotonicity in (1) imply the new **score-aware Jensen gate**
\[
 \boxed{\quad U\le Z\min\left(n(b),\ \frac{K-d/(B-\delta(Z))}{\kappa_0}\right).\quad} \tag{2}
\]
If \(U>0\) then \(Z>0\), \(n(b)>0\), and \(\delta(Z)<B-d/K\) by the strict positivity of each local score.

There is a separate exact upper on transition gain using the full-tree telescoping edge mass. Over the live subtree alone \(\sum_{\rm live}w\,[Qv+g_{\rm all\ prefix}(v)]\le z_{\rm live}\), since \(\sum wL\) is the sum of incoming high root gains and selected gains from nonroot live parents, while all potential outgoing live gains dominate the retained ones. Since every live value is at least \(c_1\), \(Z\le z_{\rm live}-Qc_1 W\). A sharper bound using the unused prefix part is
\[
 Z\le (1-Q)[z_{\rm live}-Qc_1 W],
\]
as in THREE_LIVE: pointwise \(g_{\rm all\ prefix}(v)\le(1-Q)(v-c_1)\), equivalently \(g_{\rm all\ prefix}(v)\le (1-Q)(Qv+g_{\rm all\ prefix}(v)-Qc_1)\); sum it over live parents. Take the latter if applicable (the setting here has \(v\ge c_1\)). There is also \(Z\le (1-Q)W V_{\max}-\mu W\) if all live parents are \(\ge b\); without that extra premise the sharp monotone cap at \(V_{\max}\ge b\) still holds, because each \(g_{\rm all\ prefix}\) is increasing and has that value at \(V_{\max}\). Thus (2) is a small one-dimensional necessary optimization over \(Z\) in a closed known range, not an implicit statement that \(\delta(Z)\) can be evaluated at an independently clipped surrogate without preserving direction.

## 3. Exact elimination of the unknown transition gain

The easiest conservative implication uses \(Z_0=U/N\) with any \(N\ge n(b)\), and any valid \(Z_{\max}\ge Z\). Put \(\delta_0=\delta(Z_0)\); then \(U\le Z_{\max}\Phi(B-\delta_0)\) since \(\delta\) is increasing and \(\Phi\ge0\) at actual data. If this passes, raise the lower bound \(Z_0\leftarrow \max(Z_0,U/\Phi(B-\delta_0))\) and repeat a fixed number of times, checking positivity of all denominators. Every update is rigorous, with no convergence assumption.

A stronger one-variable elimination is analytic. Set \(x=Z/W\), \(\delta(x)=\beta x(x-L_0)_+\). For the curved branch, divide (2) by \(W/\kappa_0\) and multiply by the positive denominator \(B-\delta(x)\). The necessary inequality becomes
\[
 [Kx-\kappa_0 U/W]\,[B-\delta(x)]-dx\ge0.
\]
Check \(x\in[U/(NW),Z_{\max}/W]\), excluding \(\delta(x)\ge B-d/K\). On \(x\le L_0\) the expression is linear and on \(x\ge L_0\) it is cubic, so a directed endpoint/stationary quadratic test is finite. This yields a gate even if the easy iteration is too weak. Combining (2) with the published weight/debit inequality is valid as simultaneous necessary conditions, but never add their distinct lower bounds as though they were independent signs of one residual.


## 4. A joint use of score and transition/descendant weight

A still stronger scalar inequality follows without reusing a debit. In each retained first-prefix subtree \(e\), its own first child weighs \(r_e=w_e g_e/x_e\); all later descendants have levels at most \(x_e\). Writing \(H_p=H-W\), the exact signed telescope yields
\[
 \begin{aligned}
 J_0
 &\le K B H_p-dH_p-K\sum_e r_e(B-x_e)
   =(KB-d)H_p-K(B R_p-Z),\qquad R_p=\sum_e r_e .
 \end{aligned}
\]
Cauchy and the cutoff mean give \(R_p\ge Z/[B-\delta(Z)]\). **Independently,** (1) before Jensen gives the inverse-moment upper
\[
 \kappa_0 U\le \kappa_0 J_0\le KZ-d R_p .
\]
Consequently a necessary interval on \(R_p\) is
\[
 \frac{Z}{B-\delta(Z)}
 \le R_p\le\min\left\{
 H_p,\ 
 \frac{(KB-d)H_p+KZ-U}{KB},\
 \frac{KZ-\kappa_0 U}{d}
 \right\}.
 \tag{3}
\]
The last two bounds use distinct identities on the same exact mass; their simultaneous use (minimum) is valid. The former published weight leakage is exactly the second upper bound combined with the displayed lower. The third upper is new. Additional lower bounds on the debit for nested prefix descendants can improve (3) only after certifying disjoint contributions.

## 5. Strengthen any given prefix child by its generating rank

If a first prefix child came from rank \(i\), then it has \(u_e\le c_i\). Replace \(b,B\) in (1) by \(c_i,B_i=L(c_i)\) and truncate by \(n(c_i)\). These rank-aware \(n_i\) ceilings are valid even if some inactive positive costs have no retained first transition. For rank-specific ceilings known simultaneously and weights \(\alpha_i=\sum_{e:i(e)=i}w_e g_e/Z\), the direct first_child inverse moment inequality becomes
\[
 J_0\le \sum_i \frac{B_i}{Q c_i}
                 \sum_{e:i(e)=i} w_e g_e (K-d/x_e).
\]
Since \(B_i/c_i=L(c_i)/c_i\le B/b\) and \(K-d/x_e\ge0\), using the same global coefficient in (2) is a consistent relaxation, not an assumption of increasing score at arbitrary inputs.


## 6. A positive unconditional lower for required **first** transitions

By [BLOCK_TRANSFER](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/BLOCK_TRANSFER.md) **before** replacing the child score by a static cap, transfer from any inactive atom of price \(c_i\) to zero gives \(\sum w(v-c_i)_+ n_{i,v}\ge \beta_i C(1+H)/Q\), where \(\beta_i=h+(c_i-h)/L_+\) and \(L_+\ge K+1\). Multiply by \(f_i/F\) and sum over inactive ranks. Writing \(J_{\rm all}\) for the score on **all** retained prefix edges, including internal ones, this gives
\[
 J_{\rm all}\ge \frac{C(1+H)}{Q}
 \left[(1-Q)h+\frac{\mu-(1-Q)h}{L_+}\right].
\]
This quantity is not itself a first-transition lower. To recover one, use a finite step-budget estimate. At a prefix parent \(v\le b\) the outgoing prefix gains (retained or not) sum to \(L(v)-Qv\), so, by \(L(v)\le Bv/b\), their fraction of its own level is at most \(a=1-Qb/B=1-\kappa_0<1\). The first incoming prefix edges carry \(J_0\) in score units, and all their child levels and local net sources \(K L(v)-d\) are positive. By the raw score recurrence the next generation's total incoming score is at most \(aJ_0\): the exact parent score coefficients are \(w_v g_i(v) n_{i,v}\le w_v g_i(v)n(v)\), using monotonicity \(n_{i,v}\le n(v)\), while its current incoming score equals \(w_v L(v)n(v)\). The same bound holds at every deeper generation. Consequently \(J_{\rm all}\le J_0/\kappa_0\), giving
\[
 \boxed{\quad
 J_0\ge U_{\rm tr}:=\frac{b C(1+H)}{B}
 \left[(1-Q)h+\frac{\mu-(1-Q)h}{L_+}\right]>0 .
 \quad}
\]
The maximum \(\max(U,U_{\rm tr})\) may replace \(U\) in the other gates, because both are now bounds on **first** transitions. This remains nonvacuous when a coarse live gain upper makes \(U=0\). It uses no finite depth truncation and no restriction on live/initial block lengths. In particular
\[
 Z\min\left[n(b),\frac{K-d/(B-\delta(Z))}{Qb/B}\right]
 \ge \frac{b C(1+H)}{B}
 \left[(1-Q)h+\frac{\mu-(1-Q)h}{L_+}\right].
\]


## 7. Exact small scalar bridge, no cubic root isolation required

Because \(Z\mapsto\delta(Z)\) is nondecreasing, \(Z\mapsto KZ\delta(Z)/(B-\delta(Z))\) is nondecreasing on its physical domain. For a concrete rational box or point, bisect the **closed** range \([0,Z_{\max}]\) for an auxiliary variable \(Z\). For each subinterval \([x,y]\), use \(\delta(x)\) only, and discard if either
\[
 U> y\min\{N,(K-d/(B-\delta(x)))/\kappa_0\},
 \quad
 U+Kx\,\delta(x)/(B-\delta(x))>(KB-d)(H-W).
\]
Here \(U=\max(U_{\rm live},U_{\rm tr})\), valid constants may be outward rounded in the conservative directions, and cells whose lower \(\delta(x)\ge B-d/K\) are impossible if \(U>0\). Both inequalities decrease in rigor when the shared \(Z\)-cell is widened but improve when split; no sample quantifiers are substituted.

For a useful diagnostic, the two rational weak-survivor profiles of aggregate masks in the accompanying script are exactly excluded by this joint gate. Each has \(U_{\rm live}=0\) in its older broad relaxation, so the gain-independent first-transition floor is essential for this example. These are **not claimed physical seller/worst-buyer instances**, nor do two point exclusions certify any continuous box.


## 8. Flow-cost compatibility, effective also near \(Q=1\)

Write \(\eta=1-Q>0\) and let \(M_p=\sum_{\rm prefix}w_v L(v)\) be the total weighted level of all prefix nodes. The all-prefix incoming gain equals \(M_p\) exactly, being the sum of selected edge gains times their parent weights. The direct transitions contribute \(Z\), and all later generations have total outgoing prefix gain \(\le(1-\kappa_0)M_p\), so
\[
 \kappa_0 M_p\le Z\le M_p .
\]
Also, summing the score telescopes on prefix and on live nodes, and retaining the exact full flow yields
\[
 J_0=K M_p-d(H-W),\qquad G+M_p=\frac{C+dH}{K}.
\]
The first two identities do not need a gain-upper proxy. More directly, cancellation of all live edges, written with full outgoing gains, gives
\[
 \sum_{\rm live}w\left(Qv+g_{\rm all\ prefix}(v)\right)\le z_{\rm live}.
\]
Combining \(g_{\rm all\ prefix}(v)\le\eta(v-c_1)\) with the upper moment used in §6 yields the normalized near-zero mass constraint
\[
 \boxed{\quad
 (KB-d)(H-W) \ \ge\ U_{\rm tr},\qquad
 \frac{U_{\rm tr}+d(H-W)}{K}
 \ \le\ \frac{\eta}{\kappa_0}\left(z_{\rm live}-Qc_1W\right).
 \quad}
\]
The second inequality is sometimes sharper than the score-only small-\(\eta\) test: when \(\eta\to0\) and \(d>0\) is bounded below, it rigorously forces \(H-W=O(\eta)\) and hence \(H=W+O(\eta)\). Substituting the exact \(J_0\) into the inverse-moment ceiling in §4 retains this same scale without subtracting two order-one weights in interval arithmetic.

Let \(a_p=(H-W)/\eta\), \(\bar c=\mu/\eta\), and
\(\tau_{\rm tr}=b C(1+H)[h+(\bar c-h)/L_+]/B\).
For small inactive mass a better chart is thus \((Q,b,c_1,\bar c,a_p,\ldots)\), not \((Q,b,c_1,\mu,H,W,\ldots)\) with independent near-zero coordinates. In this chart the two finite inequalities are simply
\[
 (KB-d)a_p\ge\tau_{\rm tr},\qquad
 [\tau_{\rm tr}+da_p]/K\le (z_{\rm live}-Qc_1W)/\kappa_0.
\]
These provide both positive lower and finite upper directions on the normalized leakage without any limit or lost divisors. No new hypothesis of block narrowness is made.

Reference: [strengthened leakage §3](https://github.com/Nara3544/bellam-three-cost-welfare/blob/f5b1bd38fc655b48d98ee87e954d7d10485a9dc7/continuous/general-inactive-leakage/PREFIX_LEAKAGE_STRENGTHENED.md), [THREE_LIVE](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/THREE_LIVE.md), [LIVE_BLOCK](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/LIVE_BLOCK.md).
