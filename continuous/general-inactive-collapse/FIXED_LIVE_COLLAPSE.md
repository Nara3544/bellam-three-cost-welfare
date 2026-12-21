# Exact fixed-live collapse identity for an inactive seller prefix

**Scope.** This is a quantitative necessary condition at an attaining finite seller, not unconditional improvement under collapsing inactive costs. It uses an independently proved *unrestricted* lower bound at the shorter support. A diagonal lower bound cannot be substituted. Actual odds and fixed comparison odds are distinct.

Use the frozen finite canonical high-tree model of LIVE_BLOCK and PREFIX_LEAKAGE. Normalize high value to 1 and lowest seller price to zero. Let \(\ell\ge1\) be the last inactive high rank, \(F=F_\ell\), \(Q=q/F\) where \(q=f_0\), \(\eta=1-Q\), \(C=1/F\), \(b=c_\ell\), \(c=c_1\), and \(d=M/F\), \(\mu=\sum_{i\le\ell}f_i c_i/F\). The actual odds are \(K\); \(h=d/(KQ)<c\). Write \(z=\sum_{i>\ell}f_i(1-c_i)/F\). The original selected live-only tree consists of the root and the nodes with a live incoming rank, using the original selected arguments. Its nonroot weight and weighted level are \(W,G\). Let \(J_0\) be the total first retained transition score from these live nodes into positive inactive ranks. At actual odds,
\[
 C+dW=KG+J_0 . \tag{1}
\]

## 1. Relax cutoffs in the right direction, preserving selected live arguments

Collapse every positive inactive atom to zero, and keep all later masses/prices and the high value fixed. Total support becomes \(k-\ell\); mean in \(F\) units drops to \(d_c=d-\mu=C-1-z>0\) and
\[
 L_c(v)=L(v)+\Delta(v),\qquad
 \Delta(v)=\sum_{i=1}^{\ell}(f_i/F)\min(c_i,v)\in[0,\mu].
\]
For each retained live edge at parent \(v\), the missed-cost cutoff does not decrease. Indeed all bids that trade the target live rank have unchanged acceptance probabilities. Only nonnegative-profit bids can matter on a retained miss, and lower bids with nonnegative profit are weakly improved. At an unchanged-profit tie a bid below the target still trades strictly less mass, because the target atom retains its positive mass. Equivalently every old reserve in the initial miss interval remains in the new miss interval. Retained argument \(u\) is at most the original cutoff, so it is at most the new cutoff, with no endpoint strictness needed for a lower certificate. No inactive subtree or positive inactive high edge is imported to the collapsed tree. The old selected live arguments remain fixed, even when some are below \(b\).

Write \(W_c,G_c\) for the new weights and weighted levels on this **same finite fixed-argument live topology**, with edge weights \(g/L_c(u)\), same gain \(g\) as the old edge. Let \(\bar K\ge K\) be any comparison odds no greater than the verified unrestricted guarantee in odds for support \(k-\ell\), and let \(N_c\) be the collapsed seller's canonical envelope at comparison \(\bar K\). Then the frozen live-only raw score uses only actual permissible cutoff arguments, so its high score is \(\le C\): the canonical maximum dominates it, even if one replaces a discarded negative child by its nonnegative envelope. The corresponding fixed tree sum is
\[
 C\ge \bar K G_c-d_c W_c . \tag{2}
\]
This is at the shortened-support target \(\bar K\), not at an artificially transferred old odds. Feasibility for every shorter seller comes from the unrestricted finite-witness theorem and the lower bound on the shorter guarantee.

## 2. Exact denominator comparison with the collapsed scores as adjoints

For each retained nonroot live node \(v\), let \(n_v^c\) be its frozen live-only raw score using \(L_c,d_c,\bar K\), so
\[
 L_c(v)n_v^c=\bar K L_c(v)-d_c+\sum_{v\to u\ \rm retained\ live}g_{vu}n_u^c.
\]
Every such score is strictly positive: \(v\ge c>h\) implies \(\bar K L_c(v)\ge K L(v)>d\ge d_c\), and gains are nonnegative. The recursion is finite and \(n_v^c\le N_c(v)\). We use the broad local ceiling independent of derivatives: \(N_c(v)\le\bar K+1\) follows from \(N_c(c_{\max})\le\bar K+1\) in the scaled odds convention and \(v<c_{\max}\), so it holds at every old selected live node.

Rewrite the collapsed recurrence with the **original** denominator:
\[
 L(v)n_v^c=(\bar K L(v)-d)+(\bar K-n_v^c)\Delta(v)+\mu
               +\sum g_{vu}n_u^c .
\]
Multiply by the old live weight \(w_v\) and sum all nonroot live occurrences. The live-child terms cancel with old \(w_u L(u)=w_v g_{vu}\). The remaining root-side term is exactly the fixed collapsed raw score from (2), so using (1) gives
\[
 \boxed{\quad J_0 \ge (\bar K-K)G+\sum_{\rm live}w_v
                      [\mu+(\bar K-n_v^c)\Delta(v)] .\quad} \tag{3}
\]
This is an exact **finite** perturbation identity followed by the true shortened-support comparison, not a directional derivative or a claim of pointwise prefix domination. Each sum term is nonnegative because \(n_v^c\le\bar K+1\) and \(\Delta(v)\le\mu\). Thus \(J_0\ge(\bar K-K)G\). Strictly positive \(v,\mu\) and a strict cap \(N_c(v)<\bar K+1\) would improve it without changing topology.

## 3. Finite obstruction to tiny inactive masses if a support gap is known

The earlier prefix score cap gives \(J_0\le N\eta(z-QcW)\) with any \(N\ge n(b)\), while (1) says \(KG=C+dW-J_0\). Hence for \(g=\bar K-K>0\),
\[
 J_0\ge \frac{g}{\bar K}(C+dW)>0,
 \qquad
 \boxed{\quad
 \eta\ge \frac{g(C+dW)}{\bar K N (z-QcW)} .
 \quad}
\]
The positive denominator follows at any candidate since \(J_0>0\). A valid unconditional coarse bound using \(N\le K+1\), \(z\le1/F=C\), \(q>0\), is \(\eta>g/[\bar K(K+1)]\). The gap improves substantially if substituted together with any upper bound on the clipped prefix score, high gain or denominator debit. It cannot by itself exclude inactive candidates when no exact shorter unrestricted lower bound lies above the current feasible cap.

## 4. A quantified credit from exact collapse

For every live parent \(v\), its normalized cumulative gain at the collapsed seller is at least \(v\), all positive live-node costs are at least \(b\), and the retained live child’s value is below its own generating cost. Thus the first-generation live node has finite maximal normalized score. A useful bound derived solely from canonical feasibility is \(n_v^c\le\bar K+1\) as above. One can obtain additional credit in (3) if a separately certified strict shorter-prefix bound \(n_v^c\le\bar K+1-\xi(v)\), \(\xi(v)>0\), is available: then the summand in (3) is at least \(\mu-\Delta(v)+\xi(v)\Delta(v)\). Even without a positive \(\xi\), for all \(c\le v\le b\) one has \(\mu-\Delta(v)=\sum_{i\le\ell} (f_i/F)(c_i-v)^+\) and can retain that credit exactly from old live nodes below the last inactive cost. No sign claim is made for arbitrary noncanonical external inputs.

## 5. Positive cap defect even without a strict shorter-support odds gap

One need not use the generic local cap \(\bar K+1\) in (3). Let \(C=1/F\) as above. At a selected live argument \(v\le1\) every collapsed child score is at most \(\bar K+1\); the retained gains sum to at most \(L_c(v)-v\) (the collapsed zero mass is exactly \(F\)). Hence
\[
 n_v^c\le \bar K+1-\frac{v+d_c}{L_c(v)}
 \le \bar K+1-\frac{1+d_c}{C}.
\]
The second inequality uses \(L_c(v)\le Cv\) and \(v\le1\); all denominators are strictly positive. In the sharper pointwise bound, \(v/L_c(v)\) can simply be lower bounded by \(1/C\) and \(d_c/L_c(v)\) retained individually. Thus, uniformly,
\[
 \mu+(\bar K-n_v^c)\Delta(v)\ge
 \min\!\left(1,\frac{1+d_c}{C}\right)\mu=\frac{1+d_c}{C}\mu .
\]
Indeed the summand is at least \(\mu-(1-\xi)\Delta\), and \(0<\xi=(1+d_c)/C<1\) since \(d_c=C-1-z\), \(z>0\). Combining with (3),
\[
 \boxed{\quad J_0\ge (\bar K-K)G+\left(1-\frac zC\right)\mu W .\quad}
\]
One may choose \(\bar K=K\) when the shorter problem is known at least as good, requiring only ordinary monotonicity by allowed supports, not a quantified gap. This new term does not necessarily dominate the generation/transfer score floor; they are simultaneous alternatives. At a strict shorter gap \(g=\bar K-K\), substituting (1) shows
\[
 J_0\ge \frac{g(C+dW)+K(1-z/C)\mu W}{\bar K}.
\]
The loss of collapsing the prefix can now be bounded without any assumptions about symbolically differentiating cutoffs or ordering the times of reserve switches under the collapse. The global exclusion of arbitrary inactive candidates remains separate.

## 6. A coarse but effective absolute floor and a fixed-support strict-gap bound

There is a simpler direct comparison valid before any score stationarity: choose the **same** tree topology and evaluate it at the original **actual** odds after collapse. Positivity of selected scores and the exact telescope show the change in the high normalized raw score is
\[
 -J_0+\sum_{\rm live} w_v[\mu+(K-n_v^c)\Delta(v)]\ge -J_0.
\]
The collapsed normalized raw score is therefore at least \(C-J_0\). It grows at least at slope \(G_c>0\) when increasing the comparison odds at fixed collapsed topology. Hence if \(J_0<G_c g\), a shorter law would beat the target \(K+g\), impossible for \(K+g\) not exceeding its unrestricted lower. This offers a second necessary condition \(J_0\ge g G_c\); it is weaker than (3) when \(G_c\le G\), but convenient for a direct value-stability comparison.

For \(k=9\), the proved unrestricted eight-cost odds strictly exceed \(\bar K=45436/10000\), while the exact feasible nine-cost witness has \(K<4481460/10^6\). Thus \(g> (45436/10000-4481460/10^6)=3107/50000\), and \(K+1<548146/10^5\). The floor in §3 yields \(\eta>1/401\) (indeed the crude exact lower is above \(1/401\)). The stronger count-sensitive floors below use the same theorem and have no dependence on the exact nine-cost unrestricted value.

In fact LIVE_BLOCK gives \(z\le(1-b)\log C<\log C\). Since \(C>1\), \(C/\log C\ge e>19/7\); the minimum is at \(C=e\), and the elementary series through \(1/5!\) already proves the last strict inequality. In the denominator of §3 use \(z-QcW\le z\) and \(N\le K+1\). Thus the stronger strict bound is
\[
 \eta>\frac{19}{7}\frac{\bar K-K_+}{\bar K(K_++1)},\qquad K_+=4481460/10^6.
\]
For a validated lower welfare ratio \(r_s\) at collapsed support \(s\), set \(\bar K=r_s/(1-r_s)\). These conservative rational floors follow by exact multiplication:

| Collapsed support \(s\) (at most) | Lower ratio \(r_s\) | Consequence at an inactive nine-cost minimizer |
| --- | --- | --- |
| 5 | \(83065234636779748/10^{17}\) | \(\eta>1/24\) |
| 6 | \(82575523973809726/10^{17}\) | \(\eta>1/38\) |
| 7 | \(82224527686805553/10^{17}\) | \(\eta>1/65\) |
| 8 | \(81961228086382037/10^{17}\) | \(\eta>1/148\) |

For the first three rows use the unrestricted lower endpoints of [five-cost](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/five-cost/README.md), [six-cost](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/six-cost/README.md) and [seven-cost](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/seven-cost/SHARP.md); the fourth uses the exact unrestricted stack pinned below. If fewer costs remain, nesting lets the same bound be used. These exclude only the indicated small conditional inactive masses, not entire inactive counts.


## 7. Use the shortest prefix groups in place of a single global cap

The score ceiling \(n_v^c\le\bar K+1-\xi\) in §5 applies to arbitrary retained live topology. Use also actual selected \(v\) compatibility from LIVE_BLOCK: each lies at least \(c\), and the first moments are bounded. The joint gate for the k=9 proof then uses simultaneously
\[
 U_*=\max\left\{
 (C+dW-KG^+)_{+},\ U_{\rm tr},\
 \frac{\bar g(C+dW)+K(1-z/C)\mu W}{K+\bar g}
 \right\},\qquad \bar g\le\bar K-K ,
\]
where the third expression is monotone increasing in \(\bar g\ge0\) at a true tuple: its derivative has numerator \(K[C+dW-(1-z/C)\mu W]>0\) since \(d\ge\mu\). Couple \(U_*\) to the first-transition inequalities in the score-aware leakage note, never with an all-prefix upper treated as a lower. At fixed \(K,\bar K\) no additional uncertainty enters. The collapse credit can be uniform in the live count if all shorter unrestricted supports already bounded above the current candidate cap. The k=9 comparison and native script are standalone with no proposal to assume the open shorter guarantee in later cases.

### Replay and dependencies

Run `python3 -B verify_fixed_live_collapse.py`. It gives 45,472 exact reserve/rank comparisons including 22,597 actual old misses over rational finite sellers, and 150 exact fixed-topology old/new signed telescopes, plus the exact general and \(k=9\) rational gap floors. The literal bid tests are regression, not the argument for all cutoffs. Use Python without `-O`.

* [Finite-witness theorem, canonical comparison at each fixed seller](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/finite-support/THEOREM.md); [odds scaling](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/prover/PREFIX_REDUCTION.md).
* [LIVE_BLOCK](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/LIVE_BLOCK.md) and [INACTIVE_TRANSFER](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/INACTIVE_TRANSFER.md) for the retained tree and activation threshold \(h<c\). [Existing prefix leakage](https://github.com/Nara3544/bellam-three-cost-welfare/blob/f5b1bd38fc655b48d98ee87e954d7d10485a9dc7/continuous/general-inactive-leakage/PREFIX_LEAKAGE.md) defines the exact first-transition telescope.
* [Exact unrestricted eight-cost theorem](https://github.com/Nara3544/bellam-three-cost-welfare/commit/07dfff33cedae2c7893bcd7bcdc71130f3a2665b) and [exact nine-cost rational witness](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/verify_witnesses_k8_9_10.py) justify the unconditional strict gap used in §6.
