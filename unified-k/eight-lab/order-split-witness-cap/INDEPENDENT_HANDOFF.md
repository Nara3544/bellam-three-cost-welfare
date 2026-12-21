# Independent handoff for eight-cost unrestricted welfare

## Exact scope

Write $\gamma_8^{\rm adv}$ for the sharp unrestricted eight-cost welfare guarantee in the adverse-to-welfare tie convention, and write $\tau_D^{(8)}=\inf_{(a,s)\in(0,1)^8}\tau_D^{(8)}(a,s)$ for the sharp guarantee of the explicit diagonal threshold-tree family. After the [higher-cap inactive and first-drop transfer](README.md) and [sharp diagonal certificate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/d6a0b202867dfce4df65f2a767d1b69958ab4562/unified-k/eight-lab/sharp-diagonal/SHARP_DIAGONAL.md), we obtain
$$
\gamma_8^{\rm adv}=\tau_D^{(8)}\in
\left(
\frac{8196122808638203740766950262248028729147701039549613172}{10^{55}},
\frac{8196122808638203740766950262248028729147701039549613173}{10^{55}}
\right).
$$
The diagonal tuple is unique, and its explicit tree is adverse attaining. This statement does not identify the original buyer of any attaining pair, and does not assert attainment or uniqueness under a different tie rule.

## Verification of the bridge

1. Let $K_{\rm w}=45436146362329342/10^{16}$ and $\tau_{\rm w}=K_{\rm w}/(1+K_{\rm w})$. The explicit feasible rational witness in the [sharp candidate-domain replay](https://github.com/Nara3544/bellam-three-cost-welfare/blob/507cd49de5f83799c6820cd4030d722826f07007/unified-k/eight-lab/sharp-candidate-domain/verify_sharp_witness.py) has welfare strictly below $\tau_{\rm w}$. Every feasible diagonal tree is an unrestricted instance and its exact best-reserve ratio is its tree value, by [DIAGONAL_TELESCOPING, Theorem 4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/prover/DIAGONAL_TELESCOPING.md). Therefore
   $$
   \gamma_8^{\rm adv}\le \tau_D^{(8)}<\tau_{\rm w}<82224/100000<\gamma_7^{\rm adv}.
   $$
   The cap and strict lower-support comparison are not statements about a particular unrestricted buyer.

2. By [ATTAINMENT, including “High equality at the attained odds”](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/ATTAINMENT.md) and [ADJACENT](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/ADJACENT.md), the strict comparison yields an attaining adverse pair admitting normalization $c_0=0<c_1<\cdots<c_7<1$, top buyer value $1$, positive seller probabilities, canonical low inequality strict, and canonical high score $S=1$ at the pair's actual odds $\kappa=\gamma_8^{\rm adv}/(1-\gamma_8^{\rm adv})$. The maximizing-variation arguments also use the high-score bound at this fixed actual $\kappa$, not at the larger computational cap.

3. Apply the independently audited higher-cap transfer with
   $\kappa<K_{\rm w}<K_+=454362/100000<568/125<91/20$.
   The inactive exclusions yield $n_\kappa(\theta_1(1))>0$. [FULL_ORDER](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/FULL_ORDER.md) orders the normalized positive-rank profits $Y_i=(1-c_i)F_i/q$, $q=f_0$. The higher-cap first-drop replay covers and rejects all 30 slices, so there is no strict ordered profit drop. It follows that $Y_i=x$ is constant. The structural implication is [ACTIVE_REDUCTION, steps 1–4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/ACTIVE_REDUCTION.md); the new replay, rather than the old computation's stated status, licenses this use at $K_+$.

4. Since $c_i<1$, $F_i>0$ and $q>0$, we have $x>0$. If $x\ge1$, every reserve $R\in(0,c_1)$ makes the zero-only bid yield at most $q(1-R)<qx$, and every larger reserve precludes that bid. At $R=0$ a zero-only adverse bid is possible only at equality $x=1$. Thus the first missed cutoff is $0$, including the empty-cutoff convention when $x>1$, which contradicts $n_\kappa(\theta_1(1))>0$. Consequently $s=1-x\in(0,1)$. With $a_i=f_i/F_i\in(0,1)$ and $P_i=\prod_{j\le i}(1-a_j)=q/F_i$, the costs are exactly $c_i=1-P_i x$. The true adverse high cutoffs now agree with the diagonal cutoffs $U_i=1-P_{i-1}x$; in particular, $U_1=s<c_1$ and $U_7=c_6$. In this first interval $n_\kappa(s)=(\kappa-d/s)^+>0$, where $d=\mathbb E[C]/q$. Hence $d<\kappa s$, equivalently the strict active radial condition.

5. The exact telescoping identity is only a *raw* identity until one checks the prefix envelope. FULL_ORDER supplies the necessary raw monotonicity on $[s,U_7]$. Alternatively, for this diagonal and $\kappa<91/20$, [UNIFORM](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/UNIFORM.md) supplies strict slope, and the monotone-prefix part of DIAGONAL_TELESCOPING Theorem 2 identifies the envelope. All relevant descendants lie in that prefix, including its endpoints; no monotonicity after $c_6$ is needed. Therefore $S_{\rm raw}=S=1$. Theorem 2 then yields $B_8-\kappa L_8=0$ with $L_8>0$. By Theorem 4, the explicit diagonal buyer for this seller has exact best-reserve ratio $B_8/(B_8+L_8)=\gamma_8^{\rm adv}$. This is a construction of a genuinely attaining tree, not merely a parameterization of the attaining seller. It proves the remaining inequality $\tau_D^{(8)}\le\gamma_8^{\rm adv}$.

6. The sharp global diagonal cover uses this same $K_{\rm w}$, the earlier certified lower milestone, all closed overlapping seams, the certified local contraction, and the strict convexity inside the A2 chart. The entire enclosure for the separate 55-place root maps strictly into the A2 stationary uniqueness box, so the exact algebraic diagonal minimizer identified there is the root found by the global cover, not merely a nearby numerical solution. See the sharp exterior theorem and [the sharp central four-band cover](https://github.com/Nara3544/bellam-three-cost-welfare/blob/25ad78e47384b0d2aadd36c7cd43f2af679bfbee/unified-k/eight-lab/sharp-central/SHARP_CENTRAL.md) and [the independent 55-place chart](https://github.com/Nara3544/bellam-three-cost-welfare/blob/4265003391f9069603f9d07814b5fa6429025dbc/unified-k/eight-lab/local-sharp/README.md).

## Other profit-maximizing tie rules

For a fixed instance and every reserve, adverse-to-welfare selection has weakly lower welfare than any other profit-maximizing selection; the same holds after maximizing over reserves. Thus $\gamma_8^{\rm adv}\le\gamma_8^{\rm rule}$. Conversely, perturb every buyer value of the explicit attaining tree downward by the same $\varepsilon>0$, maintaining positivity. The two buyer optimality inequalities at the original and perturbed values show the perturbed buyer's acceptance set is a subset of the original adverse acceptance set, for every reserve and each tree value. Theorem 4(3) gives an error that vanishes uniformly over reserves after normalizing by first-best welfare. Taking $\varepsilon\downarrow0$ proves $\gamma_8^{\rm rule}\le\tau_D^{(8)}$. This is equality of infima. It does not prove the unperturbed tree attains under an alternative rule, or characterize the alternative rule's minimizers.

## Audit limit

This memo checks the analytical handoff and full theorem scope. The exact higher-cap covers and guard transcripts are independently checked in their own artifact bundle. This is a computer-assisted result, not a claim that the economic theorem and all its branches are formalized end to end in Lean. No $k\ge9$ exact value is asserted.
