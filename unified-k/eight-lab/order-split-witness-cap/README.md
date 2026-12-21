# Eight costs: reduction to the equal-profit diagonal at the witness cap

**Main result.** In the adverse-tie model, the worst-case guarantee over independent buyers and at most eight seller costs equals the minimum within the true eight-cost equal-high-profit staircase family. Combining this structural reduction with the pinned [global diagonal proof](https://github.com/Nara3544/bellam-three-cost-welfare/blob/d6a0b202867dfce4df65f2a767d1b69958ab4562/unified-k/eight-lab/sharp-diagonal/SHARP_DIAGONAL.md) gives the exact algebraic unrestricted guarantee and the 55-decimal enclosure in §5. The off-diagonal reduction is
$$
\gamma_8=\min_{a\in(0,1)^7,\ x\in(0,1)}\frac{B_8(a,x)}{B_8(a,x)+L_8(a,x)}.
$$
An unrestricted adverse minimizing pair can be represented by this family after normalization and canonical buyer replacement. The reduction itself does not calculate the minimum, prove uniqueness of unrestricted buyers, or extend to nine or more seller costs.

## 1. Exact witness cap and existence

The model is one deterministic reserve chosen for each instance, independent nonnegative buyer and seller values with finite means and positive first best, the seller accepting at equality, the buyer minimizing acceptance in profit ties, and opt-out at zero profit. Let $\kappa=\gamma_8/(1-\gamma_8)$ be the attained odds, and distinguish three fixed comparison constants:
$$
 K_0=\frac{204903}{45097},\qquad K_w=\frac{45436146362329342}{10^{16}},\qquad
 K_+=\frac{454362}{100000}.
$$
The earlier first-drop proof used $K_0$. A [rational primal witness](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/verify_witnesses_k8_9_10.py) gives $\gamma_8<U=819612280863820576/10^{18}$. In particular,
$$
 K_0<\frac{U}{1-U}<K_w<K_+<\frac{568}{125}<\frac{91}{20},\qquad
 K_w-\frac{U}{1-U}=\frac{164884423310297}{28185581115028035000000000000000}>0.
$$
The [unrestricted seven-cost theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/seven-cost/SHARP.md) gives $\gamma_7>82224/100000>K_+/(1+K_+)$, so in particular $\gamma_8<\gamma_7$. None of this uses the [coarse diagonal lower enclosure](https://github.com/Nara3544/bellam-three-cost-welfare/blob/8ce0846331838da57aed263acbef9d1b96896f18/unified-k/eight-lab/diagonal-milestone/DIAGONAL_MILESTONE.md). Positivity of $\gamma_8$ can also be seen directly. If $M=\mathbb E C>0$, set the reserve to $2M$. Markov's inequality gives $F(2M)\ge1/2$. The conditional gains from trade at an optimal bid are at least the feasible profit $(v-2M)_+/2$: positive profit forces a bid below the buyer value and each accepted cost is at most that bid. Welfare therefore is at least $M+\mathbb E(V-2M)_+/2\ge\max(M,\mathbb E V/2)$, which is at least one third of $\mathbb E\max(C,V)\le M+\mathbb E V$. If $M=0$, reserve zero is efficient. Thus $0<\kappa<K_w$ without a coarse eight-cost lower certificate.

[ADJACENT §§1–2](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/ADJACENT.md), the alternative [ATTAINMENT proof](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/ATTAINMENT.md), and the [canonical theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/finite-support/THEOREM.md) give an attaining adverse pair with exactly eight costs of positive mass, minimum zero, and a single canonical high buyer normalized to 1 above all costs. The strict seven-cost gap avoids support and benchmark degeneracy, ensures strict low-prefix feasibility, and the high test is exactly one. Any feasible perturbation gives high score at most one at these same odds. Every branch classification, canonical maximization, and derivative below is at this actual $\kappa$, never at a different odds cap.

## 2. The branch exclusions transfer at the actual odds

The [earlier dependency manifest](https://github.com/Nara3544/bellam-three-cost-welfare/blob/f5bf2fd4ac0f9996ac5191cd4284eb4963d4b139/unified-k/eight-lab/order-split-milestone/DEPENDENCY_MANIFEST.md) and [first-drop derivation](https://github.com/Nara3544/bellam-three-cost-welfare/blob/f5bf2fd4ac0f9996ac5191cd4284eb4963d4b139/unified-k/eight-lab/order-split-milestone/FIRST_DROP.md) identify all transitive assumptions. Here E8 denotes `unified-k/eight-lab/` and B3 denotes `unified-k/wave3/teamB_localization/` in the [pinned baseline](https://github.com/Nara3544/bellam-three-cost-welfare/tree/966b7b1ff457a50235b5e0ed1ea742105c612660). Let $j$ be the number of inactive (zero-score) positive ranks at the attained odds. They are the initial ranks by nested cutoffs.

| Case | Condition actually used |
| --- | --- |
| $j=7$ | The score is zero, contradicting high equality. |
| $2\le j\le6$ | [E8/MAP_R5 §§9–11](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/MAP_R5.md), C1 §7.1, and the exact closed Bernstein cubes in the manifest use the fixed $K_+$ certificate. The physical score plus $(K_+-\kappa)q\sum_i W_i$ is at most one. Here $q,W_i$ are the positive aligned mass and weights. The debit is strictly positive because $\kappa<K_w<K_+$; the proof does not need an equality classification at $K_+$. Conditioning below the top uses $\gamma_7>K_+/(1+K_+)$. |
| $j=1$ | [E8/ONE_INACTIVE](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/ONE_INACTIVE.md) and B3/INACTIVE_TRANSFER, LIVE_BLOCK, INACTIVE_STATIONARY, INACTIVE_BYPASS, STRICT_RECORD, SHARED_RECORD, FINITE_GAIN, WEIGHTED_PENALTY give the strict first-record and tied-record exclusions. Their actual-odds bounds are $91/20$ for the strict and outer shared cases and $568/125$ for the six-live central shared computation. The tied first live cutoff is $c_1$, even if $Y_2$ is not the later tying rank. Its root denominator is exactly $q c_1$. |
| $j=0$, before a drop | B3/EXPOSURE, TERMINAL_GLOBAL, TAIL_MOTION, TOP_CONTACT, FIRST_GLOBAL, TOP_FLOOR, SPLIT_JOINT, FULL_ORDER, [UNIFORM](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/UNIFORM.md) and E8/AUDIT_ACTIVATION_ORDER_EIGHT supply a fully active ordered profile, final tie, and slopes through the final high cutoff. They use $91/20$ in the eight-cost regime. The SPLIT_JOINT regime for eight and nine costs has an upper count of eight; see the retained positive-excess-child repair in the earlier first-drop audit. |
| $j=0$, first strict drop | B3/ORDER_ROWS and ORDER_SPLIT yield the same scalar inequalities as in the earlier audit. The only executable change of the newly replayed bit-directed checker is replacing the upper odds initializer by the outward upper endpoint of $K_+$. The same initial cover and cutoff/adjoint identities apply. |

The narrowing to $K_0$ in the prefatory application of E8/ATTAIN_EIGHT or ONE_INACTIVE is not used as a mathematical assumption of their stationary branches. The first-drop interval proof is the only step of that handoff needing the fresh wider replay; the lower diagonal cover at $K_0$ is not transported. No claim of raw monotonicity beyond $U_m=c_{m-1}$ or of the additional GAP_CONTACT contact result is needed.

## 3. The new computation

[verify_order_split_witness_cap.cpp](verify_order_split_witness_cap.cpp), SHA-256 `fd0c8fd9a41499d6c8b7ddc57e70b6f70b07a0349cb1fe68e4c5db2dd24dbe4d`, changes only the cap initializer in the published bit-directed core (plus its header comment). See [TRANSCRIPT.md](TRANSCRIPT.md) for the complete same-source, individually checked 30-slice record (10,169,124 outer visits), and [AUDIT.md](AUDIT.md) for scope, source comparison and verification. The cover encloses every relevant higher-cap box, not numerical sample points. It is a directed IEEE binary64 computation, with exact rational comparisons for the logarithm constants; it is not a rational or Lean replay of every sign.

~~~sh
python3 -B replay_order_split_witness_cap.py --archive-only
python3 -B replay_order_split_witness_cap.py --jobs 2
~~~

The first command checks the archived bytes, constants and counts only. The second builds and reruns the checker. Use IEEE 754 binary64 round-to-nearest, gradual input/output underflow (no FTZ/DAZ), `FLT_EVAL_METHOD=0`, no floating contraction or fast math, and the verified representation. Compare the platform with that in the archive. A width limit, node guard, arithmetic failure or missing slice is not a certificate.

## 4. Structural consequence

The attained normalized seller has full activation, and an ordered profit vector with no first strict drop. Hence the positive-rank profits $Y_i=F_i(1-c_i)/q$ share a value $x>0$, where $q=f_0$. The first cutoff $s=1-x$ is positive by activation, so $x<1$. The hazards $a_i=f_i/F_i$ lie strictly between zero and one and $c_i=1-(q/F_i)x$. This identifies the seller as an admissible eight-cost diagonal. The tight high score agrees with the raw tree score through $U_m=c_{m-1}$. By [ACTIVE_REDUCTION step 4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/ACTIVE_REDUCTION.md) and [DIAGONAL_TELESCOPING Theorems 2 and 4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/prover/DIAGONAL_TELESCOPING.md), $B_8-\kappa L_8=0$ with positive $L_8$. Its true family ratio equals $\gamma_8$. Every member of the family supplies an admissible unrestricted instance with its true ratio, giving the converse inequality and attainment of the family minimum.

This removes the off-diagonal gap through the witness level, using the earlier exact and computer-assisted dependencies. The local stationary isolation alone would not finish the argument: global localization inside the diagonal family is supplied by the separate, pinned proof below. The transitive seven-cost theorem, full five-live cube, central one-inactive checker and older padded-log engines were not re-certified as part of this new directed replay.

## 5. Sharp unrestricted value

The [global sharp-diagonal proof](https://github.com/Nara3544/bellam-three-cost-welfare/blob/d6a0b202867dfce4df65f2a767d1b69958ab4562/unified-k/eight-lab/sharp-diagonal/SHARP_DIAGONAL.md) combines the lower diagonal milestone, exact upper witness, candidate-domain restrictions, seven closed exterior selectors, four closed central selectors, actual-odds radial capture, and the A2 stationary uniqueness box. It proves every minimizing diagonal lies in that box. This identifies the global diagonal optimum with the unique algebraic root of the finite rational stationary system pinned in [the local certificate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/4265003391f9069603f9d07814b5fa6429025dbc/unified-k/eight-lab/local-sharp/README.md); that certificate's isolating cube maps strictly into the A2 box. The two arguments therefore identify the same point in overlapping charts, not merely matching decimal approximations. See the [independent analytical handoff](INDEPENDENT_HANDOFF.md) for a separate check of the composition and its scope.

By §4, the common welfare value is also $\gamma_8$, and
$$
 \frac{8196122808638203740766950262248028729147701039549613172}{10^{55}}
 <\gamma_8<
 \frac{8196122808638203740766950262248028729147701039549613173}{10^{55}} .
$$
These are rational enclosure endpoints, not a terminating decimal. The exact value is the increasing transform $\kappa_*/(1+\kappa_*)$ of the odds coordinate of the isolated root; no degree or minimal polynomial is claimed. The adverse-tie minimum is attained by an eight-cost staircase with its threshold-tree buyer. This does not assert uniqueness of the unrestricted buyer or for an arbitrary tie convention. Separately, the [earlier perturbation theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/finite-support/THEOREM.md) transfers the **infimum** to other well-defined profit-maximizing tie rules, not adverse-tie attainment or equality structure.

This is a computer-assisted proof relative to its pinned analytic and validated arithmetic chain. It is not an end-to-end Lean certificate or an assertion of external peer review. No sharp value for nine or more seller costs follows.
