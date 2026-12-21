# Nine seller costs: no exactly-five-live attaining seller

**Result.** In the adverse true-welfare model, a minimizing seller with nine distinct costs cannot have exactly three inactive positive cost ranks (exactly five live ranks at its high buyer). At least six positive ranks are live, by combining this result with the [previous nine-cost transfer for at most four live ranks](https://github.com/Nara3544/bellam-three-cost-welfare/blob/b4e4179fc4199720af1aaa61d795981387d73d71/unified-k/nine-lab/general-inactive-transfer/README.md). This does not rule out one or two inactive positive ranks, determine the exact nine-cost value, or settle the reduction of fully active profiles to the diagonal. The result is computer-assisted under the stated model, not an end-to-end formal verification.

## 1. Same polynomial, physical-only comparison at the new cap

Use the notation and the **original seller** block alignment of the [previous transfer, §§1–2](https://github.com/Nara3544/bellam-three-cost-welfare/blob/b4e4179fc4199720af1aaa61d795981387d73d71/unified-k/nine-lab/general-inactive-transfer/README.md). Normalize the high value to one by [ADJACENT §2](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/ADJACENT.md). Its tight canonical high score is \(S_{\mathrm{high}}=1\). Write \(\kappa\) for actual attained odds, not a fixed analytical cap. The [exact nine-cost witness](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/verify_witnesses_k8_9_10.py) gives
\[
 \kappa<T_1=448146/100000,\qquad T_1/(1+T_1)<204903/250000\le\gamma_8 ,
\]
where the final step uses the [unrestricted eight-cost proof](https://github.com/Nara3544/bellam-three-cost-welfare/blob/07dfff33cedae2c7893bcd7bcdc71130f3a2665b/unified-k/eight-lab/order-split-witness-cap/README.md). Thus the original top-conditioned canonical cap is available. All stationarity inequalities below are first derived at \(\kappa\); the upper constant \(T_1\) is substituted only in their known monotone sides.

For the three inactive ranks let \(b=c_3\), \(F=F_3\), \(Q=f_0/F\), \(C=1/F\), \(\mu=\sum_{i\le3} f_ic_i/F\), and \(p=1-C^{-1/5}\). Put \(A=1-b\), \(a=5p\) (an upper bound for the **sum** of live hazards), and \(\bar z=Aa\). AM–GM applies to the product \(F=\prod_{i=1}^{5}(1-a_i)\) of the original live survivals, so \(\sum_i a_i\le a\). The live-aligned profit list is \(Y_1=1-s\ge Y_2\ge\cdots\ge Y_5>0\), where the first live threshold \(s\ge b\) by adverse-tie block alignment. Thus the aligned total \(S=\sum_i a_iY_i\le\bar z\) as well as the original gain \(z=\sum_{i>3}f_i(1-c_i)/F\le\bar z\). These totals need not be equal. With \(m'=M'/F=C-1-S+\mu\) the aligned mean, let \(m_0=C-1-\bar z>0\); Bernoulli gives \(C>(1+5p)\) for \(p>0\). All aligned denominators satisfy
\[
 m'\ge m_0+\mu,\qquad 0<D_i=1-Y_i+\sum_{l<i}a_lY_l-\mu \le 1+\bar z .
\]
Set \(\widetilde A=1-\mu/s\). The alignment also gives \(0\le \widetilde A U_i\le U_i-\mu\le D_i\) and \(G_i\ge0\), as in the original transfer. No pointwise gain equality for the original seller follows from this alignment.

For \(T_0=454362/100000\), \(\eta_2=8/27\), \(\eta_3=81/256\), write
\[
 \Delta_T=T_0-T_1>0,\quad e_1=\eta_3T_1-\eta_2T_0>0,\quad
 e_2=\eta_3T_1^2-\eta_2T_0^2>0.
\]
The old and new bracket comparison, at identical **aligned coordinates**, is precisely
\[
 -(1+G_i/D_i)\Delta_T+
 e_2\frac{\mu\widetilde A U_i}{m'D_i}-e_1\frac{\mu}{D_i}
 \ \le\
 -\Delta_T+e_2\frac{\mu}{m_0+\mu}-e_1\frac{\mu}{1+\bar z}.       \tag{1}
\]
The old [five-live closed cube](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/HALVES.md), [MAP_R5 §§9–11](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/MAP_R5.md) and its [dependency manifest and independent coverage audit](https://github.com/Nara3544/bellam-three-cost-welfare/blob/f5bf2fd4ac0f9996ac5191cd4284eb4963d4b139/unified-k/eight-lab/order-split-milestone/DEPENDENCY_MANIFEST.md) prove \(B(T_0,2)\le1\) on every valid aligned five-rank point. It is evaluated as a polynomial certificate on these coordinates, not assumed to correspond to an attainable eight-cost seller. The old cube has 833 ordinary controls (595 and 238 from the independent archived batches) and the remaining seven-control index on both closed first-ratio halves. Its positive denominator factors persist at the mapped physical point. If (1) is nonpositive, the aligned comparison yields
\[
 1+(T_1-\kappa)F\sum_i a_iY_i
  = S_{\mathrm{high}}(\kappa)+(T_1-\kappa)F\sum_i a_iY_i
  \le B(T_1,3)\le B(T_0,2)\le1,
\]
a contradiction. The interval proof establishes this transfer on the boxes that are not already contradictory from inherited necessary conditions; it does **not** claim the new polynomial is nonnegative on the full old cube.

## 2. Small compact cover

Set \(c=c_1\), \(h=M/(f_0\kappa)<c\), \(d=M/F=C-1-z+\mu\), and \(L=T_1+1\). Define \(H\) to be the total nonroot tree weight, \(W\) the weight of nodes entered by live edges, and \(G\) their total weighted normalized gain \(E(v)/F\). Every first-level node belongs to the latter group. The variables actually subdivided are \((p,Q,b,\Delta)\), \(\Delta=Aa-z\).

* The arbitrary-inactive-count part of [FIVE_CONTACT](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/FIVE_CONTACT.md) supplies \(Q>3/4\) for exactly five live ranks; its executable comparison cap \(568/125\) exceeds \(T_1\). No subsequent exactly-two-inactive subsection is used. [BLOCK_TRANSFER](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/BLOCK_TRANSFER.md) gives \(f_0>69/200\) and \(C<200/69\); [SPARSE_FLOW](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/SPARSE_FLOW.md) gives \(b<29/100\). The root equation and prefix cap give \(C\le Lz\le 5Lp\). Hence \(p>1/(5L)>1/32\). Also \(p<1/5<1/4\) since \((5/4)^5>200/69\), so \(0\le\Delta<1\). The closed dyadic cover takes \(p\in[1/32,1/4]\), \(b\in[0,19/64]\), \(\Delta\in[0,1]\), with eight \(Q\) ranges \([(24+j)/32,(25+j)/32]\).
* Initialize \(h\ge\max\{(C-1-z)/(LQ-1),\,1-A/Q\}\). Indeed \(\mu\ge(1-Q)h\) by LIVE_BLOCK, and inactivity gives \(A\ge Q(1-h)\) because the shared high missed-price cutoff is \(\max(0,1-A/Q)\) and its canonical score is zero. These initial lower bounds and \(h\ge(C-1-z+\mu)/(T_1 Q)\) do not move actual odds. For six passes the radial inequality of [GEOMETRIC_WEIGHT](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/GEOMETRIC_WEIGHT.md) with its weaker \(P=(C/Q)[1+(1-Q)h/(b-\mu)]\) lower bound is composed with the [SPARSE_FLOW](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/SPARSE_FLOW.md) finite-count \(D_* = 1-\mu+z-3C/(5L)-C/(La)\) upper. The necessary \(D_*>0,\ L-P>0\) give \(H\ge(P+C/D_*)/(L-P)\).
* [QUADRATIC](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/QUADRATIC.md) allows \(E_0=z-QhH\) on the upper direction, \(r_0=hC(1+H)/(T_1E_0)\le1/4\), and \(c\ge2h/(1+\sqrt{1-4r_0})\). Use an upper bound on \(E_0\) and downward lower bounds in the numerator; the square root is an upper point obtained by integer bisection. A nonpositive upper \(E_0\) is contradictory. The first-price bound \(c<1/5\) is [BYPASS_PRICE](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/BYPASS_PRICE.md). Improving \(c\) improves the lower \(\mu\ge(1-Q)c\); no fixed-point convergence is assumed.
* The unrefined symmetric [PREFIX_FLOW](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/PREFIX_FLOW.md) upper for \(G\), with \(R=Qb/A\), uses
\[
 G^+= z+\frac{a\Delta}{R+a}
          +\frac{351 A a^3}{(8775/2)R+2720 a}.
\]
The last coefficient is \(c_5D_5\) in that note's formula, \(c_5=351/2720,D_5=2/25\). The ratio \(a/(R+a)\) grows with \(a\) and decreases with \(R\), so the endpoint substitution is safe. This use needs only the prefix-flow lemma for a decreasing nonnegative retained tree, not full activation or diagonal pricing. Its majorant at a prefix with preceding hazard sum \(P\) uses \(P\le1.1\) to keep the unit-coefficient grouped estimator below one; this follows directly from \(C<200/69<\exp(11/10)\), \(\sum a_i\le \log C\) (the degree-four exponential lower sum suffices for the strict comparison). The rectangular arithmetic may still traverse some nonphysical values \(a>1.1\); \(a\) is only an **upper** input to their monotone scalar estimate, while the actual preceding sums satisfy the premise.
* [THREE_LIVE §1](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/THREE_LIVE.md) gives the count-independent \(C+dW\le\kappa G+N_0(1-Q)(z-QcW)\) and \(N_0\le \kappa(1-(Qh+\mu)/b)/Q\). Its first-level denominator mean with exactly five terms is at most \(1-\mu+(2/5-1/a)z\); this uses \(\sum z_i^2\ge z^2/5\). It is positive and decreases with \(z\) on our entire \(a\le5/4\) box. Thus insert the lower \(Z=\max(z_{\rm lo},(C/L)_{\rm lo})>0\) in numerator and denominator to get a conservative lower \(W\). Replacing \(\kappa\) by \(T_1\) only enlarges the upper \(G\) and positive score budgets, not stationarity. On original variables \(d>0\), so increasing lower \(W\) increases the lower \(C+dW\) and decreases the nonnegative prefix gain upper. All the one-sided quantities in the code are used only at conservative endpoints: in particular \(\mu\)'s lower estimate is not assumed a two-sided enclosure of the true mean.
* Finally for (1) its positive ratio is bounded with upper \(\mu\le(1-Q)b\) and lower \(m_0>0\), because \(\mu/(m_0+\mu)\) increases with \(\mu\). Drop its negative term in the first inexpensive test; after six refinements use the lower \(\mu\) and an upper \(\bar z\) in the negative term. A strict negative upper gap is sufficient. There are no selected-argument equality or threshold differentiability assumptions added to the old proof.

All the input odds inequalities can be verified directly with rational arithmetic (see the script below), e.g. \(U_9=817566823906909671/10^{18}\) satisfies \(U_9<T_1/(1+T_1)<204903/250000\). The latest six-live and seven-live cases require genuinely different additional proofs.

## 3. Reproduction

```sh
g++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all verify_nine_five_live_transfer.cpp -o verify_nine_five_live_transfer
for j in 0 1 2 3 4 5 6 7; do
  ./verify_nine_five_live_transfer "$j" || exit $?
done
python3 -B verify_five_live_constants.py
```

The checker uses signed \(\_\_int128\) intermediates with checked int64 endpoints on a \(2^{-42}\) grid; it uses no binary floating point. Every division by a nonpositive lower bound or optional range failure forces subdivision rather than acceptance. All midpoint siblings are closed. An unresolved partition or count mismatch aborts. The source checks the complete binary leaf count and independently recorded output for every selector.

| Selector \(j\) | Nodes | Leaves | Max depth |
|---:|---:|---:|---:|
| 0 | 5317 | 2659 | 27 |
| 1 | 1871 | 936 | 21 |
| 2 | 1011 | 506 | 20 |
| 3 | 675 | 338 | 17 |
| 4 | 521 | 261 | 17 |
| 5 | 447 | 224 | 17 |
| 6 | 363 | 182 | 17 |
| 7 | 297 | 149 | 17 |

Final exact source SHA-256: `8a9ecb110494d152a2bceccc07fa2a7db501309e5130eaaa011affcf6c45b983`. Only the small new compact cover is replayed by this C++; the much larger predecessor Bernstein certificate and inherited FIVE_CONTACT bound remain explicitly pinned dependencies.
