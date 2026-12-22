# Nine seller costs: excluding the singleton inactive high prefix

**Result.** In the adverse-tie true-welfare model, a nine-cost attaining seller cannot have exactly one inactive positive seller rank. This uses the count-free strict first-record exclusion, an affine deletion comparison with the unrestricted eight-cost guarantee, and a directed interval cover for a shared first maximum. The result neither solves the nine-cost guarantee nor excludes a two-rank inactive prefix.

## 1. Actual odds and the exhaustive first-record split

Write \(\kappa=\gamma_9/(1-\gamma_9)\). The [exact nine-cost witness](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/verify_witnesses_k8_9_10.py) gives \(\kappa<T=448146/100000\), while the [unrestricted eight-cost result](https://github.com/Nara3544/bellam-three-cost-welfare/blob/07dfff33cedae2c7893bcd7bcdc71130f3a2665b/unified-k/eight-lab/order-split-witness-cap/README.md) gives \(\gamma_8/(1-\gamma_8)>204903/45097>K_s=22718/5000>T\). The strict support gap and [ADJACENT §§1–2](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/ADJACENT.md) yield exactly nine distinct costs at any minimizing seller and a finite one-high canonical worst buyer, taking \(1\) as the high type. Its high score is one. B3 below denotes the [pinned wave3 localization directory](https://github.com/Nara3544/bellam-three-cost-welfare/tree/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization).

If only the first positive rank is inactive, its cost \(c=c_1\) is the first maximizing high profit among the positive costs by B3/LIVE_BLOCK. B3/INACTIVE_TRANSFER gives \(h=M/(f_0\kappa)<c\). Use \(Y_i=F_i(1-c_i)/f_0\). By B3/[STRICT_RECORD](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/STRICT_RECORD.md) and its audit, \(Y_1>\max_{i>1}Y_i\) is already impossible for any \(k\ge8\) with \(\kappa\le91/20\). The higher-maximizer possibility would place at least two ranks in the first inactive block. Consequently a singleton inactive block requires \(Y_1=\max_{i>1}Y_i\). The later tying rank need not be rank two.

At reserve \(c\), the high type chooses \(c\) by least acceptance, whereas just above \(c\) it cannot match the higher tied profit with a smaller acceptance before \(c_2\). Thus \(\theta_2(1)=c\), including when rank two is bypassed by the later tying rank. Below \(c\), the scaled canonical prefix is \([\kappa-M/(f_0 v)]_+\), strictly increasing on its positive part. The corresponding root child therefore selects \(v=c\) with denominator exactly \(f_0c\). This is the only first-rectangle tie hypothesis used below; it says nothing about the final high-profit gap.

## 2. A strict fixed-\(R\) deletion comparison

Use B3/[INACTIVE_STATIONARY](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/INACTIVE_STATIONARY.md), RECORD_CAP, and [RECORD_REINSERT](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/RECORD_REINSERT.md) with \(F=F_1,\ C=1/F,\ Q=f_0/F,\ u=1-Q,\ x=(1-c)/Q,\ R=c/x\). Units for all gains and levels are \(f_0 x=F(1-c)\). Write \(B=C/(1-c)\) for the normalized root target and \(\delta=M/(f_0x)\) for the normalized mean. The suffix tree is the frozen canonical maximizing tree with its rank-one leaves omitted. Write \(H\) for its summed nonroot weights, \(T_{\rm all}\) for all old nonroot weights, \(G\) for the weighted sum of normalized levels at suffix nonroot nodes, and \(J\) for the full omitted first-leaf score (in root units, with the incoming parent weights). All rank-one children are leaves at or below \(c\); at the high root they are discarded. Unfolding gives
\[
 B+\delta H=\kappa G+J.
\]

Now take the endpoint \(p=0\) of RECORD_REINSERT's fixed-\(R\) path. Here \(p\) is the new rank-one hazard (the old one is \(u\)). Cumulatives \(F_i\) from original rank one onward are fixed. Move the first positive mass to zero, and map all old prices and retained selected values \(\ge c\) by the increasing affine map fixing \(1\) and taking \(c\) to the new virtual first cutoff \(R/(1+R)>0\). The old bid comparisons at reserves at or above \(c\) are conjugated: every cumulative there is unchanged and every positive bidding profit is multiplied by the affine slope. At the virtual first cutoff the previous acceptance \(F\) is still available from the zero mass, so no retained later miss is lost, including least-acceptance ties. Because \(c\) is a weak first record at one, no retained later argument is below \(c\) (the positive prefix increases strictly up to \(c\)). This leaves a legal eight-cost seller with zero atom of mass \(F\), and the entire retained suffix topology is admissible. Its normalized nonroot levels and gains, hence \(H,G\), are unchanged: in the variable \(\ell=(v-c)/(1-c)\), the level is \(R+\ell\) plus later normalized gains, each preserved by the conjugation and changing units.

Along this fixed-\(R\) motion the normalized mean and root target both fall by \(D_0=R C u/Q\) at \(p=0\) (either subtract \(B(p)=C(1+R-p)/(1-p)\) or use RECORD_REINSERT). The fixed suffix has score \(K_sG-(\delta-D_0)H\). It is at most \(B-D_0\) because \(K_s/(1+K_s)<\gamma_8\), by the canonical high test. That test bounds every feasible fixed topology below its true canonical supremum even if one of the frozen raw scores after the move becomes negative: each child was admissible, coefficients are nonnegative, and the supremum includes zero. Subtracting the two comparisons yields the new necessary bound
\[
 \boxed{J\ \ge\ (K_s-\kappa)G+\frac{RCu}{Q}(1+H).}
\]
The direct fixed-cost collapse is not needed, and \(\kappa\) was not moved in any stationary equation; \(K_s\) appears only in the new legal shorter-support comparison.

For the interval use \(A=RC/Q^2,\ \beta=\delta/(\kappa R),\ y=\kappa e_J\) with \(e_J=\sum_{\text{first-leaf parents}}w\ell\), and \(w_0=1-ue_J/(RH)>0\). The inherited Jensen upper is \(J\le u y(1-\beta/w_0)\). Also \(B+\delta T_{\rm all}=\kappa G+u y\), because each first leaf contributes exactly its incoming gain to the weighted level sum independently of its score. In code, \(Y\) gives an upper \(y\), \(\phi=1-\beta_{\rm lo}/w_{\rm upper}\) gives an upper last factor, and \(B+d\,\mathtt{total}-uY\) gives a lower numerator at each physical point. Divide by cap \(T\) and take the nonnegative part to obtain a lower \(G\): the true numerator is \(\kappa G>0\). The right side of the boxed estimate then has the lower
\[
 (K_s-T)\max(0,\, [B+d\,\mathtt{total}-uY]/T)
       +u A Q(1+H),
\]
where each expression stands for its directed lower endpoint, not equality of their actual values. The upper \(uY\phi\) is valid at physical points, where \(J>0\) forces \(\phi\) positive. A strict comparison rejects. Otherwise, when the upper \(u\phi\) is positive, dividing the new lower by that upper strengthens the lower \(y\). It does not alter the validity of later tests in the same pass; a test using the old lower \(s\), \(w\), or total remains conservative.

## 3. Scope of the inherited interval port

B3/INACTIVE_STATIONARY, INACTIVE_BYPASS, RECORD_MASS, RECORD_REINSERT and QUADRATIC give \(9/40<t=\log C<14/25,\ 1/256<c<3/25,\ 0<u<13/50,\ 1<H<128,\ 0\le y<3\) under the broader cap \(91/20\), without a six-live count assumption. We cover \(t\) by eleven contiguous closed intervals on \([7/32,9/16]\) and the remaining coordinates by \([1/256,1/8]\), \([0,17/64]\), \([1,128]\) and \([0,3]\). Every root bin actively verifies its closed domain and overlaps the next at its endpoint.

The new code follows the audited B3/[SHARED_RECORD](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/SHARED_RECORD.md) and [WEIGHTED_PENALTY](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/WEIGHTED_PENALTY.md) inequalities, not their six-rank covers or a six-rank \(t\) restriction. All count-dependent data are reevaluated for \(N=7\):
* \(L=t-t^2/(2N)+t^3/(6N^2)\) upper-bounds the sum of the live hazards (AM–GM and the third-order exponential bound). The finite first-level pair coefficient is \((N-1)/(2N)\).
* In B3/FINITE_GAIN, \(h_n=(n-2)/(2(n-1))\), \(c_2=0\), \(c_n=h_n^2/[4(h_n-c_{n-1})]\) gives \(c_7=92125/571056\); the cubic symmetric coefficient is \(\binom{7}{3}/7^3=5/49\).
* The weighted rectangle correction uses \(1/(2N)\). Since \(1-(9/16)/7>9/10\), the tied first rectangle's strong-convexity penalty remains valid over the full widened \(t\) intervals; the coefficient of \(-\lambda^2\) is \(5(N-1)/(9N)\). This bonus replaces the deficit bracket; it is not added to a copy of the bracket.
* The deeper-weight term uses \(E(v)/(f_0x)\le E(1)/(f_0x)=R+1+a\le R+1+L\), and the first-level weighted level sum is exactly the normalized suffix high gain \(a=\sum_{i>1}a_i y_i\). This does not limit the number of deeper nodes.
* All derivatives and frozen-tree comparisons are derived at actual \(\kappa\). The code uses \(T\) only as a monotone upper substitute, with the one-sided conventions of B3/STRICT_REVIEW and SHARED_REVIEW. In particular \(G-R\beta T_{\rm all}>0\) in the upper-\(\kappa\) line from \(B=\kappa(G-R\beta T_{\rm all})+u y\), because \(B>1>u y\).

## 4. Reproduction and numerical contract

Compile for IEEE binary64 with nearest rounding, gradual subnormals, correctly rounded square root, no contraction and no unsafe optimizations; the executable checks bit layout and floating-point mode. Every primitive is enclosed with outward neighbors; the four corners are used for signed products, and every division checks a positive lower denominator. The polynomial for \(\exp t\) has a positive tail at most \(t^{11}/[11!(1-t/12)]\) on the entire box, strictly below the added \(10^{-9}\) allowance. Every split retains both closed children and an undecided node or count mismatch fails closed. The proof's new exact arithmetic obligation is a directed interval cover, not formal verification of the inherited proofs.

~~~sh
g++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math \
  -fno-unsafe-math-optimizations -frounding-math \
  -fsanitize=undefined -fno-sanitize-recover=all \
  verify_k9_one_inactive.cpp -o verify_k9_one_inactive
python3 -B verify_k9_one_inactive_parameters.py
for j in 0 1 2 3 4 5 6 7 8 9 10; do
  ./verify_k9_one_inactive "$j" || exit $?
done
~~~

| Selector | Closed \(t\) interval | Verified nodes |
|---:|:---|---:|
| 0 | 7/32 to 8/32 | 71 |
| 1 | 8/32 to 9/32 | 269 |
| 2 | 9/32 to 10/32 | 1,197 |
| 3 | 10/32 to 11/32 | 3,423 |
| 4 | 11/32 to 12/32 | 7,349 |
| 5 | 12/32 to 13/32 | 3,085 |
| 6 | 13/32 to 14/32 | 1,185 |
| 7 | 14/32 to 15/32 | 535 |
| 8 | 15/32 to 16/32 | 317 |
| 9 | 16/32 to 17/32 | 177 |
| 10 | 17/32 to 18/32 | 125 |

Total: **17,733 nodes** across the eleven boxes. Guarded source SHA-256: `22c91afc4d3dc4e4ff6959313bda118b27505f5a331d2c88c813937bc59bbd5f`. The parameter script also checks the witness and shorter-odds inequalities and the exact count and gain constants.
