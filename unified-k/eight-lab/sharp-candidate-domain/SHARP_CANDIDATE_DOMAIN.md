# Upgrading the stationary candidate chamber to the eight-cost witness cap

This is an exact necessary-domain replay for the **diagonal family only**. Let
\[
K_{\rm w}=\frac{45436146362329342}{10^{16}}.
\]
As shown by the [exact rational witness](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/A2.md#24-witness-consistency-check) and the independent exact original-price replay in `verify_sharp_witness.py`, the minimizing eight-cost diagonal has own odds \(\kappa<K_{\rm w}\). Moreover \(204903/45097<K_{\rm w}<91/20\) by rational arithmetic. The comparison with the witness proves only an upper bound; neither this note nor the replays locate that minimizer or prove an unrestricted seller reduction at \(K_{\rm w}\).

Write \(a_1,\ldots,a_7\) for the seven positive hazards, \(A=\sum_j a_j\), \(V=\sum_j(a_j-A/7)^2\), \(r=(1-x)/x\), and \(u=a_6,v=a_7\). At every minimizing equal-profit diagonal,
\[
\begin{gathered}
0<a_1<\cdots<a_7<3/10,\qquad a_1>A/40,\\
7/20\le A\le39/50,\qquad
1/50\le r\le23/100,\qquad r\ge3A^2/20,\\
V\le\min(13/200, A^2/4),\qquad
u^2/37<v-u<3u^2 .
\end{gathered}
\]
All denominators originally required positive stay positive in these proofs. No hypotheses from the stronger global-to-local claim are used.

## Inputs and turn-by-turn transfer

1. [FAMILY-INTERIOR](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md) gives interior attainment and strict activation \(d<\kappa r\) for the true tree. Since \(\kappa<K_{\rm w}\), both activation and comparison inequalities are strict for the larger fixed cap. The only starting clearance inequalities are the exact normalized gain and weight bounds in that theorem and in [DIAG_STATIONARY §§5,9,10](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/DIAG_STATIONARY.md). The proofs of those bounds do not use the old target. The initial scalar cap \(91/20\) is unchanged. Replacing the target by \(K_{\rm w}\) preserves the finite and flow output domains, including \(A\in[177/512,403/512]\), \(19/1000<r\le15/64\), \(a_j<3/10\).
2. All six ordering lemmas (pinned links in [ordered-face-a40](https://github.com/Nara3544/bellam-three-cost-welfare/blob/c7a5292a703db3f4d843e816961a1ff96c8fe70a/unified-k/eight-lab/ordered-face-a40/README.md)) transfer from their **actual assumptions**, not their concluding sub-milestone application. The first pair's §10 aggregate lemma needs \(A<1,a_1,a_2\le3/10,r>0\), not the obsolete near-zero floor from the diagnostic discussion. The second requires \(A<1\), the same pair cap and positive scale. The third additionally uses the stated flow domain (so \(A\le403/512\) and its specified \(r\) range). Establish these three successively for the bottom four hazards. The last and penultimate pair lemmas hold at own odds under activation and the broader \(91/20\) cap. Establish the penultimate pair before the middle one: the strict penultimate order supplies the middle assumption \(v<w\) at equality, and the lower-three prefix is already sorted. The audited analytic and exact curvature inequalities for the middle lemma were verified at \(91/20\), which exceeds \(K_{\rm w}\). At equal neighboring hazards the antisymmetric interior directional signs, not mere finite-swap gains, exclude equality.
3. [Ordered-face-a40](https://github.com/Nara3544/bellam-three-cost-welfare/blob/c7a5292a703db3f4d843e816961a1ff96c8fe70a/unified-k/eight-lab/ordered-face-a40/README.md) uses a comparison cap \(K<231/50\) and the same flow domain. Its face transport estimate and strict interval signs are replayed at \(K_{\rm w}\), giving \(a_1>A/40\). Consequently all ranks satisfy \(a_i>A/40\ge7/800\) under the later shape bound; already \(a_i>177/20480\) follows from flow alone.
4. The [shape-moment](https://github.com/Nara3544/bellam-three-cost-welfare/blob/48b802b8e8bb8541719f46c505505f022da672fd/unified-k/eight-lab/shape-moment/SHAPE_MOMENT_GATE.md) and [first stationary moment](https://github.com/Nara3544/bellam-three-cost-welfare/blob/99154b2113b3379c800c044d0e3b4bf758f95819/unified-k/eight-lab/first-stationary-moment/FIRST_STATIONARY_MOMENT.md) computations preserve the same target moment and radius inequalities with the new cap. In the tilted derivative gate, the actual derivative still uses the frozen own odds. Replacing its negative term \(-\kappa J\) by \(-K_{\rm w}J\) is a conservative bound since \(J>0\).
5. The [top stationary gap](https://github.com/Nara3544/bellam-three-cost-welfare/blob/15ee93b30b3fdd71c327c37f07a12fffdb94c728/unified-k/eight-lab/top-stationary-gap/TOP_STATIONARY_GAP.md) formulas use the unchanged lower odds \(907/200\), the above ordered domain, and strict activation at the actual odds. The intermediate normalized curvature debit \(<41/50\) is unchanged: its exact rational checker already uses \(91/20\), while the floor \(a_i\ge7/800\) and scale premises still hold. The two final interval computations at \(K_{\rm w}\) reproduce both exact constants \(1/37,3\); no old sub-milestone interval sign is assumed at the larger cap.

The starting sum and radius flow box, as well as lower-floor, ordering, shape and gap assumptions needed by the exterior search, are now available unconditionally for a minimizing diagonal. These proofs use the known lower cap \(907/200\) only where indicated and do not assume that the minimum exceeds the older milestone. A later localization using the bracket \([204903/45097,K_{\rm w}]\) needs its own lower-bound argument.

## Replaying exact strengthened masks

All C++ replays below change only the fixed odds cap and expected diagnostic counters relative to their linked versions. The scalar Python replay removes unrelated identity/float diagnostics but keeps the finite arithmetic checks and analytic initial domain. Counts, guards and coverage semantics are retained.

    python3 -B verify_sharp_witness.py
    python3 -B verify_sharp_scalar.py
    for name in ordered_face_a40 shape_moment_gate first_stationary_moment top_gap_lower top_gap_upper; do
        g++ -std=c++17 -O3 "verify_sharp_$name.cpp" -o "verify_sharp_$name" || exit $?
        "./verify_sharp_$name" || exit $?
    done

Expected: scalar (1,975 visited, 837 excluded, 151 retained); finite 2,542 slabs; flow 13,257 boxes; face proof 5,278 splits; four moment modes 9,005 / 1,732 / 4,128 / 3,923 splits; tilted scale 4,606 splits; two gap covers 10,538 and 193,073 splits. Changed counts reflect the slightly weaker strict comparison at the larger cap; unresolved boxes still fail closed. Separately replay the unchanged `verify_top_gap_slope_debit.py` from the pinned top-gap folder if rebuilding the old analytic dependency: it prints 15,063 covered Fraction boxes at \(91/20\).
