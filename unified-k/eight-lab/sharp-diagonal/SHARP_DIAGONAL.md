# Global sharp eight-cost diagonal value

Let \(K_0=204903/45097\) and \(K_{\rm w}=45436146362329342/10^{16}\). The [completed milestone](https://github.com/Nara3544/bellam-three-cost-welfare/blob/8ce0846331838da57aed263acbef9d1b96896f18/unified-k/eight-lab/diagonal-milestone/DIAGONAL_MILESTONE.md) supplies a lower bound \(K_0\) for the true diagonal. The [exact rational witness](https://github.com/Nara3544/bellam-three-cost-welfare/blob/507cd49de5f83799c6820cd4030d722826f07007/unified-k/eight-lab/sharp-candidate-domain/verify_sharp_witness.py) and [interior attainment](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md) give a minimizing diagonal with own odds \(\kappa<K_{\rm w}\). By interior smoothness it is stationary, with strict activation. Freeze its odds \(\kappa\) before differentiation; its \(D_\kappa=C+dH-\kappa G\) has zero gradient. At the larger fixed comparison \(D_{K_{\rm w}}<0\), so any strictly positive enclosure for that different residual excludes such a minimizer. Equally, a sign of a frozen-\(\kappa\) derivative interval may exclude a stationary candidate and does not certify pointwise value positivity. These two tests must not be mixed.

The [witness-level candidate domain](https://github.com/Nara3544/bellam-three-cost-welfare/blob/507cd49de5f83799c6820cd4030d722826f07007/unified-k/eight-lab/sharp-candidate-domain/SHARP_CANDIDATE_DOMAIN.md) gives every scalar domain/moment/ordering restriction used by the boxes. From \(A\ge177/512\) and sorted \(a_7\ge A/7\), the whole top-hazard range for candidate minimizers is contained in the closed interval \([177/3584,3/10]\). The low and high cuts below are **stationary candidate** cuts, not a universal positive lower bound at \(K_{\rm w}\).

- Exterior branch 0: \([177/3584,87/1000]\).
- Exterior branch 6: \([87/1000,88/1000]\).
- Four central branches: \([88/1000,89/1000]\), \([89/1000,90/1000]\), \([90/1000,91/1000]\), and \([91/1000,92/1000]\).
- Exterior branches 5, 4, 3, 1, 2 respectively: \([92/1000,97/1000]\), \([97/1000,1/10]\), \([1/10,21/200]\), \([21/200,17/100]\), and \([7/50,3/10]\).

All adjoining boundaries are included on both sides; the two high intervals overlap on \([7/50,17/100]\). Eigenvalue tests, stationary signs, and Taylor failures on a box are never used as evidence of the wrong sign. No intermediate support count or sampled profile substitutes for a closed-cube proof.

## Exact central capture and uniqueness

The centered signed fixed-point map proves that every eligible candidate in the exact radius \(1/28\) cube in \((a_1,\ldots,a_7,r)\) is in the [A2 local box](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/A2.md), via the [wide and small contractions](https://github.com/Nara3544/bellam-three-cost-welfare/blob/d68cb3c4d83982472b7e20f8f98cbb31c0bfe75d/unified-k/eight-lab/sharp-contraction/SHARP_WIDE_CONTRACTION.md). To use this condition on a seven-hazard box, check hazard inclusion against inward dyadic radius endpoints and test the **frozen residual \(D_\kappa\) at actual odds** with radial derivative signs \(D_\kappa'(r_{\mathrm{lo}})<0<D_\kappa'(r_{\mathrm{hi}})\), evaluated for all \(\kappa\in[K_0,K_{\rm w}]\). [TRUE-RADIAL §4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md#4-the-level-crossing-and-a-unique-minimizer) supplies the unique zero and fixed sign on each side, for every positive \(\kappa\) and every fixed hazard vector. Thus if the strict signs are enclosed at both necessary endpoints (or an endpoint is already guaranteed by the candidate's known radial box), every eligible stationary radius lies in the capture cube. There is no assumption that \(D_{K_{\rm w}}'=0\) at the actual ratio minimum.

The A2 Hessian and interval proof certify a unique stationary point and its stated 50-decimal welfare bracket within A2. The capture replays guarantee the more restrictive unexpanded chart box, which is itself contained in the Hessian certificate's expanded chart box. Once every top-hazard band above has either excluded the minimizing diagonal or routed it into this local box, interior attainment implies the unique local A2 stationary point is the *global* diagonal optimum. This upgrades localization, not that point's algebraic characterization or an unrestricted seller reduction. An unrestricted sharp result requires a separate high-odds adverse-tie and off-diagonal argument.

## Exact value and algebraic description

Let \(\tau_D^{(8)}\) denote the infimum of the true equal-profit threshold-tree family with eight seller costs. Its unique minimizing parameter tuple is the very stationary point isolated in the [local-sharp proof](https://github.com/Nara3544/bellam-three-cost-welfare/blob/4265003391f9069603f9d07814b5fa6429025dbc/unified-k/eight-lab/local-sharp/README.md). In the \((a_1,\ldots,a_6,b,r)\) chart, \(b=a_6+(1-a_6)a_7\), that proof gives a unique root of an explicit finite rational stationary system in its prescribed inner cube. Its inner chart image under \(a_7=(b-a_6)/(1-a_6)\) and \(x=1/(1+r)\) is strictly inside A2's stationary uniqueness box; our whole-domain localization puts every minimizing diagonal in that same A2 box. Hence the scopes of both proofs meet at the same isolated point, not merely at overlapping numerical values. The exact algebraic characterization from local-sharp §3 applies to the globally minimizing **diagonal**. In particular the lower and upper numerators of its welfare value, both divided by \(10^{55}\), are
\[
\begin{split}
 8196122808638203740766950262248028729147701039549613172,\qquad
 8196122808638203740766950262248028729147701039549613173 .
\end{split}
\]
These are rigorous adjacent rational endpoints, not a symbolic minimal polynomial or an assertion of a terminating decimal. This theorem identifies only \(\tau_D^{(8)}\). Identifying the unrestricted \(\gamma_8\) still requires the separate reduction covering every potentially minimizing off-diagonal seller at least through \(K_{\rm w}\), including adverse ties.

## Outer replay and checked seams

The exterior checker is the [original exact diagonal cover engine](https://github.com/Nara3544/bellam-three-cost-welfare/blob/8ce0846331838da57aed263acbef9d1b96896f18/unified-k/eight-lab/diagonal-milestone/DIAGONAL_MILESTONE.md), widened to the exact witness comparison \(K_{\rm w}\), with the seven closed exterior selectors above. Branch 2 uses the strengthened \(A\in[7/20,39/50]\), \(r\in[1/50,23/100]\) bounds; the other branches retain the wider flow domain and all existing admissible necessary moment/gap masks only where designated by the old wrapper. Branches 4, 5 and 6 additionally allow the capture test just described, using dyadic radius \(\lfloor 2^{42}/28\rfloor/2^{42}\). If that test fails, all existing rigorous sign tests and the binary partition are still available. Branches 1, 2, and 4–6 skip a root child's literal zero edge with all parameter derivatives remaining zero; the suffix survival product is still updated through that edge. Neither transfer relaxes the arithmetic failure guards; any failed optional bound can only force other rigorous checks or subdividing, and every retained leaf is explicitly accounted for.

    g++ -std=c++17 -O3 verify_sharp_exterior.cpp -o verify_sharp_exterior
    for b in 0 1 2 3 4 5 6; do ./verify_sharp_exterior "$b" || exit $?; done

| Branch | Geometry and activation | Scalar | First order | Taylor | Capture | Splits | Depth |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 99 | 0 | 1 | 21440 | 0 | 21539 | 37 |
| 1 | 109 | 0 | 1 | 27580 | 0 | 27689 | 29 |
| 2 | 712 | 165 | 6 | 25450 | 0 | 26332 | 31 |
| 3 | 5 | 0 | 0 | 11181 | 0 | 11185 | 26 |
| 4 | 3 | 0 | 0 | 7686 | 3174 | 10862 | 23 |
| 5 | 6 | 0 | 0 | 8576 | 6899 | 15480 | 23 |
| 6 | 7 | 0 | 0 | 1944 | 1476 | 3426 | 19 |

Also replay the independent [four central selectors](https://github.com/Nara3544/bellam-three-cost-welfare/blob/25ad78e47384b0d2aadd36c7cd43f2af679bfbee/unified-k/eight-lab/sharp-central/SHARP_CENTRAL.md). They require exactly 19,029 / 22,998 / 26,015 / 29,171 splits and include 3,466 / 3,981 / 3,844 / 3,524 central captures in the narrower radius \(1/40\), a subset of the already proven \(1/28\) cube. Every decimal seam stands for its exact rational endpoint, and the source starts from outward dyadics around the specified closed selector, not a truncated floating boundary. The linked candidate, small/wide contraction, A2, and local-sharp replays supply the upstream assumptions and final root identification.


The exact rational witness is independently replayed in [the sharp candidate-domain package](https://github.com/Nara3544/bellam-three-cost-welfare/blob/507cd49de5f83799c6820cd4030d722826f07007/unified-k/eight-lab/sharp-candidate-domain/verify_sharp_witness.py). The pinned original A2 checker is [a2_hessian.py](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/a2_hessian.py); it is distinct from the later local-sharp stationary isolator and uses a different chart. Both can be replayed independently before applying the global bridge.

The guarded exterior translation unit has SHA-256 `c2e42f643072c06ad074dc02ce238d8711359636c3fe1e1bcae334176c7395f3`. The seven outer runs comprise 116,513 splits; the four central runs comprise 97,213 splits. These counts are replay guards or diagnostic counts, not premises of the geometric coverage argument.
