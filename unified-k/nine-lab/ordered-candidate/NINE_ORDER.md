# Strict hazard order at every minimizing nine-cost diagonal

Using the exact [rational candidate-domain](NINE_CANDIDATE_DOMAIN.md), [four-prefix curvature](NINE_MIDDLE_CURVATURE.md), and [general adjacent-transport](GENERAL_ADJACENT.md) proofs, every global minimizing true equal-profit diagonal with nine seller costs has
\[
        0<a_1<a_2<\cdots<a_8<3/10.
\]
This result is only in the diagonal family and only an ordering theorem. In particular the global nine-cost lower bound and the reduction of unrestricted sellers to the family remain separate.

## Candidate premises

Let \(K_{\rm w,9}=44814591370690667/10^{16}<91/20\). The exact feasible nine-cost witness and FAMILY-INTERIOR give an interior minimizing diagonal, with actual odds \(\kappa<K_{\rm w,9}\) and strict activation \(d<\kappa r\). The nine-cost candidate domain gives \(A\le79/100\), \(1/50\le r\le113/500\), and strict \(a_i<3/10\). Use one-based rank throughout this note. At any proposed inversion, compare the raw residual at the original **fixed** \(\kappa\), with \(D=d/\kappa\). Swapping two hazards preserves \(q,A,d,D,r\). For a tie, smooth interior stationarity permits the antisymmetric direction, comparing the two perturbed swaps as in the cited lemmas; keeping \(\kappa\) fixed, strict activation and the exact witness gap persist by continuity. No arbitrary sorted-domain stationarity is assumed.

## Independently available edge pairs

1. The first-pair [aggregate transport](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/FIRST_PAIR_WEIGHT.md#10-aggregate-proof-via-the-outgoing-flow) gives \(a_1<a_2\): it only needs \(A<1\), \(r>0\), and the pair cap, not its old experimental floor. The [second-pair kernel](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/second-pair/README.md) has the same allowed sum, positive scale and individual cap and applies for arbitrary higher depth, giving \(a_2<a_3\).
2. The [third-pair kernel](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/third-pair/THIRD_PAIR.md) gives \(a_3<a_4\). Here apply its actual underlying bounds, not its printed older eight-cost conclusion. Its local kernels require the group denominator \(0<d_{\rm pair}=r+a_1+a_2\le1\), hazard caps \(3/10\), and \(r\ge19/1000\) for the negative-pole constraint. These hold at nine costs as \(r+a_1+a_2<113/500+3/5<1\). The final transported-branch absorption uses only \(A<4/5\), since \(\sum wT=S/[(1-u)(1-v)]\le A-p_2<4/5-p_2\); the unchanged \(4/5\)-Bernstein bound applies. No extra cap on \(\kappa\) or on the number of upper hazards enters this proof. Its strict tie slope remains valid.
3. The [last-pair analytic theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/tail-pairs/LAST_PAIR_ORDER.md) gives \(a_7<a_8\). The [penultimate theorem](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/tail-pairs/PENULTIMATE_PAIR_ORDER.md) then gives \(a_6<a_7\) at this cap, with its domain \(u,v,w\le3/10\) and strict activation. If a larger higher hazard is sought in the penultimate application, its terminal rival is already larger by last-pair sorting.

## The two missing middle pairs

In applying GENERAL_ADJACENT §2, the slope bound \(((e+s)n)'\le1+p_i\) follows from the derivative recurrence in LAST-SPLIT: all child derivatives are nonnegative on their physical lower cells, \(n_{j-1}\le1+p_{j-1}\), and \(\sum_j h_j(1+p_{j-1})=p_i\) by telescoping. It is not an additional finite-rank condition.

First compare \((u,v)=(a_5,a_6)\). Its common lower prefix has four sorted hazards. The higher hazard \(a_7>v\) is guaranteed by the preceding penultimate result. For every \(0\le s\le B=u+(1-u)v\le51/100\) the four-prefix curvature premises hold:
- \(p_4+s\le p_4+B<A\le79/100\); r lies in its verified interval.
- Fusing \(u,v\) raises \(d\) by \(uv\), but appending the original larger higher hazard to the unmerged pair raises \(d\) by **strictly more** than \(uv\) (GENERAL_ADJACENT §1). Hence \(d_{\rm aux}(s)\le d_{\rm aux}(B)<d_{\rm original}=\kappa D<K_{\rm w,9} D\).
- \(D<r\), and actual individual caps are strict.

Thus \(n_4'''\ge0\) on the required virtual interval. The general adjacent-transport theorem gives strict \(a_5<a_6\). At a tie, using \((a+\epsilon,a-\epsilon)\) leaves \(A,r\) unchanged, the compared hazards remain \(<3/10\), the higher hazard remains strictly above \(v\), and strict activation and auxiliary mean inequalities persist for small \(\epsilon\). The varying product changes \(B\) only by \(\epsilon^2\); since \(B<51/100\) at the tie, the needed curvature still holds in the one-sided limit and the strict antisymmetric sign excludes the tie.

Then compare \((u,v)=(a_4,a_5)\), whose lower prefix contains three sorted hazards; pad by a leading zero to use the same four-prefix checker. The already established \(a_6>a_5=v\) is the needed strictly higher hazard. Every auxiliary-domain condition, virtual mean comparison and tie argument above applies with \(p_3\) in place of \(p_4\). The many-higher-hazards transport now removes the dependence on having three instead of two upper ranks. This gives \(a_4<a_5\), completing the ordered chain.

The rank-one lower bound \(a_1>A/50\) in the nine-cost candidate-domain lemma now applies to **every** hazard by strict ordering. It may be used in subsequent globally valid nine-cost diagonal covers; this does not upgrade the local nine-cost value into a global value by itself.
