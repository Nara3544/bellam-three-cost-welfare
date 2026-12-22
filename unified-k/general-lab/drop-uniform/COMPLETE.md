# Completed count-independent cover for fully active sellers

The recorded computation covers all 30 closed slices at odds cap
448146/100000. The earlier timeout diagnosis in README is superseded.
Two ways to assemble the records agree on exclusion.

* [Transcript](TRANSCRIPT.md) plus the four dropuni rows in the
  [independent run](../original-split/reproductions/results.log) give
  9,473,002 outer visits. Count slice 7 once. Its two counts agree.
* Using only slices 0–6 and 11–29 from the transcript gives 8,360,616
  visits. [Resumption](resume.py) adds 1,511,760, 1,756,754, 1,820,210
  and 1,190,210 visits for slices 7 through 10 respectively, giving
  14,639,550. Splitting before recursion changes the subdivision tree.

For slice j the original first coordinate spans [1/8+j/16,1/8+(j+1)/16].
Piece p starts at 1/8+(64j+p)/1024 and ends at the start of piece p+1.
All endpoints are exactly representable in binary64. The 64 closed
pieces tile the slice, including both ends. The other three intervals
remain [0,4], [0,1], [0,128]. The injected code only reads the piece
and sets the first interval before the unchanged recursion.

Run `python3 -B complete.py` here to check source pins, the historical
archive, all checkpoint counts against the cumulative log and exact
tiling. This checks records. Use `python3 -B complete.py --fresh` for
a fresh arithmetic replay of all 30 unsplit slices. To repeat the split
run without cache, copy resume.py and the C++ source into an empty
directory and run `python3 -B resume.py` there.

## Conditional implication for every finite k ≥ 9

Assume the attaining adverse normalization, full activation at the
attained odds, the [order reduction](../order-bridge/README.md), the
analytic ORDER_ROWS and ORDER_SPLIT necessary conditions, and the
directed arithmetic contract. Nesting and the nine-cost witness give
K < 448146/100000. FULL_ORDER gives ordered positive profits and raw
increase up to U_m. A first strict drop would meet the joint necessary
conditions within the covered box, which the computation excludes.
Thus all positive profits coincide. [ACTIVE_REDUCTION step 4](../../wave3/teamB_localization/ACTIVE_REDUCTION.md)
then yields B_k = K L_k with L_k positive. The feasible staircase
inequality in the reverse direction gives γ_k = τ_D^(k).

The computation supplies no activation premise. For k ≥ 110 see
[the separate chain](../COMPOSITION_110.md). For 9–109 this implication
still requires activation or another treatment of inactive extrema.
The [analytic objections](../original-split/OBJECTIONS.md) remain
separate from coverage. No numerical minimum is inferred.

## Independent checks

The [resumption audit](AUDIT_RESUME.md) checked the 256 records and
recomputed 14 distinct pieces in 18 executions. The resumed run used
four independent processes, one per slice, with sequential pieces
within each slice. No mutable search state crosses processes. The
checkpoint directory name matches the patched source hash. This does
not authenticate individual files or substitute for arithmetic replay.

The [ORDER_ROWS audit](../rows-audit/README.md) re-derives the
flow identity, root rectangles, and nonroot score and slope bounds
under FULL_ORDER. It distinguishes the root tie, which uses a right
slope and a jump, from the nonroot brackets on the certified strip.
The adjoint identity and slope cover remain separate dependencies.

The [sharpening audit](../sharpenings/README.md) re-derives the five
refinement blocks and checks their insertion into the interval code.
The [resolution of OB-1](../sharpenings/OBJECTIONS.md#resolution-of-ob-1)
proves the remaining maxsum direction by evaluating the interval at
the lower score and upper slope endpoints. It uses the nonnegative
moments e and yW−e and requires no change to the archived source.
