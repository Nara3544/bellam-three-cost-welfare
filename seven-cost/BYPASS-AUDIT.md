# Independent seven-cost bypass audit

## Scope and verdict

The all-active bypass argument and the rational adverse-welfare example pass independent mathematical review. This is **not** a value theorem at seven costs: the inactive and ordered alternatives are separate, and the upper witness need not optimize the model. The prefix cap relies on the existing six-cost theorem.

The statement for the shifted mean is sufficient. Adding back the common minimum increases first-best welfare and cannot increase the normalized shading prefix, by induction in the canonical recursion. A high value after shifting and scaling has first-best welfare 1 in the shifted problem; returning to the original mean can only ease the high test. If a term that was active before shifting stays under consideration, it stays active with the smaller mean.

## Mathematical checks

1. Condition on removal of the top cost to bound the prefix through that cost, since the top cost cannot add any missed positive gain in this range. The six-cost value exceeds 462573/562573, so the capped prefix obeys n_K ≤ K+1. In detail, the conditioned pointwise reserve measure is feasible on this restricted range after adding back the top type. If a partial prefix exceeded one, the finite converse at its first such test level would give a positive weighted excess against every reserve, contradicting that pointwise feasibility.
2. The first suffix maximizer convention is necessary at equality. Within a genuine bypass block, each earlier cost has lower bid profit than its selected endpoint. On the preceding step the reserve price crosses that endpoint exactly at Uᵢ; all earlier eligible reserves miss the block because they admit an earlier equally good or better bid and the adverse convention favors least acceptance. Beyond Uᵢ, the previous step no longer competes and any intermediate bid before the endpoint is strictly worse. Crossing singletons do not affect the atomless prefix. Hence every high threshold in this block agrees with Uᵢ.
3. The product of consecutive CDF ratios in a block telescopes. The block’s gain divided by zero-cost mass q is dominated by the endpoint profit factor times the sum of one minus each CDF ratio. AM–GM gives the proposed pooled bound. Preceding blocks end at or below the current cutoff, while the current block starts strictly above it. Pooling preserves each block’s mass and endpoint, so each gain increment through a preceding block at the cutoff is identical to its increment at 1. Their sum is bounded by the total mean decrease. The third-cutoff refinement uses only the positive costs through block 2, all below or at U₃. Summing their normalized masses gives 1/p₂−1, so their normalized cutoff gain is W₁+W₂−(1−p₂)(pᵢ₋₁/p₂)Yᵢ, exactly as used in the code.
4. There is a quantitative strengthening. For fixed nondecreasing dominating coefficients let b be the original raw offset excluding K. At an active cutoff the monotone raw majorant yields b ≥ n_K(Uᵢ)−K. By the six-cost cap, 1 ≥ n_K(Uᵢ)−K too. If the denominator increases by δ and the numerator increases by at least δ, the new offset is at least the weighted average of b and 1, hence also ≥ n_K(Uᵢ)−K. Consequently each final upper coefficient H (including its correction) dominates n_K(Uᵢ)+(K₊−K), and therefore dominates n_K(Uᵢ)(K₊+1)/(K+1). Replacing the third-cutoff cap by H₃ when H₃ exceeds that cap only enlarges the upper estimate. The certificate thus gives the uniform score bound **(K+1)/(K₊+1)** for all-active bypasses. In particular there is strict separation for K<K₊.
5. Multiplication by 100000 times the product of Dᵢ is legitimate on the physical domain. The correction uses (100000 qD₃+T₃) because 100000 qD₃(K₊+1−H₃) is exactly that quantity. The generator takes only the r=5 refinement. The five inter-cost slots independently split or join; all 32 masks except the all-split mask are covered by block counts 1,5,10,10,5.
6. The normalized Bernstein matrix is the standard monomial conversion by the factorial identity. The integer matrix row sums times the maximum absolute input control each signed contraction, and the product of binomial factors is checked. The scale bound controls the quotient times the scale and independently the remainder times the scale. Using nonnegative remainders implements a downward floor even at negative entries. Absolute input ≤ 2⁶¹ ensures the arithmetic midpoint and sum of both minima are safe. The de Casteljau work arrays are updated left-to-right, so no updated entry is consumed in its own averaging pass. Recursive slots reserve more than the allowed depth; candidate scoring does not determine success unless both child coefficient grids are nonnegative. The fixed ratio indices can independently subdivide the remaining axes since each associated basis value is nonnegative.

## Independent checks

- Rebuilding the seller CDF backward from 1, reconstructing the buyer tree using indifference prices, and finding only crossings with the **best** feasible higher bid gives 33 distinct values, 35 cuts and 70 probes (at each cut, one-third into each open cell and above the last cut). Direct expected true welfare, not a normalized-loss shortcut, is maximized on 36 of these probes. Exact-rational comparison gives 0.822245276868055691214645792412741975… strictly below 462573/562573. See [the alternative witness checker](audit_upper.py).
- Independently constructing physical pooled costs and gains for two deterministic rational points per composition (one with equal consecutive endpoint profits) agrees exactly with sparse-polynomial evaluation in all 62 checks. These are **spot checks** of the algebra, distinct from the full-range sign certificate. See [the comparison script](audit_bypass_points.py).
- Full supplied generator/checker pipeline successfully replayed from scratch on Python 3.12.16, NumPy 2.3.5, GCC 14.2.0 with C++20, OpenMP and three threads. The no-argument generator and checker exited successfully. 31 compositions gave 586,249 negative-initial-coefficient calls, maximum depth 30. The five r=5 cases in generator order contributed 100,175; 104,223; 111,073; 110,704; 107,921 (534,096 total). The original rational witness checker also passed independently.

From the proof source directory:

~~~bash
set -euo pipefail
python3 -B audit_upper.py
OPENBLAS_NUM_THREADS=1 python3 -B audit_bypass_points.py
python3 -B upper.py
g++ -std=c++20 -O3 -march=native -fopenmp bern.cpp -o bern
OPENBLAS_NUM_THREADS=1 python3 -B verify_bypass.py | OMP_NUM_THREADS=3 ./bern
~~~

Reviewed source SHA-256 values (a final added blank line in the local replay was stripped before hashing):

~~~text
8b301bb6ef276352a3aa5e1e3e35f153447dc06e6b8af1526a91c42f2681f010  verify_bypass.py
f940894209326ebeffff0c4fd75e5d7a193bb1b257a9afea6753a966b8b43b61  upper.py
e7ac9c8e4d7059bf8e7449017fd8e985b64aaa35077954acbb26036e4e5c1ab3  bern.cpp
~~~

This is an internal computational and mathematical audit, not external peer review or a full formalization.
