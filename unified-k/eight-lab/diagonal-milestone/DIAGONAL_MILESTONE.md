# The eight-cost equal-profit milestone

In the independent buyer–seller model with adverse ties (including zero-profit opt-out), the welfare ratio of every member of the true eight-cost equal-high-profit staircase family is at least
\[
 \tau=\frac{204903}{250000}=0.819612 .
\]
Together with the [pinned eight-cost reduction to that family](https://github.com/Nara3544/bellam-three-cost-welfare/blob/f5bf2fd4ac0f9996ac5191cd4284eb4963d4b139/unified-k/eight-lab/order-split-milestone/README.md), this proves the same **lower bound** for the unrestricted eight-cost guarantee, under that reduction's pinned proof chain. This is not an exact value, a uniqueness theorem, a claim that the two infima always coincide, or a result for \(k\ge9\).

## 1. Why it suffices to exclude one class of minima

Use seven positive hazards \(a_1,\dots,a_7\), scale \(r=(1-x)/x>0\), sum \(A=\sum_i a_i\) and inverse survival \(Q=1/\prod_i(1-a_i)\). Write \(d=(1+r)(Q-1)-A\), and use the loss \(G>0\) and nonroot weight \(H\) of the [true threshold tree](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md). The odds are \(\kappa=((1+r)Q+dH)/G\); the ratio is \(\kappa/(1+\kappa)\). Test against the fixed comparison
\[
 K=\frac{\tau}{1-\tau}=\frac{204903}{45097},
 \qquad D_K=(1+r)Q+dH-KG=G(\kappa-K).
\]
If any diagonal were below \(\tau\), [FAMILY-INTERIOR](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md) supplies an interior global minimizing diagonal. At that point, \(\kappa<K\), the actual odds are stationary, and strict activation gives \(d<\kappa r<Kr\). In particular, its comparison residual must be negative.

[DIAG_STATIONARY §10](https://github.com/Nara3544/bellam-three-cost-welfare/blob/5b0824724fc730a4d0c5541500675f57b5a1da03/unified-k/eight-lab/DIAG_STATIONARY.md#10-scalar-restrictions-using-the-tree-flow) and the [ordered-face floor and its six ordering dependencies](https://github.com/Nara3544/bellam-three-cost-welfare/blob/c7a5292a703db3f4d843e816961a1ff96c8fe70a/unified-k/eight-lab/ordered-face-a40/README.md) permit the following closed bounds:
\[
 177/512\le A\le403/512,\quad19/1000\le r\le15/64,\quad
 A/40\le a_1\le\cdots\le a_7\le3/10,\quad d\le Kr.
\]
Thus each hazard is at least \(177/20480\), and \(a_7\ge A/7\ge177/3584\). In the slices marked “candidate” below, use also
\[
 S_2=\sum_i a_i^2\le 11A^2/28,\quad
 S_2-A^2/7\le13/200,\quad
 r\ge3A^2/20,\quad
 a_6^2/37\le a_7-a_6\le3a_6^2,\quad
 \sum_{i=1}^{5}a_i\ge A/8.
\]
The first two follow from the [shape-moment gate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/48b802b8e8bb8541719f46c505505f022da672fd/unified-k/eight-lab/shape-moment/SHAPE_MOMENT_GATE.md), the scale bound from the [first stationary moment gate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/99154b2113b3379c800c044d0e3b4bf758f95819/unified-k/eight-lab/first-stationary-moment/FIRST_STATIONARY_MOMENT.md), and the separation from the [top stationary gap](https://github.com/Nara3544/bellam-three-cost-welfare/blob/15ee93b30b3fdd71c327c37f07a12fffdb94c728/unified-k/eight-lab/top-stationary-gap/TOP_STATIONARY_GAP.md); the prefix sum follows by adding five instances of \(a_i\ge A/40\). The closed bounds weaken strict conclusions and retain endpoints. These are necessary properties of the proposed global minimizer, not stationarity assumptions at the frozen odds \(K\).

## 2. Complete closed cover

Every endpoint below is exact. “Chamber” uses no additional moment/radial/gap conditions beyond the first display of bounds; “candidate” uses the extra necessary conditions.

| Branch | Closed \(a_7\) slice | Conditions | Geometry / activation | Scalar | First order | Taylor | Splits | Depth |
|---:|:---|:---|---:|---:|---:|---:|---:|---:|
| 0 | \([177/3584,87/1000]\) | chamber | 99 | 0 | 1 | 20,638 | 20,737 | 37 |
| 1 | \([21/200,17/100]\) | candidate | 109 | 0 | 1 | 27,562 | 27,671 | 29 |
| 2 | \([7/50,3/10]\) | chamber | 630 | 225 | 6 | 25,687 | 26,547 | 31 |
| 3 | \([1/10,21/200]\) | candidate | 5 | 0 | 0 | 11,139 | 11,143 | 26 |
| 4 | \([97/1000,1/10]\) | candidate | 3 | 0 | 0 | 13,515 | 13,517 | 28 |
| 5 | \([23/250,97/1000]\) | candidate | 6 | 0 | 0 | 50,808 | 50,813 | 39 |
| 6 | \([87/1000,9/100]\) | candidate | 12 | 0 | 0 | 122,360 | 122,371 | 45 |
| 7 | \([9/100,97/1000]\) | candidate | 11 | 0 | 0 | 146,063 | 146,073 | 48 |

The last row closes the entire remaining interval \(9/100<a_7<23/250\) and repeats part of branch 5. Following \(0,6,7,4,3,1,2\) covers \([177/3584,3/10]\): successive seams before branch 2 agree exactly; branches 1 and 2 overlap. On a retained point, every successful sign leaf gives \(D_K>0\), contradicting \(D_K=G(\kappa-K)<0\). Thus there is no diagonal below \(\tau\). The contradiction proves a non-strict lower bound, not a strict lower bound at all points.

The [exterior derivation](https://github.com/Nara3544/bellam-three-cost-welfare/blob/280469a3df51ec50063a798f957ab586408c3d57/unified-k/eight-lab/radial-exterior/RADIAL_EXTERIOR.md) justifies the common sign engine: directed dyadic enclosures at grid \(2^{-42}\), scalar tree-flow and inverse-survival bounds, and positively certified first-order or second-order Taylor bounds over the radial halfline using the one-switch residue envelope. The [prior seven-slice note](https://github.com/Nara3544/bellam-three-cost-welfare/blob/b6206ae402259ca6768c1578b52257a9861b9814/unified-k/eight-lab/radial-exterior-refinement/RADIAL_EXTERIOR_SEVEN_SLICES.md) gives the additional candidate contractions. The eighth branch adds only the closed interval endpoints to the [unchanged seven-slice engine](https://github.com/Nara3544/bellam-three-cost-welfare/blob/b6206ae402259ca6768c1578b52257a9861b9814/unified-k/eight-lab/radial-exterior-refinement/verify_radial_exterior_seven_slices.cpp) and increases the accepted branch number. Its output above was obtained under the same exact arithmetic and subdivision loop. For each branch both closed children of every split must be visited, and the sum of the four leaf counts must equal the split count plus one. An unresolved box, exhausted guard, or uncaught arithmetic failure cannot return success.

## 3. Reproduce

Use C++17 with a compiler supporting the GNU/Clang 128-bit integer types. All interval decisions in this checker use outward integer arithmetic; a suggested radial anchor is accepted only after directed verification.

~~~sh
g++ -std=c++17 -O3 verify_diagonal_final.cpp -o verify_diagonal_final
for branch in 0 1 2 3 4 5 6 7; do
    ./verify_diagonal_final "$branch" || exit $?
done
~~~

The larger central branches can be run separately. Compare the `PASS branch` statistics to the rows above. C++ source SHA-256: `3a2060d3e5b6ddad0e9bd277e5c483f0e1e9ad5ff4f85050d0f6aa2114f90378`.

## 4. How this combines with the unrestricted reduction

The [separate reduction](https://github.com/Nara3544/bellam-three-cost-welfare/blob/f5bf2fd4ac0f9996ac5191cd4284eb4963d4b139/unified-k/eight-lab/order-split-milestone/README.md) uses the same exact threshold and model. A hypothetical \(\gamma_8<\tau\) first has an adverse attaining seller at its **own** odds. Its pinned manifest excludes all positive-rank inactivity cases and then excludes a first strict high-profit drop in the fully active case. It therefore produces an equal-profit staircase below \(\tau\), contradicted by §§1–2 above. Neither arbitrary fixed-cap stationarity nor a classification of every extremizer is needed.

Separately, the [rational primal witness](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2eb60a66b872752597c88eed0e6121cc153bbf7a/unified-k/breaker/verify_witnesses_k8_9_10.py) gives a strict upper bound. Thus, using the pinned reduction hypotheses, the enclosure for the unrestricted guarantee is
\[
 \frac{204903}{250000}\ \le\ \gamma_8\ <\
 \frac{819612280863820576}{10^{18}}.
\]
The gap between these numbers is about \(0.0000280864\) percentage points. The numerical precision does not identify the exact guarantee.
