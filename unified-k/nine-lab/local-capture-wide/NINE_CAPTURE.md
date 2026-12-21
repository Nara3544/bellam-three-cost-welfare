# Conditional nine-cost capture without a prior global lower bound

Let \(z=(a_1,\ldots,a_8,r)\) with \(r=(1-x)/x\), and let \(\kappa\) denote the true odds \(\tau/(1-\tau)\) of the equal-profit threshold-tree family. Write \(K_{\rm w}=44814591370690667/10^{16}\), the exact witness odds cap used in the nine-cost candidate-domain argument. This is a **localization theorem only**: every stationary \(z\) such that 
\[
 0<a_1\le\cdots\le a_8<1,\quad
 A=\sum_{i=1}^8 a_i\in[9/25,79/100],\quad
 0<\kappa\le K_{\rm w},\quad
 \|z-c\|_\infty\le1/32
\]
lies in the chart image of the unique [nine-cost rational local isolation box](https://github.com/Nara3544/bellam-three-cost-welfare/blob/b7b5afb47cb86fa9de8e0b3429dea624c6719ee7/unified-k/nine-lab/local-sharp/NINE_LOCAL.md). Here \(c\) is the vector of exact dyadic midpoint coordinates of the outward-rounded decimal references in the checker, not the claim that those decimals are the exact stationary root. In particular no prerequisite global lower bound such as \(\gamma_9\ge .817566\) is used. The required locations and odds cap are hypotheses; this result does not put global minimizing diagonals in the starting cube, or prove that an unrestricted seller is a diagonal.

## 1. Pointwise local odds bootstrap

Let \(C=(1+r)/q\), \(q=\prod(1-a_i)\), \(d=(1+r)(1/q-1)-A\), and let \(G>0,H\) be the [true threshold-tree sums](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md). Thus \(D_\eta=C+dH-\eta G=G(\kappa-\eta)\). In every retained physical rectangle \(B\), evaluate simultaneous degree-two Taylor models of \(C+dH\) and \(G\) on the centered normalized cube. The model consists of an outward constant, first and second coefficient intervals, and a scalar error for all terms of larger degree, using the exact same reciprocal and product error formulas as the [audited eight-cost engine](https://github.com/Nara3544/bellam-three-cost-welfare/blob/8ce0846331838da57aed263acbef9d1b96896f18/unified-k/eight-lab/diagonal-milestone/DIAGONAL_MILESTONE.md). Directed \(2^{-42}\) arithmetic preserves the enclosure. The nominal Taylor cube may be enlarged by one grid tick at an endpoint to accommodate odd width. All true points lie inside the modeled domain.

Try dyadic comparison odds \(\eta\) in a search between 4 and \(K_{\rm w}\). Any time the constant lower endpoint of its residual model minus the two coefficient norms and remainder is nonnegative, \(D_\eta\ge0\) pointwise over the current box, and hence \(\kappa\ge\eta\) since \(G>0\). If the first \(\eta=4\) test fails, the routine gives zero. A high comparison on which the enclosure is inadequate can shorten the **search** interval, not the mathematical candidate interval. Only the best directly certified lower endpoint is retained. Each step is sound for all actual points in the box, irrespective of stationarity, so this can rerun after each contraction without a circular proof of a lower bound. A certificate for a parent box also remains valid on either contracted child.

The code omits the adjacent zero-gain edge only for the literal zero state of a root-child call, retaining its survival update. The first root child has weight \(a_1/r\), hence its omitted \(dH\) contribution is restored as \(a_1[(Q-1)+(Q-1-A)/r]\) for \(Q=1/q\). This factorization is an exact identity, not a truncated gain model. Directed interval clipping of coarse gain values takes advantage of nonnegative physical gains, without clipping their derivatives.

## 2. Same actual odds after each stationary contraction

Freeze a candidate's **actual** value \(\kappa\) in the functional form \(D_\kappa\). At that candidate,
\[
 \nabla_zD_\kappa=G\nabla_z\kappa=0 .
\]
Take the fixed rational matrix \(Y\) in the source and the map \(T(z,\kappa)=z-Y\nabla_zD_\kappa(z)\), with the same \(r\) chart as the initial rectangle. The constants of \(Y\) are merely proposed conditioning coefficients; no numerical inverse or nonsingularity assumption is required in this map identity. All eligible stationary points satisfy \(T(z,\kappa)=z\). Given the rectangle together with the entire retained actual odds interval, enclose \(T_i\) by a signed degree-two Taylor directional derivative with seed row \(i\) of \(Y\). The subtraction \(z_i-(Y\nabla_zD_\kappa)_i\) occurs on the full Taylor representation before reducing it to an interval, preserving first-order cancellation. Intersecting this interval with the coordinate cell preserves the point; a disjoint intersection excludes it. Updating one coordinate and then the next is valid because the same point with the same actual odds remains in every retained cell and all odds enclosures. There is no use of a fixed-cap derivative as a stationary equation.

The independent coarse stationarity exclusion bounds each frozen partial derivative as an interval over the entire retained rectangle and odds range; it excludes only a strict common sign. Monotone rank bounds and the stated sum cap may reject or shrink a geometric cell. An unresolved or exceptional optional bound supplies no deduction. A retained rectangle is captured only if its actual chart interval \(x=1/(1+r)\), along with all eight hazards, is strictly within the nine-cost local box from the published strict Hessian enclosure. A proof that \(r\) is within its own coordinate cube alone is not mistaken for this last \(x\)-inclusion check.

The binary partition visits both closed children, and fails if it could not finish. Using the published local Hessian result then identifies every captured stationary point with the same algebraic point. The whole inference is conditional on the outer localization, which is not claimed here.

## Replay

~~~sh
g++ -std=c++17 -O3 verify_nine_capture.cpp -o verify_nine_capture
./verify_nine_capture
~~~

Expected `PASS radius 1/32 24,0,1889,1912,282,18`: 24 local captures, no pure geometric cuts, 1,889 other stationary exclusions, 1,912 binary splits, 282 improving intersection passes (not a leaf category), last split depth 18. This widens the [audited 1/45 capture](https://github.com/Nara3544/bellam-three-cost-welfare/blob/e21b85cffcb556ca0cd268d526f1bbc0256c4b81/unified-k/nine-lab/local-capture/NINE_CAPTURE.md) by changing only the input radius and deterministic count guard. Expected source SHA-256: `fd4347aea07bc10540bb0231437eee2df6e6508972465aed18e204b9d0fdbdd9`. Every decision is directed integer arithmetic. This proves the stated radius, not a claim about untested wider cubes.
