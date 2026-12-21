# Complete inner exterior screening over two lower-five prefix boxes

**Scope and main outcome.** A hypothetical global minimizing eight-cost equal-profit diagonal with welfare below \(204903/250000\) cannot have its first five hazards in either of the two closed sup-norm boxes of radius \(1/20000\) from [THREE_INNER_PROJECTION.md](THREE_INNER_PROJECTION.md). The conclusion covers **all** of the remaining highest-two hazards and scales present at such a hypothetical minimum. There is no assertion about other five-hazard prefixes, unrestricted seller shapes, or a universal eight-cost lower bound.

This proof uses stationarity of the **actual odds** \(\mathcal K=(C+dH)/G\). It does not assume that a minimizer of these odds is a stationary point of the residual evaluated at the higher milestone odds.

## 1. Necessary candidate domain and coordinates

For a minimizing diagonal with welfare below the milestone, [interior attainment, strict activation and scalar localization](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/DIAG_STATIONARY.md#10-scalar-restrictions-using-the-tree-flow), together with the [penultimate-pair comparison](https://github.com/Nara3544/bellam-three-cost-welfare/blob/66a8ed4f459d4b25600439394b096fbd1fba0624/unified-k/eight-lab/tail-pairs/PENULTIMATE_PAIR_ORDER.md) and the [last-pair comparison](https://github.com/Nara3544/bellam-three-cost-welfare/blob/66a8ed4f459d4b25600439394b096fbd1fba0624/unified-k/eight-lab/tail-pairs/LAST_PAIR_ORDER.md), give the necessary conditions below. In fact the checker only needs that final ordering, not that the full seven-hazard profile is sorted:
\[
0<a_i<3/10\ (1\le i\le7),\quad a_5\le a_6\le a_7,\quad
19/1000<r\le15/64,\quad
177/512\le A=\sum_{j=1}^7a_j\le403/512,\quad
d<(204903/45097)r.
\]
Use their closed versions for interval coverage. Neither the A/40 nor any other near-face bound is needed here because the outer boxes fix all five earlier positive hazards well inside the cube. Use inner coordinates \(u=a_6\), \(b=a_6+(1-a_6)a_7\), \(r\), recovering \(v=a_7=(b-u)/(1-u)\). The coordinate change is a local diffeomorphism at genuine profiles since \(\partial b/\partial a_7=1-u>0\). A global unconstrained interior odds minimum therefore has all three partial derivatives in these inner coordinates zero, also when some synthetic interval-box boundary passes through it. It is not assumed to be a stationary point of the restriction to any of the auxiliary feasible sections.

The two outer boxes are exactly the first-five center vectors specified in [THREE_INNER_PROJECTION.md](THREE_INNER_PROJECTION.md), with the same small radius \(1/20000\). The released artifact does not fix \(a_6\), \(a_7\), or \(r\) near the inner anchor initially. For each outer box let \(a_5^-\) be its directed lower bound on the fifth hazard. An enclosing inner Cartesian box is
\[
 u\in[a_5^-,3/10],\quad b\in[a_5^-,51/100],\quad r\in[19/1000,15/64].
\]
Indeed \(b\ge v\ge u\ge a_5\) and \(b=1-(1-u)(1-v)\le51/100\). All denominators \(1-u,1-b\) are strictly positive here. Applying direct interval reconstruction of \(v\) might enclose unphysical values; one either certifies valid bounds at all genuine points despite this extension or subdivides on a nonpositive denominator. No artificial \(v\) is interpreted as a genuine seller.

## 2. Value and stationarity exclusion

Set \(K_*=204903/45097\). The verifier evaluates
\[
g(u,b,r)=\frac{C+dH}{G}-K_*=\mathcal K-K_*.
\]
It obtains the \(G,H\) and independent-variable derivatives via the branch coefficient recurrence in [THREE_INNER_PROJECTION.md §2](THREE_INNER_PROJECTION.md#2-derivative-computation). The use of \(q=(1-b)\prod_{j\le5}(1-a_j)\) is exact. Every certified derivative is of \(g\) itself using the quotient rule, so equals the corresponding derivative of the actual odds regardless of the size of \(g\). In particular no error term from \((C+dH-K_*G)'=\mathcal K'G+(\mathcal K-K_*)G'\) is omitted.

For each entire outer prefix box, start from the stated enclosing inner rectangle and subdivide only in the three inner coordinates, leaving all first-five ranges fixed. Stop at a leaf only if one of these exact conditions holds:

1. The closed interval bounds rule out the candidate constraints above (for example \(a_5\le u\le v\), positivity and upper cap on \(v\), upper/lower \(A\), or activation). Leaving some other impossible points in a leaf can only make it harder to certify.
2. The inner box is contained in the local cube of [THREE_INNER_PROJECTION.md](THREE_INNER_PROJECTION.md), whose positive normalized residual at this prefix radius already proves \(g>0\). The inclusion uses **inward-rounded** endpoints of the inner cube and exactly the same outward-enclosing small prefix boxes as the local checker.
3. The interval lower endpoint of \(g\) is strictly positive, i.e. odds themselves exceed the milestone.
4. At least one of the three interval gradient components is strictly positive or strictly negative throughout the inner box and the outer box. This contradicts interior stationarity of the actual odds, not of a different objective.

All other boxes are bisected into two overlapping closed halves that cover the parent. No geometric gaps are discarded. Outward dyadic interval arithmetic ensures all value, activation, and derivative signs. Reciprocal domains or overflow that cannot be validated force subdivision (or fail closed), not acceptance. No feasible point is silently dropped if a witness interval is inconclusive. Thus every possible candidate in either lower-five prefix box is excluded, as claimed.

## 3. Replay and exact scope

First replay the two local cube bounds in `verify_three_inner_convexity.cpp`, then compile and run this checker, for example:
\[
\texttt{g++ -std=c++17 -O3 verify\_three\_inner\_exterior.cpp -o verify\_three\_inner\_exterior}
\]
and execute `./verify_three_inner_exterior`. Counts, in the order (impossible, local, positive odds, nonstationary own odds, splits, maximum depth), are:
\[
\begin{array}{c|rrrrrr}
\text{CENTER}&324&42&15&1105&1485&21\\
\text{MIXED}&328&36&7&1140&1510&21.
\end{array}
\]
Inputs and proof decisions are exact signed integers; approximate endpoints appear only when pruned coverage fails. The exterior uses genuine stationarity and therefore is not a **value bound for every diagonal at every exterior point**, even in these boxes. What it gives is a complete exclusion of the stated *global minimizing diagonal* candidates at the fixed below-milestone target. In particular it does not establish exact five-outer-coordinate coverage or close the sharp eight-cost problem.