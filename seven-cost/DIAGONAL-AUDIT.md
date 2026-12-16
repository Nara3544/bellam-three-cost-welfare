# Seven costs: independent audit of the equal-profit family minimum

**Scope.** This audits the rational family, not the reduction from arbitrary seven-cost sellers. Its minimum gives an **upper bound** for the unrestricted welfare guarantee. In particular, the work here does not prove the separate ordered-branch exclusion or uniqueness for arbitrary adverse pairs.

## Objective and independent value check

For the equally profitable positive seller nodes define \(P_i=\prod_{j\le i}(1-a_j)\), \(q=P_6\); the CDF through cost \(c_i=1-P_i x\) is \(G_i=q/P_i\), with cost zero and \(G_0=q\) at index zero. Thus \(f_i=G_i-G_{i-1}=G_i a_i\) for \(i>0\). The gain on a parent to child edge is \(f_i(v-c_i)>0\); its crossing bid is \(c_i-f_i(v-c_i)/G_{i-1}\). For any reserve the missed gain below the crossing or the equal weighted shutdown loss at the child from the crossing onward is counted. Each child's shutdown corresponds to only one incoming edge, while a parent that shuts down does not separately incur outgoing missed gains. At reserve zero only the missed gains are incurred. This proves the loss formula for the instance-optimal adverse-tie ratio.

For a row \(j\) with buyer value \(1-P_{j-1}x(1-z)\), the normalized missed gain at an earlier node \(i<j\) is \(a_i x(1-r)\) with \(r=(1-z)\prod_{i<u<j}(1-a_u)\); the child has row \(i\) offset \(a_i r\). This proves the normalized script's recurrence, extending to the root by \(z=1,j=7\). Root children at positive cost index \(i\ge2\) equal \(c_{i-1}\), so their adjacent zero-gain edge is identically zero, including every derivative. All genuine children have positive gains denominators in the open cube.

The auxiliary [physical checker](audit_physical.py) uses the costs, mass increments and direct gain sums instead, traversing only the 33 positive-weight nodes. Eight rational sample comparisons to the normalized scalar evaluator passed. The checker's independent \(2^{-250}\)-grid jet arithmetic computes the first and second derivatives of a quotient via the product identity (no differentiation of interval endpoints). It reproduces the strict 50-place bounds and the gradient test. It uses the main checker only for its rational probe and the optional scalar regression checks.

## Localization and arithmetic audit

1. The forced recursion has state \(L_0=M/q>0\), \(L_i=(1-a_i)L_{i-1}+a_i K D_{i+1}>0\) on the diagonal. Thus the forced low score is increasing even when negative. Replacing each child crossing by its cost majorizes the raw unclipped recursion by induction. The two polynomial builders agree: their stored state is \(tqL_i\) and the additional numerator in row \(i+1\) is \(tq L_{i-1} a_i\sum_{j>i}W_j\). The coarse conversion checks row sums and products of binomial divisors before contraction; the fine conversion uses Python integers until rounding. Both generate 483,840 lower controls.
2. Independently recomputing the gain ratios gives \(g+t=W_j\) for each child in the fine recursion. The forced endpoint coefficient minus the raw coefficient equals the current child error plus \(L_{j-1}g/[(D_j+t)D_{j+1}]\). Clearing the positive prefix products gives precisely the nonnegative correction in [the theorem](DIAGONAL.md). The auxiliary [tensor checker](audit_tensor.py) compares the physical forced recursion, the raw tree, and the explicit correction at three rational profiles per stage. Contracting each full integer tensor there gives a shortfall in \([0,1)\) scaled units, as required by downward rounding. These point tests are additional cross-checks, not a substitute for the subdivision proof.
3. For a point of a fine box integrate the correction gradient from its midpoint. Each resulting coefficient is in the corresponding interval derivative bound. Holding this vector fixed for that particular point, the affine correction's Bernstein coefficients are its values at the normalized knots. Testing the minimum possible contribution at each knot is sufficient even though the chosen affine function may vary with the point.
4. In both C++ programs every signed midpoint sum fits and arithmetic right shifts floor it. The coarse node buffers reserve more entries than the recursion depth limit; the best trial is retained by swaps and only whole inner boxes are deferred. The fine interval endpoints stay within \(450\cdot2^{54}\); products and division numerators fit in signed 128 bits. Division selects endpoints by numerator sign and adjusts truncation outward. Each converted affine offset is bounded by \(2^{55}\), so even a worst-case eight-term sum plus a \(2^{60}\) control fits int64. All split endpoints are exact grid points, and failure to split aborts rather than certifies.

## Compactness and uniqueness

The coarse physical grid's outward endpoint discrepancy is below \(2^{-32}\), covered by the fine radius expansion of \(100/10^8\). At the rounded center the actual rational family odds are strictly below \(K_0=46257295580142/10^{13}<462573/100000\). Replacing \(s\) with \(1-x\) puts the entire fine sublevel box strictly inside the Hessian box, with minimum face distance \(2967/10240000000\). Compactness and this strict witness force attainment in its interior, without any assumption about limits at singular cube faces.

The main Hessian congruence gives row-margin floor \(328660517832/10^6\) and squared Frobenius norm \(6723171\). Independently the physical checker splits the one-tick enlarged box once in \(a_1\) and performs interval Schur elimination directly on \(H-I/24\) in order \(a_6,a_5,\ldots,a_1,x\). On **both** halves the lower pivot bounds times 1,000 rounded down are \(1180,828,748,741,846,1152,193\). Thus \(H>I/24\) throughout. Strong convexity gives a unique minimizer, within \(10^{-53}\) of the probe by \(24\|\nabla F\|<10^{-53}\). Completing the square lower-bounds the minimum by \(F(c)-12\|\nabla F(c)\|^2\). This and the direct upper test at \(c\) give the **strict** consecutive integer bounds
~~~
82224527686805553773532258562829601032781477292846
82224527686805553773532258562829601032781477292847
~~~
after division by \(10^{50}\).

## Replay

Run the main checkers with assertions enabled. To run the two auxiliary checks, save the two native-endian integer streams and invoke:
~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B verify_diagonal_localization.py > coarse.dat
OPENBLAS_NUM_THREADS=1 python3 -B verify_mvt.py > fine.dat
python3 -B audit_tensor.py
python3 -B audit_physical.py
~~~

Independent replay with GCC 14.2, Python 3.12.16, NumPy 2.3.5, assertions enabled, C++20 -O3 -march=native, and each process capped below 1 GiB of virtual address space:
~~~
PASS coarse sign 3537 inner 322 depth 52 internal calls 3858
PASS 250341 depth 96 inner 128 sgn 1736 cr 5951 af 117356
~~~
Both main generators, both C++ consumers and the main Hessian and two auxiliary scripts exited successfully. On little-endian x86-64 the coarse/fine streams each contained 3,870,720 bytes; their respective SHA-256 digests were
~~~
0e442c20655857903ae951afd4db4cd2828c132e794cd1aa97ab0a0eb3033e6a
81a8c2281b1529caee1346f97ffccccfba562a15774d5cdfd7f3177b2dde634f
~~~
This verifies the claimed family result by computer-assisted proof, not external peer review or a Lean formalization.
