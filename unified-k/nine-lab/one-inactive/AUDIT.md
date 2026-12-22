# Independent source and proof bridge audit: one inactive rank at nine costs

Replayed the exact shared canonical `verify_k9_one_inactive.cpp` at SHA-256 `22c91afc4d3dc4e4ff6959313bda118b27505f5a331d2c88c813937bc59bbd5f`. GCC 14 x86_64 C++17 `-O3 -ffp-contract=off` with normal IEEE binary64 nearest/gradual mode, FLT_EVAL_METHOD=0 and executable bit-neighbor test. All eleven actual selector executions returned 0 and matched the expected counts. The same directory's rational parameter checker passed independently.

~~~text
PASS 0 71
PASS 1 269
PASS 2 1197
PASS 3 3423
PASS 4 7349
PASS 5 3085
PASS 6 1185
PASS 7 535
PASS 8 317
PASS 9 177
PASS 10 125
~~~

Total 17,733 completed outer binary-cover nodes. Exact midpoints must be strict interior, and the width, resource limit, exceptional arithmetic, or count mismatch cannot serve as a PASS. Source SHA was independently computed from immutable bytes before compile.

**Analytical new comparison.** The old inactive weak first record is retained with its actual adverse cutoffs. Write \(\kappa\) for actual attained odds; \(H_s\) for the nonroot weight after cutting off below-first-cost leaves, \(H\) for the full nonroot weight, \(G\) for the weighted suffix denominators, \(J\) for the contribution of the discarded first-leaf terms (before removal), and \(B,\delta,R,C,Q,u\) as in B3/RECORD_REINSERT. The original frozen high equality after telescoping is \(B+\delta H_s=\kappa G+J\) and, independently, \(B+\delta H=\kappa G+u y\) with \(y=\kappa e_J\). Preserve \(R,F_1,\) later hazards, and normalized scores' argument coordinates while decreasing the first hazard to zero. At the endpoint the old first positive price has zero mass. The same affine conjugation fixes the high value and carries all retained selected arguments \(v\ge c_1\) to \(v'\ge c'_1\), preserving gains, denominators and admissible misses as tested at those reserves. Feasible bids at or above the transformed reserve have exactly the same cumulative acceptance and common-scaled profits; least-acceptance ties remain valid. The zero-price bid is never needed at those strictly positive reserves. This remains true if more than one later bid ties the first profit at high value. The first retained root child lies exactly at \(c_1\) before this map since \(\theta_2=c_1\) under any later tied first maximum and the positive prefix envelope is strictly increasing through \(c_1\). One does not assume \(Y_2=Y_1\).

The endpoint mean and target fall by the same \(D=RCu/Q\) and only eight positive-mass price levels counting zero remain. Choose a **verified lower** bound \(K_s=22718/5000\) on their unrestricted guarantee odds, not a diagonal-only or numeric point bound. The [eight-cost unrestricted proof](https://github.com/Nara3544/bellam-three-cost-welfare/blob/07dfff33cedae2c7893bcd7bcdc71130f3a2665b/unified-k/eight-lab/order-split-witness-cap/README.md), even its coarser floor \(204903/250000\), proves this choice. At \(K_s\), the endpoint canonical high score is \(\le1\). The frozen suffix is still a lower expression on the high score, even if some frozen intermediate raw terms became negative: taking any feasible argument or discarding a child is dominated recursively by the nonnegative canonical envelope. Thus \(B-D+(\delta-D)H_s\ge K_s G\). Subtracting at the original point shows
\[
    J\ge(K_s-\kappa)G+D(1+H_s).
\]
Both terms on this lower side are nonnegative. At the verified witness cap \(T=448146/100000>\kappa\), \(K_s-T>0\), and the source uses the lower \(G\ge\max(0,[B+\delta H-u y]/T)\). This substitution is safe for a positive true \(G\), including any outward interval crossing zero. The new tested lower is exactly \((K_s-T)G_{\rm lo}+u A Q(1+H_s)\) with \(A=RC/Q^2\). The inherited Jensen upper \(J\le u y(1-\beta/w_0)\) tests the same old \(J\). The lower \(y\) feedback divides only by a strictly positive upper \(u(1-\beta/w_0)\) and uses a nonnegative genuine lower threshold; if a signed interval corner were negative, it could only fail to strengthen an already nonnegative lower parameter. This does not transfer stationarity to a fixed larger odds, drop the positive cutoff leaf branch, or use a physical first-order equality at the collapsed mass boundary.

**Inherited inputs.** At most one inactive exactly, B3/LIVE_BLOCK and INACTIVE_TRANSFER force the weak first record and positive \(n(c_1)\); B3/STRICT_RECORD excludes strictly larger first profit under the broader published \(91/20\) cap, leaving the shared equality considered. The old WEIGHTED_PENALTY count \(6\) is not used outside its scope: the current source runs all eleven \(t\) windows and uses \(N=7\) in AM–GM hazard cap, Cauchy and finite rectangle factors, third-order symmetric coefficient \(5/49\), nested gain coefficient \(92125/571056\), and weighted completed-square bonus. The exact old argument scalar conditions and their analytic assumptions are inherited, not independently verified end-to-end here. The source direction checks on the prior port were reviewed again; final patch beyond the new p=0 lower term and y feedback changes only descriptive lines and fail-closed guards.

**Scope.** Excludes exactly one inactive positive rank at an attained adverse nine-cost seller. Does not treat two inactive costs (six live), identify exact unrestricted nine-cost odds, certify fully active reduction for all counts, or determine any public timing.
