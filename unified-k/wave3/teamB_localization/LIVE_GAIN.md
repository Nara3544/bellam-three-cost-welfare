# Bounding the last inactive cost by subtree flow

Under BYPASS_PRICE's hypotheses, b=c_l<31/100. Use LIVE_BLOCK
and INACTIVE_MASS notation. Put A=1−b and B=b−μ≥Qb>0.

For a live root edge i let x_i=F y_i/F_{i−1}. Then 0<x_i≤A
by high contact at l. Its selected child is at most 1−x_i:
missing i at a reserve requires matching the profit F y_i
with acceptance at most F_{i−1}. All descendants obey the
same upper bound since values decrease.

Within that subtree sum w(v−μ) over nodes v>b. This sum is
at most z_i by the cancellation in BLOCK_TRANSFER: an incoming
edge to such a node cannot be a prefix edge, and every parent
except the high root is itself included. Since (v−b)/(v−μ)
increases there, summing over subtrees gives

    Σ_nonroot w(v−b)₊ ≤ Σ z_i (A−x_i)/(A+B−x_i).

The ratio is concave decreasing on [0,A]. Also Σ z_i/x_i
= Σ a_i F_{i−1}/F ≤ C−1. Cauchy and Jensen therefore bound
the right side by z(A−s)/(A+B−s), s=z/(C−1)≤A.
Maximizing over s gives the bound

    U=(C−1)(√(A+B)−√B)²

by AM-GM on A+B−s and B(A+B)/(A+B−s).

At a selected maximizer v≤b of n(b), child scores are at most
n(b). Hence Qv n(b)≤K E(v)/F−d. Since v>h and all positive
costs exceed h, E(v)/F≤v−(1−Q)h. Thus Q n(b)≤K(1−h/b).
Apply BLOCK_TRANSFER (1) with j=l to obtain

    [h+(b−h)/L] C(1+H) ≤ K(1−h/b) U.

## Exact verification

Run python3 -B verify_live_gain.py (PASS 22519 and PASS gain 329).
The coordinates are t,Q,b assuming b≥31/100, using LIVE_BLOCK
and BLOCK_TRANSFER for their ranges. In code q denotes lower Q.
Use z≤t(1−b), μ≥(1−Q)h, d=KQh=C−1−z+μ and
1−b≥Q(1−h) to initialize lower h. Also h<c₁<1/5.
Six finite refinement steps update lower h and H via d and
INACTIVE_MASS (2). Its (1) gives E=z−QhH>0 and
hC(1+H)/(KE)≤1−h/c₁, hence the lower bound first on c₁.
Use BYPASS_PRICE's bracket weakened to 1+min(1,Q/(1−Q))
and its right side enlarged to Kz. Round the new lower μ
down to millionths. No convergence is needed.

U increases with A and decreases with B by rationalizing the
difference of roots. Substitute upper A and lower Qb, then
round the subtracted square root down by integer square root.
All comparisons use rational endpoints with K enlarged to
91/20 in upper bounds and unresolved boxes abort.
