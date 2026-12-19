# Full activation from 87001 costs

Retain SHORT_STARTUP §§1–2, including the odds tolerance
δ=0.00012. In §3 use n=87000 cells with actual width h.
Write w₀=.134<w for the lower bound on the switch.
The compensated welfare increase per buyer is at most
.473 h D_v at every reserve.

For a low buyer v≤1 the old bound on all draws outside new
trades still applies. Convexity on [w₀,1] and flatness up to
w₀ give F(min(1,v+h))−p ≤ (1−p)(v+h−w₀)₊/(1−w₀).
New trades require w≤R<v. Since (v−R)/(H−R)² decreases in
R, the new-trade bound in SHORT_STARTUP is at most

    h (v−w₀)₊ (H−1)/[(H−w₀)²(1−h/(H−1))]
    ≤ .286 h (v−w₀)₊.

After division by h the combined upper bound is

    .22 [.2+.801504 (v+h−w₀)₊/(1−w₀)] + .286 (v−w₀)₊.

Up to w₀ this is at most its value at w₀, below .473 w₀
and hence below .473 D_v since D_v>.28. From w₀ to 1 it
is affine and below .473 v at both endpoints.

For the high buyer v=H, if there are no new trades the
pointwise increase is at most h, even on a lost trade.
Otherwise w≤R<1. Let s be the first grid point at or above R.
The rounded bid accepts at most F(s) by EFFECTIVE_STARTUP §4.
Since no intermediate acceptance is possible, it accepts exactly
F(s). All draws through R still trade and contribute zero.
On (R,s] the increase integrated over those draws is at most

    (H−R)(F(s)−F(R)) = (s−R)F(s).

On the remaining draws it is at most h(1−F(s)). The sum is
at most h<.473 h H, and the benchmark can only increase.

Integrating and taking the supremum over reserves now gives
γ_{87001}≤Γ+.473 h by the same coupling as SHORT_STARTUP.
With e=.473·.866/87000 and g=.801504 we have
e<.00012(1−g)(1−g−e), giving the required odds tolerance
also for larger support budgets. Run python3 -B verify_grid.py
for all new scalar comparisons (PASS grid 87000). The startup
integral checks and length test are unchanged.
