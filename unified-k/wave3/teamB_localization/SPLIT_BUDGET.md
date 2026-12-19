# Distinct parent pools for prefix ranks

Use PREFIX_BUDGET and let x=X/H. A prefix child cannot have
a positive gain to rank l, since its value is at most c_l.
Thus the total available parent weight for all prefix edges is
at most (l−1)H+W=(l−x)H. Using this padding in PARENT_FLOW
gives D*/X≤B(1−x/l). For l=1 use X<H, since W>0.

For l=2, write X_i for the incoming weight at rank i. Each
child denominator is at most B_i−g_i by the missed-price
argument of PARENT_FLOW, with B₁=Qc and B₂=B. The parent
pools have weight at most H and W respectively. For a pool
of weight P and child weight T the total gain is at most
B_i PT/(P+T) by the same convexity argument. For any λ≥0,

    B_i PT/(P+T) ≤ λT + P(√B_i−√λ)₊².

Maximize over T/P≥0, treating a zero pool separately. Summing
and dividing by X gives

    D*/X ≤ λ + [(√B₁−√λ)₊²+(1−x)(√B₂−√λ)₊²]/x.

The right side decreases with x. Use α from PREFIX_BUDGET as
a lower bound, skipping this test at α=0. In code λ=t² B_upper,
t=1/(1+scale·α). Use upper B₁ from Q times the upper cost in
SEPARATION capped by B_upper. For B₂ use B_upper directly.
The code rounds square roots outward. Both pool estimates bound
the same quantity, so take the minimum before subtracting Qh.

For any positive upper bound V on D*/X−Qh, and upper H₊ on H,
one has x≥U_lower/(κ H₊ V). The share checker first iterates
this four times using the combined pool, then once using both.
Each substitution uses the previous certified lower x. No
fixed-point assumption is required. The lower x is also used
in H≥W/(1−x) and the SEPARATION variance bound.

## Reproduction

Use the first-line compiler flags in verify_five_split.cpp and
verify_five_share.cpp. The former returns PASS 16952509 and
the latter PASS 4495673, independently covering 51/64≤Q≤13/16.
Together with PREFIX_BUDGET, this forces Q>13/16 for a k=8
inactive attaining seller. The general combined-pool estimate
above does not require k=8.
