# Eliminating the first price from fixed-R stationarity

Use CHARGED_WEIGHT notation for an inactive attaining seller.
Regardless of the number of live ranks,

    4 h C(1+H) ≤ K E,    E=z−Q[hH+(c−h)W].

In fact multiply INACTIVE_BYPASS (2) by Q(1−c). Since
R=cQ₁/(1−c) and C₁=CQ₁/Q, the left side becomes cC(1+H).
Each bracket on the right is at most K(1−h/c), by Z≤R and
δ=KRh/c. Every parent counted in J is a nonroot with v>c.
Thus by CHARGED_WEIGHT's flow cancellation,

    c C(1+H) ≤ K(1−h/c) Q Σ_nonroot w(v−c)₊ ≤ K(1−h/c) E.

Put r=hC(1+H)/(KE). Then r≤(h/c)(1−h/c)≤1/4.
The two roots give

    2h/(1+√(1−4r)) ≤ c ≤ 2h/(1−√(1−4r)).

For interval use only the lower price bound, which is increasing
in h and r. A weaker upper E is z−QhH. This argument uses the
fixed-R equality, not merely the one-sided mass transfer.

## Uniform majority within the inactive block

In fact Q>53/100 for every live count. Use GEOMETRIC_WEIGHT
with the lower bound

    P ≥ (C/Q)[1+(1−Q)(h+(b−h)/L)/(b−μ)].

Indeed convexity gives L_{c_j}≤(c_j/b)(b−μ), and
β_j/c_j≥β_l/b. The displayed fraction decreases with b,
increases with μ and h. Here b=c_l, not c₁.

Run python3 -B verify_quad_mass.py (PASS 22519, PASS quadratic 741).
The box coordinates are log C, Q and b with ranges from
INACTIVE_MASS, LIVE_GAIN and the negation of the conclusion.
Use the same Taylor enclosures and D* as INACTIVE_MASS.
Starting with lower c=0, five passes use lower μ=(1−Q)c,
lower h from d≥exp(t)−1−t+tb+μ, lower P and H, and upper
K(z−QhH). These give a lower r. Reject r>1/4 or use the lower
root above for the next lower c. The square root is rounded
up to the next millionth using integer square root, then the
price down to millionths. The script's local c,v are endpoints
of b and first denotes the lower bound for c₁. No assumption
of a first weak record is required. The conclusion concerns
q/F, not the unconditional zero mass q.

## Four live ranks

Compile with clang++ -O3 -std=c++17 -ffp-contract=off
verify_quad.cpp -o /tmp/bquad and run /tmp/bquad.
PASS 1073411 covers 47/64≤Q≤3/4, hence Q>3/4 by DEEP_WEIGHT.
Use its interval conventions. The initial refinement uses the
weaker E and the second refinement uses the full E. Both use
the lower root with upward padded square root. A broader search
reached an unresolved box near p=.097656, Q=.836235,
b=.055664, Δ=.006285. No exclusion above 3/4 is claimed.
