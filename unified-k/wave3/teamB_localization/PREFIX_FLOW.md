# Prefix subtree charge for an arbitrary inactive block

Use THREE_LIVE and CHARGED_WEIGHT units, with n live ranks.
The following two improvements do not assume a first weak record.

## Symmetric gain

Take a=n(1−exp(−t/n)), A=1−b, Δ=Aa−z, R=Qb/A.
With c_n,D_n from FINITE_GAIN and n≥3,

    G ≤ z + aΔ/(R+a) + A c_n D_n a³/(R c_n+D_n a).

Indeed in THREE_GAIN each live root child contributes excess
bounded by A times its hazard times [p(1−y)+J]/(R+p)
where y is normalized by A. The actual denominator parameter
(b−μ)/A is ≥R. The sum of the first terms uses p≤a and
Σ hazard·(1−y)≤Δ/A. For the others apply FINITE_GAIN
to the live hazards, whose sum is at most a. For n=4 the
final term is 4Aa³/(64R+39a).

## Recovering the deficit from prefix descendants

Let h₀≤h, c₀≤c with c the first cost. Define
B=b−μ, U=(C+dW−K G⁺)₊ for any upper bound G⁺. Then
in the first-price tests of QUADRATIC one may use

    E₀ = z−Q[h₀H+(c₀−h₀)₊W]−ηU/K,
    η = min(1,Q(c₀−h₀)₊/(B−Qh₀)).

Indeed live parents send at least U in weighted score through
prefix edges by summing their equations. All descendants reached
through such an edge remain prefix nodes since their values are
at most b. Unfolding the frozen equations over these disjoint
subtrees gives exactly Σ w K(L_v−Qh) for that outgoing score,
where L_v=E(v)/F. All summands are nonnegative. For v<c,
L_v=Qv, and for v≥c, L_v≤B. In both cases

    Q(min(v,c)−h₀) ≥ η(L_v−Qh).

The denominator B−Qh₀ is positive since B≥Qb and b>h.
Sum this inequality over prefix nodes, use v≥c on live nodes
and QΣ wv≤z. This gives QΣ w(v−c)₊≤E₀ as required.
Only U from live parents is used here. Including the score
of internal prefix edges again would double count descendants.

## A first-level bound for arbitrary live count

Divide B, z, z_i and each live y_i by A. The denominator
upper bound of INACTIVE_MASS becomes B/A plus preceding
normalized gains plus 1−y_i/A. Apply WEIGHTED_PENALTY
without its tie correction to these rectangles. In F units
choose s²≥2AΔ with 0≤s≤z and set M=B+s. Then

    I = s/M + log((B+z)/M),
    W₀ ≥ I + s³/[3M²(A+M)] + [I+s²/(2M(A+M))]²/(2n).

Indeed the normalized shift is s/A and the normalized hazard
deficit is at most Δ/A. Only the first level is counted.
This also holds with an upper bound on B since enlarging each
denominator preserves a lower bound. The implementation uses
upper B, upper s from the square root, lower z, and the first
four positive terms of twice atanh for the log. The existing
DEEP_WEIGHT refinement charges deeper nodes separately.

## Four live ranks

The three checkers inherit the p,b,Δ ranges and interval
conventions of QUADRATIC. Use κ=568/125 by the eight-cost
witness and decreasing benchmark. The gain checker adds the
symmetric bound, the flow checker adds the prefix charge and
the weight checker also adds the first-level bound above.
Compile each using the flags on its first line.

The combined verifier verify_four_weight.cpp returned PASS 8095643
on 3/4≤Q≤27/32. Together with QUADRATIC this forces Q>27/32
for exactly four live ranks under the inherited hypotheses.
The first two checkers are optional experiments, unnecessary
for this conclusion. An extension to 55/64 hit the width guard
near (p,Q,b,Δ)=(.102014,.859374,.068620,.023375).

## Verification details after review

By LIVE_BLOCK, L_v=E(v)/F is a sum of positive parts. Only the
zero cost contributes for v<c. Prefix descendants satisfy v≤b,
so monotonicity gives L_v≤E(b)/F=b−μ. The rounded shift is
an admissible choice satisfying s²≥2AΔ and s≤z when the test
runs. No monotonicity in the shift is needed.

The lower bands use PREFIX_SPREAD, GEOMETRIC_WEIGHT,
CHARGED_WEIGHT, DEEP_WEIGHT and QUADRATIC in succession.
The optional gain and flow runs hit the width guard near
Q=.812499 and Q=.828124 respectively. Only the combined
weight run is used for the interval above 3/4.
