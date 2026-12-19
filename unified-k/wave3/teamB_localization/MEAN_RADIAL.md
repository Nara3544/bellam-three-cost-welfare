# Eliminating the conditional inactive mean in the radial bound

Assume GEOMETRIC_WEIGHT with any live count, b=c_l and l>0.
Put m=μ/(1−Q), x=μ/b, d₀=C−1−z, a=d₀(1−Q)/b and L=111/20.
Then 0<x<1 and d₀>0 by z≤t(1−b), t=log C>0. We have

    P ≥ (C/Q)[1+(1−Q)(1+2a+2√(a(1+a)))/(QL)].

Indeed at each inactive rank j,
E(c_j)/F ≤ c_j(b−μ)/b by convexity. Use the exact transfer
coefficient β_j=(c_j+Kh)/(K+1), with K the actual odds.
The transfer proof works with K+1 because the radial residual
is bounded by that value. Jensen on 1/c_j therefore gives

    Σ (f_j/F) β_j/L_{c_j}
       ≥ (1−Q)(1+Kh/m)/[(K+1)(1−x)]
       ≥ (1−Q)(1+a/x)/[QL(1−x)].

The last step uses KQh=d₀+μ and K+1≤L. The ratio
(1+a/x)/(1−x) equals (1+a)/(1−x)+a/x, bounded below by
(√(1+a)+√a)² by Cauchy. The same bound on the sum applies
when converting weighted prefix scores into weights using n(b).
This does not require equal prefix masses or ordered profits.

In verify_mean_radial.py start from SEPARATION. For a lower
bound on a use exp(t_lower)−1−t_lower+t_lower b_lower
with the exponential rounded down, lower 1−Q and upper b.
Round the square root down to millionths. Take the maximum
with the earlier lower P. As in SEPARATION the C/Q term
cancels symbolically for charge, so only the increment is used.

## Two additional bounds valid without rank counts

In CONTACT_MEAN keep the divisor P_i in the bound on c_i−c₁.
The function [p−1+u]₊/p is increasing on [Q,1]. The exact
right rectangle sum therefore gives

    μ−(1−Q)c₁ ≥ ȳ ∫₀ᵘ (u−s)/(1−s) ds ≥ ȳ(u²/2+u³/6).

Here u≤1−Q and the last inequality uses 1/(1−s)≥1+s.
The lower u in the code uses upper Q and loss, lower ȳ.
For W use PREFIX_FLOW's first-level lower bound with the
nonnegative finite-count term omitted. In its notation
Δ≤(1−b)t−z. With Z≤z and z_upper=(1−b_lower)t_upper
choose s just above √(2(1−b_lower)(z_upper−Z)), rounded
up to millionths. Apply only if s<Z. This is an admissible
shift for the true distribution. Use M_upper=b_upper−μ_lower+s
and lower log(1+(Z−s)/M_upper) by the first three terms
of twice atanh. The cubic correction uses upper A and M.
All tests use exact fractions, including the grid rounding.

Run python3 -B verify_mean_radial.py. PASS 22519 then PASS mean
1111 excludes 117/200≤Q≤59/100. Together with SEPARATION this
forces Q>59/100 at any inactive attaining seller with k≥8.

## An independent prefix weight bound

Write X=H−W. By BLOCK_TRANSFER and THREE_LIVE's score cap,

    X/(1+H) ≥ (C/Q) Σ (f_j/F) β_j / [L_{c_j} n(c_j)],
    L_{c_j} n(c_j) ≤ K(1−x)[(1−x)c_j−Qh]/Q.

Indeed all children counted by the transfer are distinct prefix
occurrences. The cap follows by L_{c_j}≤(1−x)c_j and
Q n(c_j)≤K(L_{c_j}−Qh)/c_j. The upper denominators are
positive. The ratio (s+Kh)/[(1−x)s−Qh] is convex there
(constant plus a positive multiple of a reciprocal).
Jensen at s=m and KQh=d₀+μ now give

    X/(1+H) ≥ C(1−Q)/(QL) · (1+a/x)/(1−x)
                · 1/[K(1−x)−(1−Q)−a/x].

For κ=91/20 the last denominator is at most
κ−(1−Q)−2√(κa) by first increasing K to κ and then
using AM-GM. Use the same lower a as above. This supplies
an additional charge in verify_mean_weight.py, taken in
maximum with the score-based charge, never added to it.

Run python3 -B verify_mean_weight.py. PASS 22519 followed by
PASS weight 10461 covers 59/100≤Q≤119/200. Thus every inactive
attaining seller for k≥8 has Q>119/200. The wider exploratory
run over [117/200,3/5] stopped unresolved near t=.268,
Q=.600, b=.0775, so it provides no exclusion at 3/5.
