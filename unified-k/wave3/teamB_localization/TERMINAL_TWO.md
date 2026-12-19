# No strict drop into a tied final pair under full activation

In TERMINAL_GLOBAL's setting assume full high activation and
Y_{m−2}>Y_{m−1}=Y_m=x. We derive a contradiction even if earlier
ranks include bypasses. This does not address Y_{m−2}<x.

Write j=m−1, a=aⱼ, b=a_m, Q=P_{j−1}, t=Σ_{0<i<j} zᵢ,
Z=t+(a+b)x, C=1/(qx), D=1−x+t, E=D+ax.
Then Q≥(1−t/x)₊ by the preceding high contact, and
1/q≥exp(t)/[(1−a)(1−b)]. The two high cutoffs are
U=1−Qx>c_{j−1} and V=cⱼ=1−Q(1−a)x. Their scaled envelope
scores n,N satisfy n≤N≤K+1. The normalized gain denominators
are D,E respectively. By the root rectangle argument,

    H≥log(1+t/(1−x))+ax/D+bx/E,
    1/q ≤ (t+ax)n + bx N ≤ Z N.

Full activation implies 1/q−1−Z<K(1−x) since the first cutoff
is at most 1−x and below c₁. As before Z<4.

Freeze the canonical certificate as in TERMINAL_GLOBAL. There
are no low nodes strictly above cⱼ, so every positive-gain low
edge has rank <j. At the two high children use normalized slope
upper bounds

    p₁=x(K−Qn)₊/D,    p₂=x(K−QN)₊/E.

These bound xQ times the derivative in the selected low value
when moving it down from its cutoff. Indeed the bids strictly
below either cutoff have cumulative mass F_{j−1}, including
at V approached from the left. Use the frozen derivative formula
of TERMINAL_GLOBAL. If the chosen value is strictly below its
cutoff, keep it fixed (zero slope). When a cutoff moves down
the earlier child arguments remain feasible by monotonicity of
missed sets. No earlier high cutoff moves in any variation below:
at any reserve allowing a bid below c_{j−1}, the preceding
contact strictly beats the two top bids. All lower arguments
stay below the moving cⱼ or follow it exactly.

Varying b in both directions gives N=1+(1+H)(C/(1−b)−1) as
before. Decreasing a at fixed b,x keeps U fixed and moves V
with derivative Qx in a. The normalized mean d=1/q−1−Z has
derivative 1/[q(1−a)]−x. After division by qx the frozen
certificate's left derivative is at most

    n+b p₂−1−(1+H)(C/(1−a)−1).

It must be nonnegative at a maximum. Finally increasing x at
fixed hazards moves U,V with velocities −Q,−Q(1−a), and d with
velocity −a−b. Consequently

    a(n+H−p₁)+b(N+H−(1−a)p₂) ≤ 0.                          (1)

Run verify_terminal_two.cpp as in its first line, using the interval
protocol of HYBRID_BOX. Here logarithms use 1−x as denominator.
The width cutoff 10⁻⁶ with weight 4 gives 1−x≥10⁻⁶/8 after
the boundary guard, so |k|≤26 in logR and the same error bound
applies. Use C≥C_lo and

    n ≥ 1+s(N−1)−b p₂,
    s=min(1,(C_lo/(1−a)−1)/(C_lo/(1−b)−1)).

For b≥a the ratio increases with C, otherwise it is ≥1.
The code uses the lower endpoint of s. With lower N* and upper
p₂ let n* denote the resulting lower bound at N*. Increasing
N by v≥0 gives n≥n*+s v, while the high inequality requires
(t+ax)(n−n*)+bx v ≥ gap=inv−bx N*−(t+ax)n*.
Thus n≥n*+s gap₊/[bx+s(t+ax)]. The remaining interval checks
exclude infeasibility or prove strict positivity in (1).
Observed PASS 836585 including internal boxes.
