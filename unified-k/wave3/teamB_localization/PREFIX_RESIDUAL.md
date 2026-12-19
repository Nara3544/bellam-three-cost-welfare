# Reusing the actual scores in a simultaneous transfer

In GEOMETRIC_WEIGHT let h=M/(Kq), b=c_l, x=μ/b and L=111/20.
Assume b−μ−Qh≤Qb. Then all prefix children have n(v)≤K
by the THREE_LIVE score ceiling and monotonicity. Put

    S = Σ_prefix children w n(v)/(1+H),
    P₀ = (C/Q)(1+Σ_{j≤l} (f_j/F) β_j/L_{c_j}),
    B = Σ_{1≤j≤l} (f_j/F)(c_j−h)/(L L_{c_j}),

using only positive inactive ranks in the sums, β_j=h+(c_j−h)/L
and L_v=E(v)/F as in GEOMETRIC_WEIGHT. Then

    B<1,       S ≥ (P₀−C/Q)/(1−B).

The zero atom gives L_{c_j}≥Qc_j, so B≤(1−Q)/(LQ)<1
by INACTIVE_MASS (Q>9/20).

Indeed write R_v=K+1−n(v). For every nonroot the transfer
source min(v,c_j)R_v+(c_j−v)₊ is at least β_j R_v.
At a prefix child R_v≥1, so the source is at least
h R_v+c_j−h, whether v reaches c_j or not. Its excess over
β_j R_v is therefore at least (c_j−h)n(v)/L. Apply the exact
transfer inequality separately at every j, then multiply by
(f_j/F)/L_{c_j} and add. Each retained outgoing term is
bounded above by its child's weighted score because its
denominator is at most L_{c_j}. These children are distinct.
Radial stationarity gives S≥P₀−C/Q+B S as claimed. This
also strengthens the radial requirement to
(L−P)H≥P+C/D* with P=C/Q+(P₀−C/Q)/(1−B),
since the same S is disjoint from the first live level.

By convexity L_{c_j}≤(1−x)c_j. Thus
B≥(1−Q)(1−h/c₁)/(L(1−x)). For a lower bound r on the
QUADRATIC ratio, h/c₁≤(1+√(1−4r))/2. This argument
requires the actual prefix score ceiling, so the implementation
retains the uncorrected charge when that test is inconclusive.

## Interval details

The verifier starts with MEAN_RADIAL's weight checker, adds
LEAF_COVARIANCE's two price conditions, and uses the factor
above only when the upper b minus lower μ and lower Qh is at
most lower Q times upper b. In this test combine the b terms
as (1−Q)b to see the direction. Round the lower μ/b down to
millionths. In the MEAN_RADIAL expression let a denote the
lower bound for d₀(1−Q)/b, and x₀ this lower ratio. The
factor (1+a/x)/(1−x) is increasing from x₀ onward when
x₀²+2a x₀≥a. The denominator κ(1−x)−(1−Q)−a/x decreases
from x₀ onward when κx₀²≥a. Otherwise retain the earlier
extremal estimates. These monotonicity checks follow after
replacing a by its lower bound and before minimizing in x.

The mean and variance tests use m of LEAF_COVARIANCE.
The lower c divided by an upper m is rounded down to millionths,
as is the lower m from the first price inequality. The second
price inequality bounds c from above and tests infeasibility.
All terms denoted by charge use only lower bounds. Every
iteration uses implications valid at a hypothetical attaining
seller, not a convergence assumption.

Run Python 3.12 -B verify_prefix_residual.py. The exact checks
gave PASS 22519 and PASS residual 9555 on [119/200,597/1000].
The 32 passes are finite bound updates. With MEAN_RADIAL this
gives Q>597/1000 for k≥8 and l≥2. For l=1 the stronger
INACTIVE_BYPASS estimate Q>37/50 already applies.
