# A prefix-average test for all switches

At a minimizing diagonal with k≥8 use the adjoints J of
../../prover/PROJECTION_AND_VARIATION.md (5). Put pᵢ=Σ_{l≤i}a_l.
It suffices to show, for every j<m,

    Σ_{i≤j} pᵢ Bᵢ > 0,       Bᵢ ≤ Jᵢ₊₁−Jᵢ.                (1)

Indeed with actual differences the left side is
pⱼ Jⱼ₊₁−Σ_{i≤j}aᵢ Jᵢ. Thus the weighted prefix averages strictly
increase to zero by scale stationarity. Every proper suffix sum
is then positive. In particular (1) allows negative late differences.

## An explicit lower bound

Fix i<m, a=aᵢ, b=aᵢ₊₁, D=r+pᵢ, x=1/(1+r),
p=x Pᵢ₋₁ n'(cᵢ−). Sum over parents v≥cᵢ₊₁ including the root,
with ordered weights w. Set l=(v−cᵢ)/(1−cᵢ), h=(v−cᵢ₊₁)/(1−cᵢ₊₁),
z=D−a l. Then one can use

    Bᵢ = Σ w { p[a l D/z + l(D/z)² − h(1−a)]
                   − K h [a/D + b/(D+b(1−h))] }.

In fact the rank-i cutoff at v lies in [Uᵢ,cᵢ] at distance
x Pᵢ₋₁ a l below cᵢ. Along that segment the normalized denominator
E/(qx) runs from z to D. By ENDPOINT and UNIFORM, E² n' decreases
and the slope stays positive. Hence the scaled slope at the cutoff
is ≥p(D/z)² and the increase in n to cᵢ is ≥p a l D/z by integration.
The next cutoff is at least cᵢ. Its scaled slope is bounded above by
x Pᵢ n'(cᵢ+)=(1−a)p+aK/D by the endpoint jump. These comparisons
give all common-parent terms except the last b term. When i+1=m
the sole common parent is the root, and the derivative at cᵢ+ is
the ordered extension there, so no increase beyond U_m is needed.

The parents lost from the adjoint sum have last rank i+1. Each
is the child of a common parent and weighs w b h/(D+b(1−h)).
Its old bracket K−n(child)+n(grandchild) minus a nonnegative
slope term is at most K by monotonicity, including a zero-gap
grandchild. This proves the last term and the bound.

Run Python 3.12 -B verify_adjacent.py. On the exact rational k=8,9,10
witnesses at both odds bracket ends the minimum over j of the left
side of (1) divided by pⱼ exceeds 4. These are checks of algebra
and margins only. The witnesses are not assumed stationary.
A uniform proof of (1) is still needed.

The zero total adjoint is used only in the analytic implication
at a minimizer. The integrated estimates and global parameter
subdivision for this local problem appear in PREFIX_INTEGRAL.md
and HYBRID_BOX.md.
