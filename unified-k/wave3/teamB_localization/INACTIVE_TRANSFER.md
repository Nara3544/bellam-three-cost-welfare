# A necessary condition without any ordering of the first block

In TERMINAL_GLOBAL's attaining setting suppose n(θ₁(1))=0.
Write c=c₁, q=f₀, p=f₁/q, d=M/q, h=d/K. Let H be the
nonroot weight in a frozen maximizing tree. Then

    h < c,    h(1+H)/q ≤ (K−d/c) Z_live,
    Z_live = Σ_{i:n(θᵢ(1))>0} fᵢ(1−cᵢ)/q.                    (1)

Indeed a finite canonical worst buyer has a value at most c. At any selected value v≤c the score is K−d/v>0.
If the minimum equals c this still implies h<c. A minimum above c
would permit the collapse in EXPOSURE.

First vary all positive costs and selected nonroot values by
v ↦ 1−(1+ε)(1−v). The high value stays fixed. Every retained
edge has strictly positive selected argument. Its feasibility can
be tested at that argument as reserve: only prices from there
up matter and their profits scale together. This works for either
sign even if a discarded edge has cutoff zero. At a nonroot node
E'=E−q, M'=M−1+q, and all positive-cost gains scale.
Using unnormalized gains and denominators in TERMINAL_GLOBAL's
unfolding gives local source 1−q−q(K−n_v), since
(K−n_v)E+Σgᵢ n_child=M. The root source is 1. The frozen score equals 1 initially
and is bounded above by 1 for both signs of the perturbation
by TERMINAL_GLOBAL. Its derivative therefore vanishes. Hence

    Σ_nonroot w(K+1−n_v)=(1+H)/q.                             (2)

Now increase q at unit speed at the expense of f₁. Every old
miss remains feasible: bids below c gain profit and all higher
bids are unchanged. Keep selected values fixed. At a parent v
with a retained rank-one edge move just that leaf to its new
cutoff T. Indeed T=v−max_{i≥1} Fᵢ(v−cᵢ)/q<c and T'=(v−T)/q.
It was selected at T by strict increase below c. This leaf has
no children, so its motion adds the nonnegative local contribution
p(v−c)d(v−T)/T² at the parent. The root has no such edge.

The remaining local source at a nonroot v is

    c+(K−n_v)min(c,v) − (v−c)₊ n₁(v),

where n₁(v) is the selected first child score, zero if absent.
The root source vanishes. Every positive selected value exceeds h, by the
minimum-value argument above. For v≤c one has K−n_v=d/v>0.
For v≥c one has K+1−n_v≥0. Thus in both cases the source is
at least h(K+1−n_v)−(K−d/c)v, since n₁(v)≤K−d/c.
Finally E(v)=qv+Σgᵢ at each nonroot. Multiplying by w and
cancelling retained edges gives Σ_nonroot w v≤Z_live, with
discarded gains only reducing the left side. The derivative of
the feasible lower bound must be nonpositive. Summing and
applying (2) proves (1).

A stronger test follows by retaining the leaf motion term:
replace K−d/c in (1) by

    max_{c≤v≤1} (1−c/v)[K−d/c−p d (v−c)/c²]₊.

Indeed at a retained first edge the combined debit per unit v
is (1−c/v)(K−d/T−p d (v−T)/T²), increasing in T≤c. Missing
edges have zero debit.
This restriction uses neither first-rank contact nor full activation.

## Charging the surplus of the moved leaf

At the moved leaf the source before accounting for motion is
c+d. The excess over h(K+1−n_T) is c−h+d(1−h/T)≥c−h.
Its incoming weight relative to its parent is p(v−c)/T.
Each such leaf has a unique parent. Hence a further valid
replacement coefficient in (1) is

    max_{c≤v≤1} (1−c/v)[K−(d+p(c−h))/c−p d (v−c)/c²]₊
    ≤ [√[K−(d+p(c−h))/c+p d/c]₊ − √(p d/c)]₊²,

where the first square root is of the positive part. To see
this put y=v/c≥1, A=K−(d+p(c−h))/c+p d/c and B=p d/c.
If A≤B the maximum vanishes; otherwise use A/y+By≥2√(AB).
Since A−B=(K−p)(1−h/c), necessarily p<K. Also (2) and
strict positivity of all retained scores force q(K+1)>1 and
H>1/[q(K+1)−1]. These are constraints on every attaining seller
with an inactive first branch, including sellers with bypasses.


Correction after TRANSFER_REVIEW: the motion term contains v−T.
The former claims c>(1+p)h and h/c<(K−p)/(K−p+pK) are
withdrawn. Neither is used in the main estimate or LIVE_BLOCK.
