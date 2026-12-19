# A finite hazard inequality across the last strict record

Use TAIL_MOTION at its last strict split j, under full activation.
Set b=a_j, y=Y_j≤x, C=1/q, N=n(U), take the first index r≥j with Y_r=x and
put B₀=Σ_{j≤i≤r} z_i. At the high value all these cutoffs
equal U. All later cutoffs are at least c_r since at reserve
c_r the bid there dominates all later bids with ties. In
particular this definition works when j itself is bypassed.

With L=(K−qN/(1−b))₊ one has

    C(1+H)/[(1−b)y] ≤ H + N + L W,                       (1)
    W ≤ min((B−B₀)/D, H−B₀/D−log(1+t/(1−x))).             (2)

Here W counts nonroot tail nodes except the direct children
of the root at ranks j through r. A tail node is one whose
incoming edge has rank ≥j. This extends the first-hazard
decrease of TERMINAL_TWO to a suffix of arbitrary length.
In particular (1) bounds y from below even at an internal
hole. It is a necessary condition, not a full exclusion.

## Feasible motion

Choose at every tail edge a maximizing argument at least U.
Indeed the posting comparison at U in TAIL_MOTION applies
at every parent, and the envelope is nondecreasing. For high
edges through r choose U, and on later high edges choose an
argument at least c_r (move a maximizer to c_r if necessary).
All prefix children are at most c_{j−1}. Any parent with
a positive tail edge is strictly above c_j.

Decrease b at fixed other hazards and all Y_i. Derivatives
below are in the direction of increasing b, evaluated from
the left. Prefix costs stay fixed, their masses and q scale
with 1−b, and tail costs move by the common affine map
fixing one with scale (1−b_new)/(1−b). All F_i for i≥j
are unchanged. Leave the high root, its children through r,
and every prefix child fixed. For other tail nodes v use

    v'=(1−v)/(1−b)  if v≥c_j,    v'=Qy  if U≤v<c_j.

These are linear motions. All gap nodes strictly below c_j
stay in (c_{j−1},c_j) for sufficiently small steps. No edge
changes positive gain status, including ties at costs.

For prefix edges from any parent, the bid at c_{j−1}
dominates all tail bids strictly whenever a prefix miss is
possible, and remains feasible there. All prefix profits
scale together at a fixed parent value. Decreasing the
parent's value only expands missed sets. For tail children
at or above c_j the contest at reserves at least c_j is
affinely conjugated, so the moved argument is still allowed.
At equality c_j the cutoff is at least the moved c_j if
the old cutoff was c_j for rank >j and a bid at c_j wins
there. If a higher bid wins at c_j, its profit strictly
exceeds the profit at c_j (adverse ties), hence also the
left limit of posting there, so a cutoff equal to c_j
for a rank missed only from the left is impossible.

For a gap child, bidding the reserve there must weakly beat
the best tail bid, by a left limit. The best tail profit at
the parent scales with the affine factor, exactly as F_{j−1}
does. Thus the old reserve plus the parent's displacement
still suffices. The chosen displacement is at least as far
down since the parent's derivative is ≤Qy. At the root the
gap cutoff U stays fixed by the same calculation. These
arguments use weak cutoff feasibility, as in TERMINAL_GLOBAL.

## Unfolding

Normalize by q. At the high root the gain derivative at j
is y and all other gains are constant. The derivative of
d=M/q is C/(1−b)−y. At a moving v≥c_j set
α=(1−v)/(Q(1−b)y). Gains above j stay fixed, the j gain
has derivative y(1−α), and the positive prefix gain
derivatives sum to (1−Q)yα. The zero gain derivative is
Qyα, so the derivative of E(v)/q is y. Since every child
score is at most n(v), the local source excluding −d' is

    ≤ y[K−Qα n(v)] ≤ y L,

using v≤T=1−qx, y≤x and n(v)≥N. At a moving gap node
the denominator derivative is again y and the source is
at most y[K−Q n(v)]≤y L since Q≥q/(1−b). All fixed lows
have zero source apart from −d'. The derivative of the
frozen high score divided by q (differentiate before
dividing) is nonnegative at the left maximum. The derivative
of q contributes −C/(1−b), proving (1).

Sum the incoming flows of moving nodes and cancel outgoing
tail flows as in TAIL_MOTION. The remaining root input is
B−B₀ and each moving node retains at least D per unit weight.
The fixed direct tail children weigh B₀/D. The direct prefix
children weigh at least log(1+t/(1−x)) by the same left
rectangle estimate as TERMINAL_GLOBAL, since every suffix
record is ≥x. This gives (2).

Run python3 -B verify_split_hazard.py for rational regressions
of the cutoff motions and gain denominator changes. The 180
trees include 145 initial bypasses, 64 moves at the boundary
and 81 gap moves. These are tests of feasibility on sample
sellers, not tests of stationarity at a minimizing pair.

## Details after review

Here M is the seller mean cost, and primes are velocities
with respect to b, so a decrease by ε adds −εv' to v.
At c_j the best bid among tail prices either misses the
edge or covers it. In the former case the miss persists by
affine conjugation. In the latter case for an edge above j
it must strictly beat the bid at c_j by adverse ties. By
continuity from the left of the reserve's posting profit
within the gap, whose limiting acceptance is even smaller,
the old cutoff could not equal c_j. In the open gap the
only bid below c_j worth considering is the reserve itself.
If the best tail bid misses the rank, the cutoff is already
at least c_j. Otherwise its profit must be matched by posting
at the gap cutoff, so comparing the parent's displacement
with the chosen gap displacement suffices.

For the unfolding, differentiate D_v n_v=K D_v−d+Σg_i n_i,
where D_v=E(v)/q. The local numerator is
(K−n_v)D_v'−d'+Σg_i' n_i. Each remaining g_i n_i'
transmits the child's numerator with multiplier g_i/D_child.
Iterating gives exactly the stated weights, including repeated
occurrences of a buyer value. No derivative of the maximization
operation is used.
