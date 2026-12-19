# The two-rank pivot with frozen scores

Use EXPOSURE_MARGIN for a bypass j of a canonical one-high
attaining tree. Take buyer masses to be the tree weights w
with root weight one. Keep all occurrences separately. Write
L=1+K, n_v for the node score, n_i(v) for its edge score
(zero when discarded), and define

    S_v = L−n_v+n_j(v)                  (nonroot v>c),
    T = p+n_j(1)+Σ_{nonroot v>c} w S_v,
    J_v = n_{j+1}(v)−n_j(v)             (v>d).

Here p sums the weights at v≤c. Then T≥p>0, and

    [(1−a)D−a t] T ≤ Σ_{c<v≤d} w(d−v)(S_v−1)
                        + Σ_{d<v≤u} w(v−d)J_v.              (1)

In particular, for a≤λ the largest exposing distance satisfies

    t ≥ D [(1−a)T−Σ_{c<v≤d} w(S_v−1)]
            / [aT + Σ_{d<v≤u} w J_v] > 0.                 (2)

These tests apply to every maximizing tree. A discarded pair
or two equal child scores contribute nothing to the second
sum in (1), even at an exposing parent above d.

## Preserving the selected tree

Take the exact positive ε motion in EXPOSURE_MARGIN with its
finite strict-gap conditions. The sign of the mean drop is
irrelevant for feasibility. For each parent v the old positive
gains stay positive and zero gains stay zero. The new adverse
bid covers no higher rank than the old one at every reserve.

Indeed for v≤c nothing changes in positive trade. For c<v≤u
and reserves below c, the moved rank-j bid weakly loses profit.
A lower winner therefore remains lower with its old acceptance.
If rank j won it can lose only to a lower rank, since at the
moved cost it still beats or ties all higher bids. For reserves
from c up to the moved cost the latter comparison still applies.
From the moved cost to d the bid at the reserve gains profit
and covers j. Higher bids retain their relative order. For v>u
the rank-j interval is strictly dominated in both sellers and a
new lower alternative between c and the moved cost can only
reduce coverage. At or above d nothing changes. Throughout,
shutdown and ties are as in EXPOSURE_MARGIN.

Thus every old missing interval is contained in the corresponding
new one. This proves the cutoff comparison even for an unattained
supremum. Every old maximizing argument can be frozen, including
those exactly equal to c. As in TERMINAL_GLOBAL the frozen high
score is bounded above by one and touches one at zero, so its
right derivative is nonpositive.

## Derivative in original mass units

Put M=(1−a)D−at. The mean derivative is −M, and at v>c the
rank-j gain derivative is M+v−d. The rank-(j+1) derivative
is −(v−d)₊. Thus the derivative of E is zero at v≤c,
M+v−d on (c,d], and M above d. By the unfolding convention
of TERMINAL_GLOBAL the nonroot local source is

    M + (K−n_v) E' + Σ g_i' n_i(v),

with g_i=f_i(v−c_i)₊. It is M below or at c, M S_v−(d−v)(S_v−1)
on (c,d], and M S_v−(v−d)J_v above d. At the root the source
is M n_j(1) because the bypass gives equal cutoffs for j,j+1.
Likewise J_v=0 above u by strict domination at v>V. Summation
proves (1).

Monotonicity gives 0≤J_v and 0≤S_v≤L. For c<v≤d the node
equation gives n_v≤K+n_j(v) since all nonzero outgoing gains
have index at most j and their sum is ≤E(v). Thus S_v≥1
there. Rearrange (1) and use d−v≤D and v−d≤t on the respective
sums. Each middle node contributes 1−a S_v≥0 to the numerator
coefficient in (2), while p contributes strictly positively.
The denominator is positive since a>0. This proves (2).

## Exact cutoff regression

Run python3 -B verify_pivot_cutoffs.py. PASS 8475 395 143 2941
counts cutoff comparisons, exposure endpoint parents v=V,
old cutoffs at c, and strict increases. The script enumerates
all open reserve cells between cost and bid-profit breakpoints.
Endpoints do not change the supremum of an initial interval.
It checks the feasibility step separately from the derivative.

## Only tight lower reserves need a pivot above d

There is a stronger version of (1). At each parent d<v≤u call
it tight if some retained edge i≤j uses an argument exactly
θ_i(v). Let t₀ be the largest v−d of such parents, or zero
if none. Replace t by t₀ on the left of (1) only. In particular

    a T t₀ + Σ_{d<v≤u} w(v−d)J_v
      ≥ D [(1−a)T−Σ_{c<v≤d} w(S_v−1)].

Thus for a≤λ, at least one parent above the next cost must
either use a tight lower edge or have a strict score jump.

To see this use pivot d+t₀. Only d+t₀<v≤u needs a new check.
Here the profit of the bid at the moved cost strictly increases.
For i>j a lower or rank-j bid may replace a higher bid but
cannot eliminate a miss of i. For i≤j let the selected argument
be x<θ_i(v). Choose a reserve R strictly between x and θ_i(v)
where the best bid below c_i strictly beats the rank-j bid.
Such an R exists unless a lower constant bid ties the rank-j
bid on the whole interval. In that exceptional situation a
tie can be broken against the lower bid by the motion, so the
following extra convention is required: **also count a parent
as tight if any retained i≤j lacks such a strict witness R**.
With this convention the finite strict comparisons persist,
and R remains a miss of i because all bids other than the
rank-j interval are unchanged there. At rank j=1 the convention
is unnecessary: below c the only lower candidate is the reserve
itself, whose profit decreases strictly. The original right-hand
sum still extends to u since a strict score jump can occur even
at parents where the pivot is unnecessary.
