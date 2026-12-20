# Weight at or above the first cost

Assume the inactive setting of COUPLED_PRICE. Let H be all
nonroot weight, H₊ the part at v≥c₁ and M≤H. Write
α=(1−Q)/Q, t_v=v/h−1, x=c₁/h−1 and J=z/y.

Every occurrence below c₁ enters from a nonroot through a
positive inactive rank. Indeed, inactive ranks have no root
children and every child reached through a live rank is at
least c₁ by THREE_LIVE. For each nonroot parent v, the sum
of its outgoing gains through inactive ranks is at most
(1−Q)(v−c₁)₊ in F units. Each retained child denominator
is at least Qh. Summing, using t_v≥0 and flow cancellation,
gives

    H−H₊ ≤ α Σ w(t_v−x)₊ ≤ α(J−H).

If p>L(1+r), use y≥[1−(1+L)h]/p and h=(1+r)/(1+r+p).
Then α=h/y−1 ≤ [r(p+L)+L]/[p−L(1+r)]. The quotient
decreases in p (equivalently it is (1+r)/(1−L(1+r)/p)−1),
and increases in L,r. Thus use lower p, upper L,r and
require positivity of the rounded-down denominator.

The resulting lower bound M−α_hi(J_hi−M) can be maximized
with the first-level weight floor. Use this only after the
SECOND_LAYER calculation, which needs the first level itself.
TANGENT_PRICE uses the improved floor since all counted nodes
satisfy t_v≥x; WINDOW and INITIAL_RATIO use it since their
level is at least E(c₁)/(Fy)=1+x. The same inequalities
apply to this subset of the low measure without counting
any occurrence twice. No live-count restriction is used.

## Parameters for 173–181

Follow INITIAL_RATIO with κ=4.059, δ≤.021, n=181 and
m_chord=172. The shift allowances are .0578 and .0525.
Below 24 use .091 below 20 and .0549 above, reduced to
.054 at r_lo≥.0165. Recheck the higher price floors directly
by the original PROJECTED test 100 μ L≥μ₀ U Q in its
integer notation, and use these same prices in both integrals.

| Band end | Price | Total error |
|---|---|---|
|24|.60|.05850|
|29|.71|.06631|
|30|.84|.05236|
|32|.87|.04344|
|36|.91|.03403|

All later bands are unchanged. The projected check gives a
minimum margin of 70825 trillionths and the chord excess is
5187502 trillionths.

    python3 -B verify_above.py
    python3 -B verify_above.py --python

For the final row split the error at 33. Keep .03403 below
33 and use .01452 on [33,36]. The reference records end
exactly at 33, and verification starts the tighter error at
the first record with lower endpoint 33. Closed intervals
include their endpoints. In both startup implementations use
the tighter error only for the band ending at 36 when the
rounded-down p(1+k') is at least 32. Otherwise the weaker
error applies to the entire box.

C++ box counts in order are

    5857 9955 1166553 175419 135623 16885 12451 14983 17949

This extension has not been independently reviewed.

The paired replay for 173–181 matched on all nine bands, including
depths and cell counts. replay_activation.py 173 reports MATCH
with 1555675 boxes and 48764594 cells.
