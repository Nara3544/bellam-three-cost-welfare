# Exposure strictly above the next cost for small hazards

Use STRONG_EXPOSURE at any rank 1≤j<m of an attaining pair
with finite buyer support. Write λ=1−γ_k, c=c_j, d=c_{j+1},
F=F_j, B=F_{j−1}, a=f_j/F and V=V_j. Let p,r,s be buyer
masses on [0,c], (c,d], (d,V] respectively. We have p>0
by the collapse argument in STRONG_EXPOSURE. Define

    u=max({d} ∪ (support ∩ (d,V])),  t=u−d,  D=d−c.

Then the following necessary inequality holds:

    λ p [(1−a)D−a t] ≤ r [a t+(a−λ)D]₊ + s t.            (1)

In particular if a≤λ, then s>0 and

    V−d ≥ t ≥ λ p (1−a)D / (λ p a + r a + s) > 0.        (2)

This holds even with many distinct exposing values below d.
For s=0, (1) requires a>λ and r(a−λ)≥λ p(1−a).

## Proof

If the bracket on the left of (1) is nonpositive there is
nothing to show. Otherwise increase F by ε>0 at the expense
of rank j+1 and raise c by η=ε(u−c)/(F+ε). All other
cumulatives and costs stay fixed. The mean falls by
M=Bη−εt, positive for small ε by the bracket hypothesis.
The profit at the moved cost changes by ε(v−u).

Choose ε small enough for the following simultaneous conditions.
The costs remain ordered and masses positive. Every supported
value above c exceeds c+η. At d<v<u the bid at c strictly
beats all higher costs since v<V, so this remains true at c+η.
For v=u>d profit is unchanged, allowing ties with higher costs.
For supported v>u we have v>V and the strict domination by
some higher bid persists. These are finite conditions involving
no choice of reserve.

For each reserve compare loss minus λ times first best.
All bounds below are for new minus old, at that same reserve.

* v≤c gives λM, since the positive gains are unchanged.
* c<v≤d gives at least

      λε(d−v) + min(0,Bη+ε(v−u)).

  First best drops by ε(d−v). If the old bid covered j, old
  loss was zero. If it missed j with reserve below c, the
  unchanged lower alternatives still win by adverse ties
  since profit at the moved cost weakly falls. Shutdown is
  unchanged. The only changed positive gain is at j, with
  the displayed increment.
* d<v≤u gives at least −ε(v−d). First best is fixed.
  For reserves below c a winning lower bid stays lower, and
  missing both affected ranks increases loss by M. If the
  old bid covered exactly through j, the new one cannot
  cover more. Indeed for reserves below c+η the moved cost
  weakly beats every higher cost, including at v=u. For
  reserves in [c+η,d) the profit at the reserve increases
  by ε(v−R), preserving a win over higher bids. Thus the
  only possible loss debit in this case is the reduction of
  rank j+1 mass. If the old bid covered both, all bids at
  or above d retain their profits and trade sets, so the
  new choice cannot cover more under adverse ties. Reserves
  at or above d have unchanged trade sets or shutdown.
* v>u gives at least zero. The affected bid interval is
  dominated in both sellers by a higher cost whenever
  available. Below c the alternatives are unchanged, with
  loss increased by M if both affected ranks are missed.
  Starting at c, a new lower bid may miss more ranks but
  cannot improve on the old winning higher bid. Shutdown
  increases loss by M.

After division by ε, the second bound in the limit is at least
−[a t+(a−λ)D]₊, since the possibly negative expression is
(λ−a)D+(1−λ)(v−c)−a t. The bounds are uniform in the reserve.
If (1) failed, for small ε the expected compensated loss would
strictly increase by a common positive amount at every reserve.
Its old infimum is zero by attainment. This contradicts optimality
at the same support size. Rearrangement proves (2).

## Eight costs and an inactive first branch

By the case reductions in NESTED_POOLS there are two inactive
positive ranks. At j=1 we have a=1−q/F₁≤1−Q<23/128
and λ≥125/693>23/128 by K≤568/125. The high buyer strictly
bypasses rank one, since rank two is the first high contact.
Here V=d+F₁(d−c)/f₂<1 by the high contact at rank two.
Consequently every finite canonical worst buyer has a low
value strictly above c₂ and at most V, with the separation (2).
It must be reached by a live edge because prefix children are
at most c₂. This supplies a constraint on the live subtree,
not an exclusion of the entire inactive case.

## Regression

Run python3 -B verify_exposure_margin.py. PASS 55125 9900 672
counts reserve tests, tests with d<v≤u, and tests where loss
fell but the compensated lower bound was nonnegative. The grid
includes pivots V and all bid profit breakpoints of both sellers.
It checks finite pointwise inequalities under the stated motion
conditions. Attainment and the limiting argument are analytical.

## Envelope consequence for arbitrary bypasses

Suppose the canonical high buyer bypasses j and a≤λ.
Among the nonroot values in any finite maximizing tree there
must be a node in (d,V] entered by an edge i≥j+2. Moreover
n_K(d)<n_K(θ_m(1)). Otherwise all available child arguments
above d have the same envelope score as d, since none exceed
the top high cutoff. In constructing the tree one could choose
maximizers at or below d for all those arguments (discard zero
scores), contradicting (2) for that finite worst buyer.

In particular if Y_{m−2}=Y_{m−1}=Y_m and j=m−3≥1 is bypassed
with a≤λ, the only possible node in (d,V] is the first-level
child of m. In fact θ_{m−1}(1)=d and θ_m(1)=c_{m−1}
by the successive high ties. All descendants of that last
child are at most d because gains at ranks ≥m−1 vanish.
Thus every maximizer at c_{m−1} lies in (d,V], and when
V<c_{m−1} the raw input is strictly below n_K(c_{m−1})
on (V,c_{m−1}]. This moves the penultimate-hole restriction
of EXPOSURE one rank earlier under the terminal triple tie.
