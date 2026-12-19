# Exact cost of reactivating discarded branches

Use INACTIVE_BYPASS throughout. In particular the first high
branch is inactive and the first rank may be bypassed. At every
parent v>c of a frozen optimal certificate, including the root,
the common first cutoff cannot equal h. Thus at the high type

    F_l(1−c_l) > q(1−h).

In particular the activation level lies strictly inside the
initial noncontact interval in the physical reserve coordinate.

## Finite comparison

Write A=RC₁/Q₁², Q=Q₁ locally, and move u to u−e for 0<e<u.
All positive costs transform as in INACTIVE_BYPASS. This is
feasible over the whole interval: 1/x becomes R+Q+e,
the moving first cost is R/(R+Q+e)>0 and costs stay ordered.
The normalized mean δ and target B both fall by
D=e A Q/(Q+e). At every parent with positive first gain the
common block has new normalized gain g−eℓ>0 and new signed
cutoff coordinate Z+eℓ. For J (already active) this coordinate
remains positive and its leaf score increases. Let I be the
remaining parents with positive first gain, including the root
of weight one. Define m=δ/K−Z separately at each such parent.
Then m≥0. Use the positive part only at positive denominators,
assigning zero to terms with Z+eℓ≤0. The following is necessary:

    Σ_I w(g−eℓ) [K(eℓ−m)+D]₊/(Z+eℓ)
      ≤ e² { A(1+H)/(Q+e)
         + Σ_J w(1+g/Z) ℓ [δℓ/Z + A Q/(Q+e)]/(Z+eℓ) }.      (1)

Indeed the left side is the extra normalized score obtained
by reinstating all newly positive common leaves. Other edges
keep their frozen choices. The former lower certificate minus
target changes by D times one plus the total nonroot weight
excluding first leaves, plus the sum over J of the changes in

    w(g−eℓ)[K−(δ−D)/(Z+eℓ)].

For each parent use
(g−eℓ)/(Z+eℓ)=g/Z−eℓ(1+g/Z)/(Z+eℓ).
Collect D(1+H), then substitute D=eA−e²A/(Q+e).
The linear terms cancel by INACTIVE_BYPASS (2) and the
remaining change is exactly minus the right side of (1).
High optimality proves the comparison.

The braces have a finite limit at zero. If any m=0, the
corresponding left summand divided by e tends to
w g(Kℓ+A)/Z>0, a contradiction. At the root the signed
physical cutoff is 1−F_l(1−c_l)/q, proving the strict claim.
For the first-record case P=1 at the root, so Z=R−u and
m=u−R(1−h/c)<u. Hence some e<u necessarily reactivates
the root in this case. The comparison does not by itself
show that the gain beats the quadratic cost.

## Explicit separation for the root

Put R₀=δ/K and
B₀=A(1+H)/Q + H(K+A)/R₀.
The braces in (1) are at most B₀: each active Z>R₀,
ℓ≤1 and the combined weights sum to at most H. Set

    e₀=min(u/2, R₀, uK/(16 R₀ B₀)).

Then the root margin m exceeds e₀/2. Otherwise the root alone
at e=e₀ contributes at least u K e₀/(8 R₀), using g≥u,
ℓ=1 and Z+e₀≤2R₀. The right side is at most half this.
Thus the strict profit gap above is greater than q x e₀/2.

Run python3 -B verify_reentry.py for 729 exact rational checks
of the active leaf remainder before stationarity cancellation.
