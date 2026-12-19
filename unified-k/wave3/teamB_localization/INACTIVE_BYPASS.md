# Fixed-R stationarity across an arbitrary first bypass

Take k≥8 and an attaining seller with an inactive first high
branch. There is no ordering hypothesis. Write F=F_l for the
inactive block cumulative as in LIVE_BLOCK, Q=q/F, C=1/F.
Distinguish Q₁=q/F₁≥Q, C₁=1/F₁≥C. Then

    Q₁>37/50,   4(1+b)u C₁ < K Q₁²(1−b)²,                     (1)

where u=1−Q₁, c=c₁ and b=h/c. In particular if the first
cost is a weak record, Q itself exceeds 37/50.

## Moving the whole set of leaves below c

Use the same fixed-R path as INACTIVE_STATIONARY, with Q₁,C₁
in place of Q,C. Thus x=(1−c)/Q₁, R=c/x, 1/x=R+Q₁.
Keep the cumulative masses from rank one onward fixed and map
all positive costs and all selected values ≥c by the increasing
affine map fixing one and carrying c to the new first cost.
The normalized gains of ranks i>1 are constant, because qx
equals F₁(1−c). At v≥c put ℓ=(v−c)/(1−c). The rank-one
gain in these units is uℓ. Normalized denominators E(v)/(qx)
are R+ℓ plus the later gains. Every selected argument ≥c
remains feasible by conjugation at its own reserve: no bid
below the moving c is then admissible.

At each parent v>c, let j be the smallest positive cost rank
maximizing bid profit among positive costs. Write P for that
profit divided by qx. Both j and P are fixed and P≥ℓ by
testing the first cost. Below c the only competing bid is the
reserve itself with acceptance q. Consequently ranks 1 through
j share the cutoff max(0,xZ), where

    Z=R+Q₁ℓ−P ≤ R−uℓ,      dZ/du=−ℓ.

All higher ranks have cutoff ≥c since j wins at c. As the
envelope is strictly increasing from h to c, no positive
maximizer for a higher rank lies below c. Thus either all the
first j children are discarded, or all are leaves at xZ>h.
In the latter case move them to their new common cutoff. In
the former case keep them discarded, even at zero-score ties.
No parent at c has positive outgoing gain. The high root is
in the discarded case by hypothesis.

## Exact derivative and weight charge

Let J consist of parents with retained first leaves, g the sum
of their normalized outgoing gains through j at each such parent,
and w their incoming weights. Then g≥uℓ and g'=ℓ. The combined
leaf contribution at that parent is w g(K−δ/Z), δ=M/(qx).
All other node weights stay fixed. The derivative of δ and of
1/(qx) is RC₁/Q₁², since the normalized total high gains
including rank zero have derivative zero. Differentiating the
touching lower certificate in both directions as in
INACTIVE_STATIONARY yields

    RC₁(1+H)/Q₁² = Σ_J wℓ[K−δ/Z−δg/Z²].                     (2)

In particular J is nonempty. Put s=uℓ/R. Then 0<s<1 and the
bracket is at most K[1−b/(1−s)²]. Each parent and its leaves
have combined weight w(1+g/Z)≥w/(1−s). These groups are
disjoint and exclude the root. After multiplying (2) by u/(KR),
bound each summand using

    s[(1−s)−b/(1−s)] ≤ s(1−b)−(1+b)s² ≤ (1−b)²/[4(1+b)].

Summing against w/(1−s) and using H<1+H proves (1)'s
second inequality.

For t=log C the same 225-interval estimate in
verify_inactive_stationary.py applies since z≤t(1−c_l)≤t(1−c).
Thus C₁≥C>5/4 and KQb≥t+t²/(2c)+1−Q>9/20+1−Q.
If Q₁≤37/50, substitute this upper bound for Q and Q₁, 91/20
for K, and the resulting lower bound for b in (1). The last
rational test in verify_inactive_stationary.py contradicts (1).

Run python3 -B verify_bypass_motion.py for a separate exact rational
regression of the two-sided motion at 13,717 parent configurations,
including 678 bypasses and 413 ties. This checks the cutoff and
combined-gain identities, not the global optimality assumption.
