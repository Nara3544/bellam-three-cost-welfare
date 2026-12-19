# Rank-specific mass and live score coupling for l=2

Independent analytic sharpening. No interval subdivision required.
Works under the inactive attaining hypotheses of LIVE_BLOCK with
exactly two inactive ranks (l=2), arbitrary live count n≥5.

Notation: c=c₁, b=c₂, F=F₂, Q=q/F, C=1/F,
w₁=f₁/F, w₂=f₂/F (so w₁+w₂=1−Q), μ=w₁c+w₂b,
h=d/(QK)=M/(qK), z=Σ_{i>2} fᵢ(1−cᵢ)/F,
X=X₁+X₂ the prefix weight split by rank,
D*=D*₁+D*₂ the retained prefix gain split by rank,
U the outgoing prefix score of live nodes,
Y=Σ_J w(v−c) from CONTACT_MEAN,
G the live gain, W the live-entered weight, H the total nonroot weight.

## 1. Exact rank-one gain identity

D*₁ = w₁Y.

Each retained rank-one edge at parent v carries gain
g=f₁(v−c)/F=w₁(v−c). The parents with retained rank-one edges
are exactly the set J of CONTACT_MEAN (nonroot parents with
active first leaves; every v∈J has v>c). Each such parent
contributes exactly one rank-one edge. Summing parent weight
times gain over J gives D*₁=w₁Σ_J w(v−c)=w₁Y. No inequality
is involved; this is an exact identity.

## 2. Rank-specific child weight bounds

X₁ ≥ D*₁/(Qc),     X₂ ≥ D*₂/(b−μ).

A rank-one child has value at most c (NESTED_POOLS), and below
c₁ only the zero cost contributes, so L_v=E(v)/F=Qv≤Qc.
A rank-two child has L_v≤b−μ (CHARGED_WEIGHT). The child
weight is w_parent·g/L_child; dividing by the larger cap
L_child≤cap gives w_child≥w_parent·g/cap. Summing over edges
of each rank yields the displayed bounds.

## 3. Rank-specific prefix score inequality

U/K ≤ w₁Y(c−h)/c + D*₂(b−μ−Qh)/(b−μ).

Proof. U/K=D*−QhX (PREFIX_BUDGET). Split by rank and apply
Section 2:

U/K = D*₁+D*₂−Qh(X₁+X₂)
    ≤ D*₁+D*₂−Qh[D*₁/(Qc)+D*₂/(b−μ)]
    = D*₁(1−h/c) + D*₂(1−Qh/(b−μ))
    = D*₁(c−h)/c + D*₂(b−μ−Qh)/(b−μ).

Substitute D*₁=w₁Y from Section 1. The factor b−μ−Qh is
positive: PREFIX_BUDGET shows B/(1+X/(lH))−Qh>0 with B=b−μ,
and 1+X/(lH)>1 implies B−Qh>B/(1+X/(lH))−Qh>0. ∎

### 3a. Fully explicit form

Using Y≤z/Q (CONTACT_MEAN: QY≤E≤z) and
D*₂=w₂Z₂ with Z₂=Σ_{rank-2 parents} w(v−b)₊
≤ z(1−b)/(1−μ) (BLOCK_TRANSFER, j=l bound):

U/K ≤ w₁(z/Q)(c−h)/c + w₂z(1−b)(b−μ−Qh)/[(1−μ)(b−μ)].   (★)

Both terms are nonnegative. As Q→1 we have w₁,w₂→0, so the
right side is O(1−Q). Since U>0 strictly (PREFIX_BUDGET:
D*−QhX=Σ_prefix w(L_v−Qh)>0), inequality (★) forces the
prefix score to vanish at rate O(1−Q) as Q→1.

## 4. Live score coupling via N₀

(1−Q)N₀ ≤ K[w₁(1−h/c) + w₂(1−h/b) + w₁w₂(b−c)/(Qb)].   (†)

Proof. N₀=Σ_{i≤2} fᵢn(cᵢ)/(F−q), so
(1−Q)N₀=w₁n(c₁)+w₂n(c₂). For v≤c₁ the canonical formula
(LIVE_BLOCK) gives n(v)=K−M/(qv)=K−d/(Qv)=K(1−h/v); at v=c
this is exact: n(c₁)=K(1−h/c). For c₂=b, THREE_LIVE's prefix
cost bound gives Qn(b)≤K[E(b)/F−Qh]/b. Below c₂ only ranks 0
and 1 contribute, so E(b)/F=Qb+w₁(b−c). Hence
n(c₂)≤K[1−h/b+w₁(b−c)/(Qb)]. Weighted summation gives (†). ∎

### 4a. Coupling into THREE_LIVE (1)

THREE_LIVE (1) states C+dW≤KG+N₀(1−Q)(z−QcW).
Substituting (†) and dividing by K:

(C+dW)/K − G ≤ [w₁(1−h/c)+w₂(1−h/b)+w₁w₂(b−c)/(Qb)](z−QcW).   (‡)

Using w₁+w₂=1−Q, the fact that c<b implies
w₁(1−h/c)+w₂(1−h/b)≤(1−Q)(1−h/b), the AM-GM bound
w₁w₂≤(1−Q)²/4, and z−QcW≤z:

δ := (C+dW)/K − G ≤ [(1−Q)(1−h/b) + (1−Q)²(b−c)/(4Qb)]·z.   (‡‡)

## 5. Explicit Q ceiling as Q→1

Suppose the live need is bounded below: δ≥δ₀>0. From (‡‡),

(1−Q)(1−h/b)z + (1−Q)²(b−c)z/(4Qb) ≥ δ₀.

For Q≥1/2 we have (1−Q)/Q≤1, so the quadratic term satisfies
(1−Q)²(b−c)z/(4Qb) ≤ (1−Q)(b−c)z/(4b). Therefore

1−Q ≥ δ₀ / ( z[(1−h/b) + (b−c)/(4b)] ),

i.e.

Q ≤ 1 − δ₀ / ( z[(1−h/b) + (b−c)/(4b)] ).                  (Q-ceiling)

The denominator has no explicit Q factor, but h and z can vary with Q. Thus any positive lower
bound δ₀ on the normalized live need (C+dW)/K−G yields an
explicit upper bound on Q strictly below 1. The tighter the
live-need lower bound, the lower the Q ceiling.

### 5a. Rank-specific refinement of the ceiling

Retaining w₁,w₂ separately in (‡) instead of aggregating to
(1−Q) gives the sharper constraint

δ ≤ [w₁(1−h/c)+w₂(1−h/b)](z−QcW) + w₁w₂(b−c)(z−QcW)/(Qb).

When the inactive mass is skewed (w₁≪w₂ or w₂≪w₁), the
aggregate bound w₁w₂≤(1−Q)²/4 can lose an unbounded factor, and
(1−Q)(1−h/b) overestimates w₁(1−h/c)+w₂(1−h/b) by up to
(1−Q)(h/c−h/b). The rank-specific form (‡) preserves this
information; a checker can substitute certified lower bounds
on w₁,w₂ (e.g. from FIVE_CONTACT's w₂≥u) to tighten the
ceiling beyond (Q-ceiling).

### 5b. Corrected aggregation and a constrained maximum

Since c<b, the larger coefficient is 1−h/b. The earlier draft
used 1−h/c in (‡‡), which reversed the bound. More precisely,
the bracket of (‡) equals

    (1−Q)(1−h/b) + (b−c)/(Qb) · w₁(1−Q−Qh/c−w₁).

Put d₁=(1−Q−Qh/c)₊. For w₂≥u, the quadratic term is at most
r(d₁−r), where r=min(d₁/2,1−Q−u). This follows by maximizing
on [0,1−Q−u]. Without a cap this recovers the square correction
already used in verify_five_mass.cpp. This research note is
not a dependency of the contact-price upper band.

## 6. Objections

1. **Exact identity D*₁=w₁Y assumes one rank-one edge per
   parent in J.** The tree gives at most one child per rank
   per parent, so this holds structurally. But if a parent
   has a retained rank-one edge that is not a leaf (i.e. the
   rank-one child itself has children), the gain g is still
   w₁(v−c) and the identity survives; the child's own
   subtree is accounted in X₁, not D*₁. No objection.

2. **X₁≥D*₁/(Qc) uses L_child≤Qc, which is exact only at
   v=c.** Rank-one children have v≤c, so L_v=Qv≤Qc. The bound
   is loose when child values are strictly below c. The
   slack is Q(c−v_child) per edge; aggregating this slack
   would tighten (★) but requires distributional information
   about child values not currently certified.

3. **Y≤z/Q passes through QY≤E≤z (QUADRATIC).** The step
   E≤z drops Q[hH+(c−h)W], which is positive. In the regime
   Q→1 with h,H bounded away from 0, this drop is O(1) and
   does not vanish; the bound Y≤z/Q is therefore loose by an
   O(1) additive term in Y, which after multiplication by
   w₁=O(1−Q) contributes O(1−Q) slack in (★). This is the
   same order as the retained terms, so the looseness is
   asymptotically significant.

4. **n(c₂) bound uses THREE_LIVE's prefix cost ceiling
   Qn(u)≤K[E(u)/F−Qh]/u.** This ceiling is itself derived
   from the frozen equation at a maximizing argument s≤u and
   the monotonicity of E(s)/s. It is not known to be tight.
   If n(c₂) is strictly smaller than the ceiling, (†) and
   (‡) are loose by the gap times w₂.

5. **E(b)/F=Qb+w₁(b−c) assumes no cost lies strictly between
   c₁ and c₂.** For l=2 the inactive ranks are exactly
   {1,2}, so c₁<c₂ are consecutive among positive costs and
   no rank lies between them. Live ranks have costs >c₂.
   The identity is exact. No objection.

6. **The Q-ceiling requires δ₀>0 independent of Q.** The
   quantity δ=(C+dW)/K−G may itself tend to 0 as Q→1. If
   δ=Θ(1−Q), then (‡‡) is asymptotically tight and yields no
   bound beyond Q<1. Establishing δ₀>0 uniform in Q is
   not established here; (Q-ceiling) is a
   conditional sharpening, not an unconditional exclusion.

7. **w₁w₂≤(1−Q)²/4 and the (1−h/b) aggregation lose
   rank-specific information.** Section 5a mitigates this
   but requires certified separate lower bounds on w₁,w₂.
   FIVE_CONTACT gives w₂≥u but no lower bound on w₁ beyond
   w₁≥0; the rank-one mass could be arbitrarily small, in
   which case the w₁ terms in (★) and (‡) vanish and only
   the w₂ terms bind.

8. **Dependency stack.** The proof uses CONTACT_MEAN
   (QY≤E, ȳ lower bound), QUADRATIC (E≤z, lower root),
   BLOCK_TRANSFER (j=l sum bound), PREFIX_BUDGET
   (U/K=D*−QhX, strict positivity), THREE_LIVE (1) and its
   prefix cost ceiling, CHARGED_WEIGHT (L_v≤b−μ), and
   NESTED_POOLS (rank-one child value ≤c). Each carries its
   own review objections (e.g. PREFIX_BUDGET_REVIEW O1–O2 on
   the B−gᵢ denominator and bracket positivity); those
   objections propagate transitively to (★) and (‡).

9. **No computational replay.** This note is purely
   analytic; no checker was compiled or run. The inequalities
   are derived symbolically and the algebra was
   machine-checked for sign and direction, but no interval
   arithmetic validation of the constants was performed.
