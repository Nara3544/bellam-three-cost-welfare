# Finite exposure and the last two ranks

Take a minimizing adverse pair with k distinct seller costs
0=c₀<…<c_m, m=k−1, and any finite worst buyer. Such pairs exist by
../../../continuous/ADJACENT.md and ../../../finite-support/THEOREM.md.
Write Fᵢ for cumulative probabilities. For each positive rank j there
must be a supported buyer v>cⱼ satisfying

    (v−cⱼ)Fⱼ ≥ (v−c_l)F_l     for every l>j.                (1)

Equivalently at reserve cⱼ this buyer bids cⱼ under adverse ties.

**Proof.** Suppose no such buyer exists. Lower cⱼ by η>0, retaining
all masses and order. Choose η smaller than every positive distance
cⱼ−v for supported v<cⱼ. For each supported v>cⱼ the strict advantage
of some higher bid persists over (v−cⱼ+η)Fⱼ by finiteness. Every
changed bid in [cⱼ−η,cⱼ) is then strictly dominated whenever feasible
by that higher bid. The old bid cⱼ is dominated too. Thus for these
types realized welfare cannot increase at any reserve: the same ranks
trade and an untraded cost decreased. For v<cⱼ no changed bid can
earn positive profit, and welfare decreases by fⱼη.

For v=cⱼ, if R≥v both opt out. For R<v, any newly competitive
bid has profit at most ηFⱼ. When R≤cⱼ₋₁ the bid cⱼ₋₁ earns at
least (cⱼ−cⱼ₋₁)Fⱼ₋₁, larger for sufficiently small η. Otherwise
all lower ranks trade already, and trading the moved rank gives
welfare v, exactly its old no-trade cost. Thus loss never falls,
since first best changes only for v<cⱼ and by the same amount there.

If any v<cⱼ has positive mass, first best strictly decreases while
minimum loss stays positive and does not decrease, contradicting
optimality. Otherwise first best is unchanged and the modified pair
also minimizes. Its moved positive cost lies strictly below the least
buyer. Collapse all such costs to zero by the pointwise comparison
of ../../../continuous/SUPPORT.md §3 (it uses only attainment and
a lower buyer bound). This gives fewer costs at the same guarantee,
contradicting strict decrease in ADJACENT.md.

## Consequences for the one-high buyer

Choose the buyer of ADJACENT §2 and scale its high value to 1.
Throughout take λ=1−γ_k, K=γ_k/λ at the attaining pair. In the
notation of finite-support/THEOREM (B)–(F), θᵢ(v)=Tᵢ(v) is the
pre-shutdown cutoff for missing rank i (indices here start at 0),
n_K=N/λ and ψ_K=Ψ/λ. Use the preceding interval's value at each
positive cost. Write fᵢ=Fᵢ−Fᵢ₋₁, q=F₀, Pᵢ=q/Fᵢ,
Yᵢ=(1−cᵢ)/Pᵢ. A high contact means (1) at v=1, and bypass
means its failure. By ADJACENT §2 the high equality is
Σ fᵢ(1−cᵢ)n_K(θᵢ(1))=1 over positive ranks. Thus n_K(b)>0
by nested cutoffs. Every positive maximum is attained by upper
semicontinuity and divergence to minus infinity at zero, as in
(C). Each maximizing choice satisfies (E), so cancellation against
the high equality as in ADJACENT §2 gives a worst buyer for every
such choice, including ties.
Every other value is at most b=θ_m(1)<c_m. Define

    Vⱼ = min_{l>j} (F_l c_l−Fⱼ cⱼ)/(F_l−Fⱼ),

with empty minimum infinite. Condition (1) requires a buyer in
(cⱼ,Vⱼ]. Thus if Vⱼ<1 (a high bypass), necessarily cⱼ<b.
In particular Y_{m−1}≥Y_m when m≥2: otherwise every bid in
[c_{m−1},c_m) loses strictly to c_m at the high value, implying
b≤c_{m−1}, impossible. Consequently b=1−(1−c_m)/F_{m−1}
by comparing the reserve with the top price on [c_{m−1},c_m).
Each positive cost ≥b is a high contact.

More generally, if all bids in [cⱼ,c_l) lose to some bid ≥c_l at
the high value, then θ_l(1)≤cⱼ. For a bypassed j with this property
the exposing low buyer must descend from a first-level edge of rank
strictly greater than l in the canonical tree (F): all earlier
branches have values ≤θ_l(1), including their descendants. This
gives a restriction on nonterminal holes, not a proof of their absence.

## Penultimate hole

Suppose m≥3 and j=m−2 is bypassed. Then the single first-level
child u of rank m exists and necessarily

    cⱼ < u ≤ min(b,Vⱼ),    n_K(u)=n_K(b)=ψ_K(u).

Indeed rank m−1 is a high contact, so Yⱼ<Y_{m−1} and
θ_{m−1}(1)≤cⱼ. Only the rank m branch can expose j. If u>Vⱼ,
a higher bid strictly dominates cⱼ at u. Since u<c_m this must
be c_{m−1}, implying θ_{m−1}(u)≤cⱼ. No descendant can then
expose j. If u≤cⱼ the entire branch is too low. This proves the
claim by (F). It applies to every maximizing choice of u since
each yields a worst buyer. Hence for min(b,Vⱼ)<t≤b the raw
canonical input ψ_K(t) is strictly below n_K(b), and
n_K(cⱼ)<n_K(b) (an earlier equal maximum would be selectable).

In particular if the envelope is strictly increasing up through b,
then u=b and the bypass depth satisfies

    (1−c_{m−1})F_{m−1} − (1−cⱼ)Fⱼ ≤ (1−b) f_{m−1}.

This follows by rearranging (1) at b. Strict increase on this
unordered seller is not asserted by the ordered-strip theorem.
