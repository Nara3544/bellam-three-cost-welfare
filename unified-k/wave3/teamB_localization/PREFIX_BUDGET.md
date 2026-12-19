# A concave bound on prefix score per unit weight

Assume PARENT_FLOW and let X=H−W be the total prefix weight.
Let D* sum all retained prefix gains times parent weights, including
internal prefix edges. The high root has no retained prefix edge.
Let U be the outgoing prefix score of live nodes alone. Then

    U/K = D*−QhX ≤ X [B/(1+X/(lH))−Qh].

Indeed the frozen equation on each prefix subtree cancels the
internal scores. All incoming weighted denominators sum to D*
because a retained child has weight equal to parent weight times
gain divided by the child's denominator. Each such denominator
is at most B−g by PARENT_FLOW (the proof there works at any
parent). Hence X≥D*/(B−D*/(lH)) by convexity and padding
the list of retained edges to mass lH with zeros. Rearrange.
This upper bound applies for arbitrary prefix length l.
INACTIVE_BYPASS (2) requires a retained first leaf, hence X>0.
Every retained prefix child has value v>h by LIVE_BLOCK,
so L_v≥Qv>Qh. Therefore D*−QhX=Σ_prefix w(L_v−Qh)>0.
The displayed upper bracket is strictly positive, even if the
computable lower bound on U is zero. Replacing X/H by a lower
bound only increases the bracket, justifying the unit.h≤0 test.

For five live ranks and two inactive ranks use the bound
α≤X/H from PARENT_FLOW, namely d₀/(B−d₀/2), with the
notation d₀ of that note. Thus the checker may update

    H ≥ W + (C+dW−KG⁺)₊ / [K(B/(1+α/2)−Qh)].

Here d=M/F, and the numerator uses only live parents as in
PREFIX_FLOW. The same α enters SEPARATION's between-group
variance correction for the contact mean. The upper price
used for the cutoff loss is the smaller of b and the upper
root of the QUADRATIC test, as in SEPARATION. All other
conditions are inherited from verify_five_child.cpp.

## Verification

Compile verify_five_budget.cpp with the flags on its first line.
PASS 4774581 on 49/64≤Q≤51/64. Thus FIVE_CONTACT implies
Q>51/64 for an inactive eight-cost attaining seller.
The variance-only exploratory version reached the width guard
at Q≈.808460 in a wider run. Neither it nor the slow standalone
child run is required for the result.
