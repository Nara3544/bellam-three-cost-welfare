# A margin involving the whole inactive block

For an attaining seller with inactive first branch (k≥8), set
G=Σ_{i=1}^l f_i(1−c_i) and G₁=f₁(1−c₁), with l as in
LIVE_BLOCK. No ordering is imposed inside or after this block.
Then

    F_l(1−c_l)−q(1−h) > min(9G/40, 3G₁/5).                   (1)

In particular the coefficient of G₁ alone improves from 3/20
to 9/40 even with bypasses. The stronger one-third statement
in ADAPTIVE_REINSERT still applies when l=1.

## Bounding the remainder before choosing the step

Use the notation of REENTRY_MARGIN: Q=q/F_l, C=1/F_l,
t=log C, X=hH/(1−c), Y=h/(1−c), c=c₁. Write B(e)
for the braces of INACTIVE_REENTRY (1), R₀=δ/K and M₁
for the sum of wℓ over parents of active first leaves.
The cancellation in REENTRY_MARGIN gives

    (R₀+e)B(e)/K ≤ M₁ max(1,X+Y),     M₁+X≤a=t/Q.

The second inequality uses z≤t(1−c), as there. Instead
of bounding Y separately, use Y=X/H. Completing the square
in X now gives

    (R₀+e)B(e)/K ≤ max(a−X, a²(1+1/H)/4) < 2/3.              (2)

For the strict last inequality run python3 -B verify_uniform_reentry.py
(PASS 22519 from the prerequisite and PASS remainder 4357).
The initial ranges follow from INACTIVE_MASS and LIVE_BLOCK,
using C≤L t(1−c), L=111/20 and the same cubic comparison
as in INACTIVE_STATIONARY for t>9/40. The three coordinates
are t,Q,c. Reject C≥3Q by q>1/3. Bound h and H from below
using INACTIVE_MASS (2) and the same Taylor bounds as its
checker. A further rejection is the necessary transfer inequality

    h C(1+H) ≤ K(1−h/c)(z−Q h H).

The rightmost parenthesis must be positive, so if its upper
bound is negative the box is impossible. Both expressions
in the maximum of (2) use upper a and lower h,H,c.
All arithmetic is rational with an abort on unresolved boxes.

## Reactivation with a capped step

Write g=G/(qx), u=G₁/(qx), and m for the root margin in
INACTIVE_REENTRY, so qx m is the left side of (1). For any
0<e<u, if e>m the root alone requires

    (g−e)(e−m) ≤ [(R₀+e)B(e)/K] e²

because its new denominator is R₀+e−m. This also holds if
e≤m. It extends to e=u by continuity of the braces (every
active denominator stays positive). Whenever e<g this gives

    m > e−(2/3)e²/(g−e).

Take e=min(3g/8,u). In the first regime the right side is
9g/40. In the second, g≥8u/3 gives at least 3u/5.
Multiplying by qx proves (1). This argument uses the root
gain of every rank sharing the first cutoff and does not
require any derivative of the envelope at a contact.
