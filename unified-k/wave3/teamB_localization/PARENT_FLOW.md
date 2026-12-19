# Weight forced by retained prefix children

Use CONTACT_MEAN with l≥1, B=b−μ, and F units. At each
parent in J all positive prefix gains have retained children:
the rank-one cutoff already has positive score, and the other
cutoffs are weakly larger. Let D be their total gain including
parent weights. Then

    D ≥ (1−Q)Y−[μ−(1−Q)c]H,
    B(H−W) ≥ D.

The first inequality sums (v−c_i)₊≥(v−c)−(c_i−c).
The second counts incoming prefix weights, each with denominator
at most B. Thus H[b−(1−Q)c]≥QbW+(1−Q)Y since B≥Qb.
Use KQY≥4hC(1+H) from CONTACT_MEAN.

## A stricter incoming denominator

At a positive prefix edge i with gain g_i=f_i(v−c_i)/F,
a reserve missing i has a winning price P<c_i covering some
last rank r<i. Hence F_r(c_i−P)≥(F_i−F_r)(v−c_i).
The difference E(c_i)−E(P) is at least F_r(c_i−P).
For each reserve R in the missing interval, its own winning
price P(R) satisfies R≤P(R)<c_i by feasibility. Thus
E(R)≤E(P(R))≤E(c_i)−F g_i. As in finite-support/THEOREM
before (B), take reserves in that interval tending to its
supremum T. The interval is nonempty for a retained edge
since its positive child has value above h. Continuity gives
E(T)≤E(c_i)−F g_i, including an open right endpoint.
The selected child value is at most T, so its denominator
is at most B−g_i. No common winning price is needed.
This estimate works on either side of a change of winning bid.

Sum g_i/(B−g_i) with parent weights, padding by zeros to
mass lH. Convexity gives

    H−W ≥ D/(B−D/(lH)).

Let U be the upper H from CONTACT_MEAN. Since μ≤(1−Q)b,

    D/H ≥ d₀=(1−Q)[4hC(1+1/U)/(KQ)−(b−c)]₊.

Consequently B−d₀/l>d₀ and H≥W/[1−d₀/(B−d₀/l)].
The strict sign uses W>0. The five-live application uses l=2
and the lower first cost and upper b in the subtracted gap.

The exploratory verify_five_parent.cpp uses only the first
inequality and hits the width guard near Q=.806640.
verify_five_child.cpp adds the stricter denominator bound.
On the box [ .07482899,.07482921 ] × [ .78124904,.78125 ]
× [ .07573458,.07595055 ] × [ .00585889,.00585941 ] it
rejects in one call, covering both earlier contact and pair
guard locations. This local test does not certify the full band.
