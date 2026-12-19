# Five live ranks and the first two positive costs

Assume the inactive attaining setting of JOINT_GAIN with exactly
five live ranks. There may be any positive number of inactive
ranks. Then Q>3/4.

Run verify_five_general.cpp with the flags on its first line.
PASS 3726085 covers 37/64≤Q≤3/4. SEPARATION excludes Q≤117/200.
For p=1−C^(−1/5), use 1≤C≤Lz≤5Lp and C≤200/69
by BLOCK_TRANSFER, giving 1/32<p<1/5 and Δ≤5p<1.
SPARSE_FLOW gives b<29/100. The finite coefficients replacing
those of verify_four_joint are (n+1)/(2n)=3/5 in the score
triangle, (n−1)/(2n)=2/5 in both pair estimates, 1/(2n)=1/10
in the rectangle correction, c₅=351/2720 and D₅=2/25 in
FINITE_GAIN. The joint recurrence ends at m=5. The optional
fourth-root estimates are omitted.

## Exactly two inactive ranks

Let c=c₁, b=c₂, P=F₁/F and w=1−P=f₂/F. At high value
one the second positive bid strictly beats the first. Their
crossing value is c+(b−c)/w<1. In CONTACT_MEAN notation
let u=[1−Q−Q(c−T̄)/ȳ]₊. Applying the parent inequality to
the first rank gives (P−Q)ȳ≤Q(c−T̄), hence w≥u. At the
second rank it gives b−c≥uȳ. Consequently

    μ=(1−Q)c+w(b−c) ≥ (1−Q)c+u(b−c) ≥ (1−Q)c+u²ȳ.

The middle expression increases with c because u≤1−Q.
A lower bound c₀ can thus replace c, even when using the
positive part of b−c₀. The last expression doubles the
generic contact correction. At k=8 the condition l=2 is
automatic in the inactive case by JOINT_GAIN.

Run verify_five_pair.cpp as on its first line. The middle
bound with lower u gives PASS 9007563 for 3/4≤Q≤49/64.
Hence for eight costs an inactive attaining seller would
require Q>49/64. This does not yet exclude the seller.
