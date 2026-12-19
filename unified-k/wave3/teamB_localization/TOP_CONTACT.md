# No holes in the highest positive profit level

In the attaining one-high setting of TERMINAL_GLOBAL, k≥8,
assume full high activation. Write q=f₀, C=1/q, P_i=q/F_i,
a_i=f_i/F_i, Y_i=(1−c_i)/P_i and x=max_{i>0} Y_i=1−s.
Let b be the **last** index with Y_b=x. Then

    Y₁=...=Y_b=x.

In particular an attaining seller under full activation with
no strict drop of the positive suffix maximum is a staircase.
Any last strict split must come after a top plateau of at
least two ranks by FIRST_GLOBAL. No assumption on the mesh
or on the arrangement after b is needed.

## 1. A strict low-buyer moment

Use the canonical tree, high value one of weight one and
nonroot weights w at values v. Put H=Σw and Z=Σ f_i(1−c_i)/q
over positive costs. We claim

    L=Σ w (v−s)/(1−v) < 1.                                   (1)

All selected low values exceed h=M/(qK), and in fact are
at least s because every positive edge has cutoff ≥s and
the canonical score increases strictly through c₁ from h<s.
Every positive gain has a retained child by monotone acceptance.
For each direct edge i, subtree cancellation as in SPLIT_CAP
gives Σ_subtree wv=f_i(1−c_i)/q. Its values are ≤c_i.
Thus Σ wv/(1−v)≤C−1 and L≤x(C−1)−sH.

Put y=Y_m with m=k−1, top price T=1−qy. From RATE §1,
(1+H)T≤K(1−T), so y≥C(1+H)/(κ+1+H) for κ=91/20.
The direct rectangles in TERMINAL_GLOBAL give
H≥log(1+Z/(1−y)), since every block profit is ≥y.
Also H≥Z, C≥exp(Z/x) by the hazard product, and
C≤min((1+κ)Z,1+Z+κs) by high equality and activation.

Run python3 -B verify_low_tail.py (PASS 169). It excludes
x(C−1)−sH≥1 on [0,1]² in Z,s (Z<1 by SPLIT_LEAF's
elementary exponential argument, independent of its motion).
For lower z,s and upper Z_high,S set X=1−s. Start at H=z
and C the degree-eight exponential lower sum at z/X.
Exponent ≥4 is impossible by C≤1+κ. In ten passes increase
C to at least 1+(1+sH)/X and test both upper bounds. Use
the resulting lower y, rejecting y>X or y≥1. Increase H
with a positive atanh sum through degree 15 at
z/(z+2(1−y)), rounding the argument and the result down
to six places. Every update is a necessary bound under
the contrary hypothesis. No convergence claim is needed.

## 2. Repair one block

Suppose there is a first nonsingleton high cutoff block
[p,r] ending at or before b. Use TERMINAL_GLOBAL's partition
ending each block at the first maximizer among the remaining
positive prices. Every earlier positive rank is at profit qx.
Move just these block costs down to z_i=1−xP_i. Put z₀=s
and use z_i=c_i for 0<i<p. Set l=z_{p−1}. Then z_r=c_r,
the original high cutoffs in the block are all l and the
new ones are z_{i−1}. Through r the new costs are diagonal.
For every parent v≤1, bidding c_r beats or ties every
later bid whenever feasible and v>c_r, with ties in favor
of c_r. Hence the cutoff of each later rank with positive
gain is ≥c_r and is unchanged. For earlier ranks before p,
the bid at the preceding contact z_{p−1} dominates all
block and later bids when they have positive gain, so
their cutoffs also do not change (nothing to check if p=1).
For block rank i at v>z_i the new cutoff is
t_i(v)=z_i−β_i(v−z_i), β_i=a_i/(1−a_i), by ordered
profits through r. If v>c_i the original cutoff is at most
c_i−β_i(v−c_i) by comparison with bidding c_i.

Let n be the canonical prefix of the new seller divided
by λ=1/(K+1), at K=γ_k/(1−γ_k). It is bounded by K+1
through one by finite optimality. Its mean M'≤M, so
M'/q<Ks. On [s,z_r] the raw recursion is strictly increasing
with concave segments by UNIFORM and ENDPOINT. To spell
out the truncation, through z_r all contributing ranks
have index below r and all their cutoffs lie in the
preceding segments. The endpoint proof of UNIFORM at i≤r
uses only the hazards through i and the lower bound
M'/q≥1/P_i−1−xΣ_{j≤i}a_j obtained by truncating the mean.
Thus its induction applies even at the last endpoint z_r,
without requiring the remaining seller to be diagonal.
Equivalently one can append an arbitrarily small diagonal
hazard after r to the truncated prefix while keeping strict
activation, and use the same endpoint estimates with the
actual larger mean (the adverse ratio in UNIFORM (1)
only decreases with the mean). The nonroot recursion here
is the scaled form of continuous/rate/CONTACT (2).

## 3. Control the moving correction by one cell increment

Write E for the new gain. On each segment E² n' is
nonincreasing by ENDPOINT. At z_j its jump is K f_j E(z_j)
by differentiating the entering term of the raw equation.
Fix a moved rank i and a low v>z_i. For z_i≤u<min(v,c_i)
put t=u−β_i(v−u) and t*=t_i(v). Then z_{i−1}<t*≤t≤c_r.
At almost every such point,

    n'(t) ≤ n'(t*) + K (F_new(t)−q)/E(t).

Indeed sum the jumps after t*, use E(z_j)≤E(t), and
discard the decreasing factor E(t*)²/E(t)². If j is the
last positive rank through t, then

    (v−t)(F_new(t)−q)/q ≤ x(1−P_j) ≤ t−s ≤ E(t)/q−s.

For j=0 use zero on the left. Since n(t)≥K−M'/E(t),
this pays for all jumps. Therefore

    d/du [(v−u)n(t)] = (v−t)n'(t)−n(t) ≤ (v−t*)n'(t*).

Put Δ_i=n(z_i)−n(z_{i−1})>0. Concavity on this cell gives
n'(t*)≤Δ_i/(t*−z_{i−1}), and t*−z_{i−1}=β_i(1−v).
Thus the last derivative is at most

    Δ_i (v−z_i)/(a_i(1−v)).                                  (2)

The product vanishes continuously at u=v, so the bound
integrates all the way to c_i with positive-part gains.
For v≤z_i both products are zero.

## 4. Aggregate comparison

Use CONTACT (3) with the fixed original buyer, new prefix
and common reserve pad at the unchanged top T. Divide by λ.
As in CONTACT §2, new minus old loss less the target loss
is nonpositive in aggregate. For each low buyer its change
is the sum of

    (K−n(v))U(v)+U(1),
    Σ_i f_i [(v−z_i)₊ n(t_i(v))−(v−c_i)₊ n(θ_i(v))],

where U is new minus old gain, θ is the original cutoff,
zero factors need no cutoff, and the sum runs over the
block only. The first line is nonnegative by n≤K+1 and
0≤U(v)≤U(1). For the high buyer only the second line
occurs. The common pad keeps the high trade efficient
from T upward and all lows opt out at T.

Set A_i=c_i−z_i. For low buyers the original cutoff bound,
monotonicity and (2) bound the debit by

    Σ_i f_i A_i Δ_i L/a_i,

since (v−z_i)₊≤v−s on the low support. But
A_i≤z_r−z_i≤xP_i Σ_{i<j≤r} a_j. The debit is therefore
at most qx L Σ_{p≤i<j≤r} Δ_i a_j. For the high buyer
the credit is at least

    Σ_j f_j(1−z_j)[n(z_{j−1})−n(l)]
      = qx Σ_{p≤i<j≤r} Δ_i a_j,

dropping only Σ f_j A_j n(l)≥0. By (1) the resulting
aggregate is strictly positive, a contradiction.

When b=m, high equality and raw agreement give the staircase
identity as in EFFECTIVE_DROPS, hence H4 at this attaining
seller. The cases of a strict split and of inactive first
high branches remain separate.

## 5. Extension through a small decline of the records

In fact every block with profit at least (199/200)qx is
a singleton. Suppose the first nonsingleton block has profit
qy with y≥199x/200. Use z_i=1−yP_i on this block, l=1−yP_{p−1}
(possibly strictly above the preceding cost), and leave earlier
costs unchanged. All earlier ranks are contacts. They dominate
the moved and unmoved block bids when feasible, just as before.
For p=1 one has y=x.

For the ordered slope test complete the seller after r with
profit qy throughout, leaving all masses the same. These later
costs are no larger than the actual ones, so the actual new
mean is at least the completed mean, while still below qKs.
The hazard sum exceeds 1/(κ+1) because the binding high test
requires 1≤(K+1)Σ f_i(1−c_i) and f_i(1−c_i)<a_i.
Use UNIFORM's ordered strip induction with the actual new mean:
the completion supplies the same denominators through r and
a valid lower bound on the mean in its estimate of the adverse
derivative terms. The identity for E²n' and the concavity
induction are unchanged. On the repaired block n is concave
from l to z_p and on each subsequent cost interval.

In §3 for an earlier contact j with profit qY_j use
(1−t)(1/P_j−1)≤Y_j(1−P_j)≤t−s, since Y_j≤x.
For the repaired block use y in place of x for the price
increments, the definition of the first cell and the common
factor qy in both charges. The low moment still uses s≤l.
This proves the extension. In particular if all positive
suffix maxima are in the strip then the seller is ordered,
though a strict drop within the strip has not been excluded.

## Regression

Run python3 -B verify_top_contact.py. It constructs 100 rational
sellers, including 43 with a preceding profit drop and 49 with
later ranks. It integrates actual bids between cost and profit
breakpoints with least-acceptance ties. For the local comparison
it extends the scaled prefix constantly after z_r and pads at
the top. The high credit and 1703 individual low debits pass
the bounds of §4. These examples do not assume attainment and
do not test the extremal buyer moment. Use verify_low_tail.py
for the latter scalar exclusion and verify_uniform.py for the
ordered slope estimates.
