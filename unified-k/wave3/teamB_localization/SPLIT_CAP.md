# Prefix score deficit at a last strict split

Under the assumptions of the last section of TAIL_MOTION,
the prefix gain satisfies t<53/200. This argument is independent
of SPLIT_HAZARD. Write N=n₀, R=n̄, C=1/q=1+Z+Kh and retain
s=1−x, D=s+t, B=Z−t, κ=91/20. Suppose t≥T=53/200.

## Missing prefix score

For any positive maximizing argument v its children score at
most n(v). The zero cost trades, hence the recursion gives

    n(v)/K ≤ (E(v)/q−h)/v.

The right side is increasing by convexity of E with E(0)=0.
The selected argument is at most its cutoff by definition,
so the same upper bound evaluated at the cutoff applies.
For a high cutoff block as in TERMINAL_GLOBAL let p be the
sum of z_i before that block and P=q/F_previous. Its cutoff
is 1−PY with Y≥x and E/q=1−Y+p. All high profits in units
of q are at most 1−h by first activation. Thus

    P ≤ exp(−p/(1−h)) ≤ (1−h)/(1−h+p).

The ratio (1−Y+p−h)/(1−PY) is nonincreasing in Y, since
P(1+p−h)≤1. For any lower bound l on h, the block score
divided by K is therefore at most

    U(p,h)=(s+p−h)/(s+(1−s)p/(1−l+p)).

This increases in s since p≥(1−l)(p−h), and in p since
the denominator is concave with derivative at zero
(1−s)/(1−l)≤1. Thus one may use any later cumulative
position in the same block and an upper endpoint for s.

Define the nonnegative deficit

    I = Σ_prefix z_i (N−n(θ_i(1)))/K.

Use N/K≥1−h/D. On each of twelve equal slices of [0,T],
the integrand for I is bounded below by the positive part
of 1−h/D−U(p,h) evaluated with D lowered to s_low+T and
p at the right endpoint. Minimize over h∈[l,s_high] by
testing both endpoints before flooring. This works even
when a block straddles several slices.

## Use of high equality

High equality gives C+KI=tN+BR. Since R≥N, for any
0≤a≤min(1,Dt/B),

    DR+N ≥ (D+a)(C+KI)/Z + (1−a)N.

Indeed the coefficient of R on the right is at most D.
Insert this in D(H+R)+Kh−K(1+t)+N≤0 from TAIL_MOTION.
Divide by K and use K≤κ to obtain

    0 ≥ (D H+(D+a)(1+1/Z))/κ − t − a
         + h[(D+a)/Z+1−(1−a)/D] + (D+a)I/Z.

The checker fixes a=min(1,(s_low+T)T/(Z_high−T)), lowers
D to s_low+t, increases Z to Z_high in denominators and
uses H≥log(1+Z_low/s_high). The resulting expression is
concave in t for fixed h and the fixed lower bound on I.
Test T and Z_high−1/10 by the tail exclusion. Both h
endpoints are checked. Taking I=0 or also a=0 gives the
cheaper preliminary tests. The F test is from TAIL_MOTION.

## Reproduction

Run python3 -B verify_split_cap.py. Observed PASS 793.
The starting lower h bound uses C≥exp(Z). Five refinements
use C≥exp(Z/(1−h)) by the product bound above applied to
the whole list. For fixed l≥0 the function exp(Z/(1−l))−1−Z
is nondecreasing. The code first evaluates at Z_low, then
rounds the exponent down and uses a degree-ten positive
Taylor sum. Exponents ≥4 are impossible by C≤(κ+1)Z
and Z≤4. The atanh lower sum and box splitting follow
verify_prefix_cap.py. This excludes only a range of t,
not all strict splits.

## Subtree flow improves the bound to t<13/50

For a block beginning at p let v be a selected direct child
on an edge in the block. Sum w E(v_node)/q over its entire
subtree. Every positive outgoing gain is retained, since
missing at a given reserve becomes easier as the buyer value
decreases and all root scores are positive. Thus all terms
from positive costs cancel against descendant incoming flows,
giving Σ w v_node = z_i for that subtree. Consequently its
weight is at least z_i/v. From the product over hazards
starting at the block and C=1/q,

    P ≥ exp((Z−p)/(1−h))/C,
    v ≤ 1−x exp((Z−p)/(1−h))/C.

The second bound is increasing in p. Combine the weight
bound with the ordinary left rectangles to get

    H ≥ ∫₀^Z max(1/(s+p), 1/[1−x exp((Z−p)/(1−h))/C]) dp.

The checker verify_split_flow.py changes T to 13/50 and adds
only a lower bound for the excess over the logarithmic
integral. On 24 uniform slices up to Z_low use the reciprocal
second bound at the right endpoint with x_low, Z_low, h_low,
C_upper=1+Z_high+κ s_high and a degree-ten lower exponential.
A nonpositive denominator contradicts v>0. Subtract the
first bound evaluated with s_high at the left endpoint:
the base log integral already used s_high throughout, so
this is an upper bound for the subtracted integrand of
that base. Floor at zero. After this update both the deficit test and the fallback
endpoint test use the increased H. Run python3 -B
verify_split_flow.py. Observed PASS 591.
