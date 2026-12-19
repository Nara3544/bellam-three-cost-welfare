# How much first-leaf gain must come from first-cost bids?

Use INACTIVE_BYPASS, BYPASS_PRICE and CONTACT_PRICE, with any
inactive block of length l≥2. Put Q=q/F_l, o=(1−Q)/Q,
r=f₁/q, c=c₁, T=(1+H)/q. We have Q>119/200 and hence
0<r<o<1. For each parent in J write y=v−c, t for its first
cutoff and G for the sum of the gains at ranks one through
the first positive winning rank, divided by q. Use probability
wy/Y on J, m=E[y]. Let A denote the event that rank one wins
among positive costs at reserve c, including ties. Write α=Pr(A).

Define R=cT/(KY), so 0<R<1. Then

    (1+c/m) R/(1−R) ≤ o+(1+2r−o)α.                         (1)

In particular the right side can be replaced by 1+2r, and
r≤(c−E[t])/m. For a bypass at rank one, let s=V₁−c.
Then

    α Y/H ≤ s,     α ≤ (1−c−m)/(1−c−s).                     (2)

No assumption of consecutive contacts is required.

## Derivation

In original price units INACTIVE_BYPASS (2) reads

    KY−cT = Kh Y E[(t+G)/t²].

Indeed t=xZ and G=xg. We have t+G≥c by BYPASS_PRICE.
For the cost-decrease inequality in that note divide its
right side into A and the complement. On A, G=ry and
ℓx=(1+r)y. Elsewhere G≤oy since the winning rank is
at most l. The lower bound on the sum of leaf scores in
CONTACT_PRICE thus gives

    T(1+c/m) ≤ Kh Y E[(o+(1+2r−o)1_A)/t²].

The cutoff t is nonincreasing in y and A is the initial segment
y≤s by comparing bid profits. Consequently the indicator and
1/t² have nonpositive covariance. This proves (1) by the
previous identity and positivity of 1+2r−o. Comparing against
the first cost bid gives t≤c−ry. For (2), the A parents have
total weight at most H and y≤s, and m≤αs+(1−α)(1−c).

## A restriction on the crossing from the available mass

Put r₊=min(o,(c−E[t])/m) and
a₀=max(0,((1+c/m)R/(1−R)−o)/(1+2r₊−o)).
Necessarily α≥a₀. For any upper bound U on H this gives

    V₁ ≥ c + a₀ 4h C(1+1/U)/(KQ)

by CONTACT_MEAN. The other side of (2) gives an additional
test when a₀>0. These are necessary conditions only.

## A strictly positive bound even when (1) is vacuous

Let X₀ be the total incoming weight of leaves below c. Each
parent in J sends weight wG/t to such leaves, whose radial
residual K+1−n(t) is 1+Kh/t. All other radial residuals are
nonnegative. Hence

    T ≥ X₀ + Kh Y E[G/(y t²)],        X₀ ≥ rY/c.

Subtract the second term from both sides of the original
BYPASS_PRICE inequality, before bounding G by oy. We obtain

    X₀+cT/m ≤ (1+r) Kh Y E[1_A/t²]
             ≤ (1+r) α (KY−cT)/c.

The second inequality again uses reversed covariance and
t+G≥c. It follows that

    α ≥ (r/K+cR/m)/[(1+r)(1−R)] > 0.                       (3)

In particular, even with many bypasses, every maximizing
tree has a retained rank-one leaf whose parent bids rank one
at reserve c. The bound can be used with upper r in the
denominator and zero in the numerator's r term. For a tighter
version minimize the fractional linear expression in r over
[0,r₊] by checking both endpoints.

## Uniform separation of the first crossing

In fact the total first-winner excess and hence the largest
first-winner distance have an absolute lower bound. From (3),

    Σ_A wy / H = αY/H ≥ c² T/[K(1+r)m(1−R)H]
                 > c² C/K > 1/93184.

Indeed Q(1+r)=F₁/F_l≤1, m≤1−c and T=C(1+H)/Q.
For t₀=9/40, INACTIVE_BYPASS gives log C>t₀ and C>5/4.
From z≤(1−b) log C, b≥h, and KQh=C−1−z+μ,

    h ≥ (t₀²/2+t₀³/6)/(91/20−t₀) = 3483/553600 > 1/160.

Now c>h and (5/4)/(160²·91/20)=1/93184.
Thus some parent in A satisfies v−c>1/93184. At that parent
the first rank wins at c and its first child has positive score.
In particular V₁−c>1/93184. For every i≥2 this forces

    c_i−c > (1−F₁/F_i)/93184.

This holds for all inactive lengths l≥2, without a bound on
the number of live ranks. When l=2 it gives the additional
mean constraint μ>(1−Q)c+(f₂/F₂)²/93184. It is an exposure
condition and does not yet exclude an inactive first block.

## Reproduction

Run python3 -B verify_first_switch.py. PASS 1160 423 524
counts seller grids with retained parents, grids having both
kinds of winner, and included first-switch ties respectively.
The regression builds actual bid profits and checks the local
bounds, covariance, cutoff loss and crossing inequalities with
arbitrary positive parent weights. It does not impose the two
attainment variations, which are used analytically above.
