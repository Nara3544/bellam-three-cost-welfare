# A common restriction from parents with active first leaves

Work under QUADRATIC with arbitrary live count. Put c=c₁,
b=c_l, r=hC(1+H)/(KE). Let J be the nonroot parents of
INACTIVE_BYPASS with active first leaves. At such a parent
write y=v−c and T=xZ for the first cutoff. Set Y=Σ_J wy.
Use bars for expectations under probabilities wy/Y. Then

    ȳ ≥ 4h C(1+1/H)/(KQ),      c−T̄ ≤ c(1−2√r).

Indeed the bracket of fixed-R stationarity is at most
K(1−hc/T²), since g+Z≥R as in BYPASS_PRICE. Thus Jensen gives

    c C(1+H) ≤ KQ Y (1−hc/T̄²).

Here QY≤E by QUADRATIC. Writing s=h/c gives
r≤s(1−s c²/T̄²)≤T̄²/(4c²) by completing the square.
Also KQY≥4h C(1+H) by T̄≤c. Finally ȳ≥Y/H by Cauchy.

## Restriction on every inactive rank

For each i=1,...,l put P_i=F_i/F. At every parent in J,
bidding c_i cannot exceed the profit q(v−T) of the zero
group at its cutoff. This holds also for c_i≥v because the
signed profit is then nonpositive. Averaging gives

    c_i−c ≥ [ (P_i−Q)ȳ−Q(c−T̄) ]₊ / P_i.

In particular set u=[1−Q−Q(c−T̄)/ȳ]₊. Then

    b ≥ c+uȳ,      μ ≥ (1−Q)c + ȳ u²/2.

The latter follows by dropping the divisor P_i≤1 and summing
with weights P_i−P_{i−1}. This is the right rectangle sum
of the increasing function ȳ[p−1+u]₊ on [Q,1]. In fact the
coefficient 1/2 can be replaced by (1+1/l)/2, since on the
positive part the excess over the integral is ȳ/2 times the
sum of squared lengths of the l clipped intervals. Their
lengths sum to u. No strict ordering of profits is needed.

## All live counts force Q>57/100

Run python3 -B verify_contact_mass.py (PASS 22519, PASS contact 1199).
The box and substitutions are those in QUADRATIC with target
Q≤57/100. Nine refinements use the two new tests above.
Since 4hC(1+H)≤K(z−QhH),

    H ≤ (Kz−4hC)/(4hC+KQh).

The ratio increases with K,z and decreases with Q,h,C in
the feasible positive regime. An upper bound ≤0 rejects.
Use this upper H for lower ȳ, and upper b in place of c
in the bound for c−T̄. The latter uses a lower square root
rounded down to millionths. Use upper Q to lower bound u,
then test b≥c+uȳ and round the added lower mean term down
to millionths. The square root in the lower bound on c
is rounded in the opposite direction, as in QUADRATIC.

A separate exploration with verify_contact.cpp (same compilation
as verify_quad.cpp) uses the weaker H≤Kz/(4hC)−1 and tests
the remaining four-live range. It reached the width guard at
(p,Q,b,Δ) near (.096069,.811767,.067250,.006256).
This exploratory checker is not a dependency of the theorem.
