# Finite tail charge for the startup test

Use FINITE_GAP and continuous/global/BRIDGE (1),(9). Write N for the
upper support count in a window and m=N−2. The contact d=1+L is at
cost c_l with l≥1. From there to the final cost there are k−1−l≤m
inter-cost intervals. Each has at most one noncontact part, since P
is the maximum of a constant and the declining P₀ there. After the
final cost there is only contact.

Write v_i for the noncontact lengths (pad with zeros). Their sum is
J=pk'−L by integrating −G'. On a piece at distance u from its start,
P−P₀≥u and P≤p. Thus the integrand 1/P₀−1/P is at least
u/p²+u²/p³. Integrating and applying Jensen separately to both
powers gives

    pT := p ∫_d^S (1/P₀−1/P) ≥ J²/(2mp) (1+2J/(3mp)).

In BRIDGE (1) retain T in the exponent in addition to the startup
integral I/p, I=∫₀ᴸ g/(p−g). Since exp(t)≥1+t,

    Δ ≥ (1+1/q)Y(1)−(1+1/p)barY(1)
      ≥ barX [r+(1+1/q)(I+pT)],

where barX=barY(1)/p≥exp(k') and r=p/q−1. The tail and I have
disjoint interiors. live_gap.py replaces only the old constant
J²/(2Np) in the integral RHS by the new lower bound on (1+1/q)pT.
It uses J lower, P=p upper, qhi=q upper and downward products and
quotients. The separate base error estimate is unchanged.

Run python3 -B verify_live_gap.py for a rational regression.

Here l≥1 because the inactive prefix includes the first positive
rank. COUPLED_PRICE, Matching the coordinates, proves that c_l
corresponds to level d. For the guarded tests, projected_mass.py
consumes the exact output of strengthen(), checking that the tail
expression occurs once in each generated engine before replacing it.
See PROJECTED_MASS for the alternative combined estimate.
