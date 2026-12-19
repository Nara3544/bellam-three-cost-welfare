# Uniform separation of a dead first block

Use INACTIVE_MASS and the same notation with l>0. In units
where the high buyer equals one, the following hold:

    c₁−h > 1/5000,     F_l−q > 1/6500.

Indeed write W=Kz−dH. Rearrange (1) of INACTIVE_MASS to get

    (c₁−h)[W−hC(1+H)] ≥ h² C(1+H).

The bracket must be positive. At the high buyer the maximum
positive-cost bid profit is P=F_l(1−c_l). Inactivity implies
P≥q(1−h), since otherwise a reserve just above h and below
c₁ would strictly beat that profit. Thus c₁−h≤(1−Q)(1−h),
and F_l−q≥(c₁−h)/(C(1−h)).

For the exact check use t=log C<log 3<11/10 by q>1/3
(the degree-five exponential at 11/10 exceeds 3).
Since z≤t(1−c₁), d≥exp(t)−1−t+th, while d=KQh.
Consequently h≥(exp(t)−1−t)/(91/20−t). Use its lower
endpoint, z≤t(1−h), and (2) of INACTIVE_MASS with Q
increased to one and μ dropped. This bounds H below without
introducing a box dimension for c₁. The remaining bounds in
verify_inactive_gap.py are direct interval substitutions.
Run python3 -B verify_inactive_gap.py: PASS 22519, PASS gap 71.

## Price and level coordinates

The interval (h,c₁) contains no contact of the high profit
profile. Its length in the level coordinate E is q(c₁−h)>1/15000.
In the projection of continuous/global/LEVEL §1, rescaled to
high value one and starting at E(h), this alone forces a mean
decrease exceeding 1/300000000. Indeed x=1/q there, while
the projected inverse slope starts at most at 1/q and evolves
as exp(−s/P) times its initial value at level distance s, since
the profit envelope is constant. As P≤1 and 0≤s≤1, the slope
gap is at least s/(2q) by 1−exp(−s)≥s/2. Integrating gives
at least q(c₁−h)²/4 > 1/300000000. Elsewhere the slope gap
is nonnegative by the level projection identity, including
the constant extension below E(h). This geometric bound alone
does not compare welfare after projection or preserve support size.
