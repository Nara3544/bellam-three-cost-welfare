# Charging the first level of the buyer tree in the startup integral

Assume TANGENT_PRICE's hypotheses, with 259≤k≤300.
The first-level correction below is independent of k.

## A smaller low deficit

Use the finite worst buyer obtained by the frozen tree, with
one unit high. Nonroot occurrences, including repeats, are
the low measure ν of BRIDGE, with total mass H (FINITE_GAP).
Use q=p/(1+r) for the activation profit in this section.
Extend the projected kernel K(z,u) by zero at u≤z. Put
Z(s)=∫K(1+s,u)dν(u). Then by BRIDGE §5 and H≥M,

    Z(0) ≤ (J−H)/q ≤ B₀=(J_hi−M)₊/q_lo.

Take M to be the larger of the band floor and the box lower
bound on H. Every first-level occurrence has value at least
c₁ by THREE_LIVE, hence level at least 1+x₀, where x₀ is the
iterated lower bound of TANGENT_PRICE. Their mass is at least W.
For 0≤s≤L put a=min(s,x₀). Since the projected profit is p
on this interval, every such occurrence satisfies

    K(1,u)−K(1+s,u) ≥ (exp(a/p)−1)(1−K(1,u)).

Indeed use monotonicity to stop at a, then the exponential
ratio of barred Y at levels 1 and 1+a. This includes u=1+a
since the kernel there is zero. Other occurrences contribute
nonnegative differences. The first-level integral of 1−K(1,u)
is at least (W−B₀)₊. Consequently, with P the upper p,

    Z(s) ≤ B₀ − min(s,x₀)(W−B₀)₊/P.

BRIDGE (6) bounds the aggregate low deficit by g(1+s) Z(s).
Thus in FINITE_GAP's second cell bound replace the slope by
this last upper bound, using the cell lower s. The subtraction
is rounded down. The coefficient of g after charging the price
is floored at zero before multiplying by the cap on mean g.
Both integral implementations reset the three box bounds before
every box's tests. If L_hi>1 they retain the band floor and
zero W and x₀. Recursive visits occur after the integrals.

## Finite corrections and shared parameters

Let n=300, κ=4.052, B=1+κ, A₀=4.037. FAMILY implies A>A₀
and K≥A. For the HARMONIC bounds j,j₀, the AM-GM form with
at most n terms allows replacing a logarithmic lower bound v
by v+v²/(2n), since m(exp(v/m)−1)≥v+v²/(2n) for m≤n.
For the score budget subtract z_lo²/(2n) in addition to the
unused-gain debit. Indeed log C=Σ−log(1−a_i)≥Σa_i+Σa_i²/2
over live hazards and Σa_i≥z. This first bounds the full
hazard sum, before deducting unused gain as in HARMONIC.

In COUPLED_PRICE use A₀ in place of 4 in the lower C/Q
and j bounds. Strengthen the upper C using the minimum of

    (S_hi+κ)(1−h_lo)/(p_lo+L_lo),
    max_t [B+t(1+k'_hi)]/(1+t+L_lo),

and its old bound. The first follows from (p+L)y≤1−h.
Likewise C/Q=(S+K)h is at least

    min_t [1+A₀+t(1+k'_lo)](1+r_lo)/(t+1+r_lo).

Both extrema need just t=p_lo,P since the ratios are linear
fractional with positive denominators. These changes avoid
using inconsistent endpoints for p in the same ratio.

## Numerical parameters and proof dependencies

The 258-positive-cost chord excess is ≥14369031/10¹² for
e=.014, giving K<κ. Apply UPPER406. BRIDGE uses 4.06 as its
outer budget. The same rectangle works since exp(1.63)>5.06,
1/4.06>.24, 5.06/(4.06·1.63−1)>.8, 53/(1+1/4.06)<43,
r≤4.06 and 2·43·4.06<400. The ordinary-hole bound uses
4.1 as before. The increased divisor in the base prices only
weakens them. At κ the optional errors are .047, .052, .038,
.028, .020, then zero. The minimum PROJECTED margin is
166619419/10¹². Below 24 use .060 below 20 and .0366 above
20, reduced to .036 at r_lo≥.0106 where Δ≥δ. The omitted
shift losses for S≤30 and S≤24 are at most .0385 and .035.

For 24≤S≤30 use FINITE_PRICE's local error with S_hi/A₀²
in place of S_hi/16 since Sδ/(AK)≤S_hi δ/A₀². Replace 1.10
by the maximum of the chosen price and

    [1+log(1+g)+((g+2)log(1+g)−2g)/max(12,p_lo)+.0385]/A₀,

where g=min(11,P k'_hi). This is SHIFT_PRICE's increasing
bound evaluated on the box. Use MOMENT_PRICE's lower Δ with
u=.135, J_lo, n, lower r and k', upper p. The separate tail
debit in BRIDGE (12) still uses only J_lo²/(2nP) beside r.

## Replay

    python3 -B verify_upper406.py
    python3 -B verify_window.py
    python3 -B verify_window.py --python

The wrapper instantiates verify_cap4050 and verify_tangent_price
in memory. Startup box counts in band order are

    4977 7961 202405 165579 23703 13721 13773 17139 20949
