# An explicit threshold for no skipped seller atoms

Under SHORT_STARTUP and the model of continuous/rate/CONTACT,
every attaining canonical one-high seller has all positive
atoms at suffix contacts for k≥10²⁹+1. This very conservative
bound is for contact only. Strict decreases between consecutive
contact profits remain possible in this argument.

## 1. A finite buyer tail bound

Normalize the high value to one with unit weight, write B for
total low weight, T for the seller top, q for seller mass at zero,
M for mean cost, h=M/(Kq) for activation, and
w(s)=∫(v−s)₊ dM_buyer(v) including the high atom.
Whenever full activation holds and k≥8, we have

    w(s) ≤ 1.9(1−s) for h≤s≤1.

Rank-one activation means h<θ₁(1)≤c₁. Hence F(h)=q,
and at h the high buyer posts h, since some reserve above h
misses rank one and lowering that reserve increases the
profit of posting while leaving all positive bids at costs
unchanged. Thus q(1−h)≥1−T and q≥1−T≥λ≥1/6 by RATE
and K≤91/20.

The ratio is nonincreasing and the top deletion estimate
in continuous/RATE §1 gives (1+B)T≤K(1−T). Thus
w(0)≤1+BT≤(1+K)(1−T)≤(1+K)q by the high contact at h.
For another bound, at reserve h all lows are open, since the
retained scores are positive. Posting profit plus seller surplus
at least E(h) gives

    q w(h) + (1+B)qh ≤ 1−M

by the aggregate gains bound of BRIDGE §1. For x≥h, the high
contact at h implies F(x)≤min(1,q(1−h)/(1−x)). Integrating
from h gives 1−M−qh≤q(1−h)(1+log(1/q)).
Since B≥w(h)/(1−h)−1, this gives the upper ratio
1+(1−h)log(1/q). Also F(x)≤min(1,q/(1−x)) everywhere,
so h≥(1−q−q log(1/q))/(Kq). The rational checker below
takes the better bound over q, using K≤91/20. For q≤1/3
the first alone suffices.

## 2. All physical holes are short

Write δ=K−A as in SHORT_STARTUP. Its rounding proof gives
δ≤14/(k−1) for the present k, since the same mesh estimates
hold for every larger n=k−1. Use the activation-level scaling
of EFFECTIVE_STARTUP, with scaled high H=S+K, 1<S<54.
All holes have left contacts at or above activation. Indeed
below activation the high posts, and full activation keeps
the zero group winning strictly past activation. BRIDGE (2)
and SHORT_STARTUP §2 give

    ∫ B_*(z) D(z) dz ≤ J_bar−H/K ≤ 9δ.

For a hole (a,d) in level coordinates, BRIDGE §3 gives
B_*≥(d−z)−β(z−a) with β replaceable by the low integral
Z_a there. By BRIDGE (1) its kernel at a is bounded above
by the original relative excess (v−s)₊/(1−s) at the physical
left contact s in unit-high prices. Hence Z_a≤0.9 by §1.
If a²−a≤2p, p=P(a), the density D is nonincreasing on the
hole by LEVEL §4, and this suffices. Otherwise the first
moment about a is at most twice the moment about d, and
Z_a≤G(a)/(a+p)<0.45. For the strict bound set r=p/a.
If G(a)/(a+p)≥b=0.45, LEVEL (3) and exp(x)≥1+x+x²/2 give

    K ≥ (1+2r)(1+r)[b/r + b²(1+1/r)²/2] > 91/20.

The last inequality uses the rational grid below on [0.01,10],
and just the square term outside. Thus in either case the hole
contributes at least (d−a)²/(20·54²), since D≥1/54².
Contacts contribute nonnegatively. A hole of physical length
L in unit-high prices has d−a≥HqL≥L/6, using RATE §1.
Therefore L²≤36·20·54²·9δ<10⁻²⁰. Put e=10⁻¹⁰.

## 3. The comparison seller has a strictly increasing prefix

Apply the transport of CONTACT §3 to every hole, deleting none.
The new seller X preserves the masses and moves every cost
down by at most e. Every positive cost after transport lies
strictly above h, and X has ordered high profits. The new
activation h_X≤h is M_X/(qK), with M_X≥M−e>1/16 since
M=K/H>4/59. On its active interval E_X≥M_X/K>1/80.
Write P for the probability prefix at γ_k for X through one.
Use CONTACT (1)–(2), writing z_i for transported nodes, u_i
for their masses and β_i=u_i/X(z_i−). By the cell construction
β_i=(z_i−z_{i−1})/(1−z_i)≤6e with the previous **cell**
node (left endpoint for the first). Each cell has total
mass at most 6e by the same endpoint formula.

The raw recursion with zero below h_X is continuous and
piecewise Lipschitz by induction across costs, since each
cutoff t_i(v)=z_i−β_i(v−z_i) is no larger than z_i.
Its values are nonnegative and bounded by the canonical
prefix, hence by one by finite optimality. At a.e. active v,

    E_X P' = (γ_k−P)X + Σ u_i P(t_i)
                  − Σ u_i(v−z_i)β_i P'(t_i),

where here P denotes the raw solution and sums run over
positive costs below v. Inductively earlier slopes lie in
[0,80]. The first two terms together are ≤X, since
P(t_i)≤P(v) once monotonicity holds. We first prove positivity on
the current segment and only then use this upper bound.

For the lower bound the first two terms together are at
least λ M_X X/E_X. Indeed substitute the raw equation and
use the nonpositive covariance of v−z_i and P(t_i) under
the masses through v, including score zero at cost zero.
The t_i are ordered, and only earlier monotonicity is used.
The last term after division by E_X costs at most 480e.
Thus P'≥(1/6)(1/16)(1/6)−480e>1/1000. Now monotonicity
on the segment gives the upper bound P'≤X/E_X≤80
and proves agreement with the running envelope. The chain
rule holds a.e. since the cutoff maps have nonzero slope.

On a single cell the essential oscillation of P' is ≤20000e.
Indeed the numerator before the derivative correction varies
by at most 80e+6e+6e+480e² by the Lipschitz bound on P,
the cell mass bound twice, and motion of common cutoffs.
Its quotient varies by at most 80 times this bound plus
80·81e, since E_X varies by ≤e and the quotient is ≤81.
The derivative correction lies in [0,480e].

## 4. Each nonsingleton cell strictly improves the comparison

Use CONTACT (3) with the original buyer and the ordered
comparison seller. Retain dP below T and put the remaining
probability at the common top T. Both CDFs equal one there,
all low values are at most T, and padding there gives efficient
high trade as in CONTACT §2. Its proof needs only the two feasibility
signs and integration by parts. Set d=1−l for a cell with
physical left price l, and p the essential infimum of P'
on it. Use A_* and S_* of CONTACT §4, so 0≤A_*≤S_*
and S_*>0 exactly for nonsingletons. The integral term
is at least −1.9d(p+20000e)A_* by §1, since D_{k,P}≥0
by P≤1. The high correction is at least

    (d−e)p(A_*+S_*) − 80e A_*,

by the cutoff comparison of CONTACT §4. The low correction
is at least −21000e·0.9d A_*. In fact for the function T(x)
of that section the absolute derivative is bounded by

    (v−x)₊ [2·80β_i+20000e] ≤ 21000e (v−l)₊

using §3 for both arguments in the cell. Integrate against
the low buyers using §1. Since d≥1/6 the total is at least

    d S_* [0.1p − (3·80·6 + 1.9·20000 + 0.9·21000)e] > 0

if S_*>0. Singletons contribute nonnegatively. This contradicts
CONTACT (3) unless every hole has just one atom. Each skipped
atom would lie strictly inside a hole ending at a later atom.
This proves the claim.

## Reproduction and limitations

Run python3 -B verify_contact_constants.py. The script uses
an upper enclosure for log(1/q) by comparing a positive
Taylor sum with 1/q, and exact rational interval endpoints.
It checks the scalar inequalities, not the underlying analytic
theorems. The constant 10²⁹+1 is not optimized. This gives
no effective threshold for equality of consecutive profits.
