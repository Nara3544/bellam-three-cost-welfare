# An effective exclusion of inactive first high branches

**Claim conditional on the repository's unrestricted theorem and
its auxiliary certificates.** Put A=Γ/(1−Γ), K=γ_k/(1−γ_k).
For k≥8, if K−A≤10⁻⁶, every attaining canonical one-high
seller has full high activation. In particular this holds for
k≥225,000,001. This is only the activation step of H4.

Use continuous/global/{README,FAMILY,BRIDGE,LEVEL,S54,PROJECTED,
STARTUP} and continuous/{ADJACENT,RATE-UPPER}, relative to
the repository root. Write δ=K−A≥0. FAMILY gives 4<A and
K≤A+10⁻⁶<501/124<4.05.

## 1. A long first hole in surplus coordinates

Suppose the first high branch is inactive. Initially normalize
the high value to one. Use LIVE_BLOCK notation q=f₀, h=M/(qK),
c=c₁>h, C=1/F_l, z≤log C. Now scale prices by 1/(qh), so
the mean becomes K, the activation level is 1, the new high
value is H=1/(qh), and S=H−K. The upper level proof S54 gives
1<S<54 with K in place of its A. Indeed ADJACENT §2 gives the
same binding high test and positive pad, and the rest of S54
uses only that test, the inverse-slope budget S+K and K≤501/124.
In particular h≥1/H>1/59.

Write H_w for total nonroot weight. QUADRATIC implies

    h C(1+H_w) / (Kz) ≤ (h/c)(1−h/c) ≤ (c−h)/h.

As C/log C≥e>8/3, the right side exceeds 1/100.
In the scaled coordinates E(c_scaled)=c/h, since only the
zero cost has positive gain there. The high profit from the
first positive record l dominates the zero-group reserve at
activation by inactivity. For every reserve strictly between
activation and that record cost it strictly beats posting:
below c this follows by strict decrease of zero-group profit,
and from c onward by minimality of the first record index.
Thus there is a hole ending at level d=E(cost_l_scaled), with

    L=d−1 ≥ (c−h)/h > 1/100.

If activation itself is a contact, count the open hole (1,d)
as the startup hole and omit its singleton left endpoint.
All lows have levels strictly greater than 1 by the retained
positive-score construction and LIVE_BLOCK. Hence the limit
from **above** 1 in BRIDGE §5 counts every low, gives high
gain d+p, and has the same low gain lower bound by posting
(the original zero atom is constant near activation).
The canonical prefix has no atom at 1. Thus the high loss
bound J≥H/(K+1) also holds in the equality case r=0.

## 2. Where finite optimality suffices

Use BRIDGE notation and replace its original odds by K.
ADJACENT §2 supplies the canonical high equality. The one-high
worst buyer has a positive pad at the top seller cost and
attains the target in aggregate there by averaging. Thus
aggregate realized gains at every reserve are at most S
when root mass is one. This proves the inputs to BRIDGE
§§1–3, including the signed pad identity (2), with K.
Ordinary holes after d use LEVEL §4 with K<4.1. Equations
(5)–(10) of BRIDGE use the same inputs and geometry, with
the endpoint convention proved above. In particular p≤43.

The projected mean is K−Δ. We need Δ≥δ before invoking
global feasibility at odds A. On the first 1/100 of the
hole the original inverse slope is constant, at least the
initial projected slope, which itself is ≥1. The projected
slope decays as exp(−s/p) there. Everywhere else the original
slope dominates by LEVEL §1, including the constant extension
below activation. Consequently

    Δ ≥ ∫₀^{1/100} (1−exp(−s/p)) ds
      ≥ ∫₀^{1/100} s/44 ds > 10⁻⁶.

Here 1−exp(−s/p)≥s/(p+s). The projected mean is positive
by the same zero-shade contradiction as BRIDGE §1.

## 3. Charging the change of odds

Use BRIDGE §4 on the projected posting seller with global
odds A. Its activation is now (K−Δ)/A≤1. The exact same
density calculation gives, writing k' = G(1)/p,

    J_bar ≤ 1+S/A − [(1+pk'/(1+p))/A] (Δ−δ).

Only this use of feasibility involves a seller outside the
finite support budget. With μ_b=(1+pk'/(1+p))/4.05<1
(k'<1.63), the preceding estimate implies

    J_bar + μ_b Δ ≤ 1+S/K+(54/16+1)δ.

For every optional price/error row of PROJECTED apply it
directly at K≤501/124 and Δ=K−projected mean. Thus (11)
of BRIDGE holds for every available choice with error enlarged
by 6·10⁻⁶. The left side of (12) must therefore be at least
−6·10⁻⁶ for every choice. The checker below contradicts this.

## 4. Explicit support threshold

Use RATE-UPPER with n=10¹⁰ and the FAMILY minimizer normalized
by its highest buyer. Its zero mass is greater than 1/2
since the unscaled high H₀ exceeds 2 and the first flat
interval ends at w>0. Before scaling, the CDF at 1/4 is
(H₀−1)/(H₀−1/4)<0.7 by FAMILY. Thus the normalized benchmark
D is at least the seller mean, greater than 0.3/(4·2.121)>0.03.
RATE-UPPER's coupling error is at most 3/n, so

    γ_{2n}−Γ ≤ 7/(0.03n−3).

For k≥2n monotonicity gives the same bound. The odds change
is this difference divided by (1−Γ)(1−γ_k), whose denominator
exceeds 1/26 by Γ<0.801504. Hence δ<10⁻⁶ as required.

### A shorter approximation tailored to the Bellam seller

The following improves the preceding generic estimate. Use the
unscaled FAMILY seller with top 1 and high H₀. Round costs up
to multiples of 1/n, leaving zero fixed. Keep the minimizing
buyer law unchanged. The new CDF equals the original at each
grid point. For any reserve R<1 and open buyer v≤H₀, put
s=ceil(nR)/n. The selected bid has acceptance at most F(s). Indeed if s<v, posting s attains
the original profit there, and original posting profits are
nonincreasing in price up to v for this seller. Rounded profits
above s can only be smaller or equal. Adverse ties choose the
lowest acceptance. If s≥v the bound is immediate. Thus the
rounded trade probability is at most F(s), compared to F(R)
for the original posting choice. For R≥1 the two trade sets
coincide; shutdown is unchanged.

Under the same original seller draw, newly trading types are
contained in (R,s]. Their welfare gain is at most H₀−R each.
With b=max(R,w), if s>b their aggregate contribution is at most

    (H₀−R)[F(s)−F(R)]
      ≤ (H₀−1)(s−R)/(H₀−s) ≤ 1/n.

The first inequality follows by replacing the flat portion
with the continuation of (H₀−1)/(H₀−R) down to R, which
only decreases the subtracted CDF. For s≤b the contribution
is zero. On all remaining draws welfare rises by at most 1/n
since cost increases by at most that much, including when an
old trade disappears. The benchmark can only increase and
its old value is at least the mean cost,

    D ≥ ∫₀¹ (1−s)/(H₀−s) ds ≥ 1/(2H₀).

Hence γ_{n+1}−Γ≤4H₀/n. With n=225,000,000 the same odds
conversion gives δ<10⁻⁶. This construction uses the adverse
tie convention throughout.

## 5. Reproduction

Run python3 -B verify_effective_startup.py and separately
python3 -B verify_effective_startup.py --python. The wrapper
checks the scalar constants and makes three substitutions
in temporary copies of the two STARTUP implementations.
It restricts L to [0.01,20], disables all fast acceptances
that had no explicit margin, and subtracts 6000 fixed-point
units from the integral comparison's right side. The domain
cuts are unchanged. The subtracted quantity is 6000/10⁹.
As in STARTUP a nonpositive right side cannot pass that test.
No original unrestricted certificates are modified.

## 6. Uniform hazard and high-profit bounds after activation

At the same odds threshold all positive costs are above activation:
the first high cutoff is at most c₁ and the envelope up to c₁
is positive only for v>M/(qK). In fact the high posts at activation,
since a positive first score requires a reserve above activation
where rank one is missed. Thus only ordinary holes occur. Applying
BRIDGE (2)–(3) gives J_bar≥1+S/K. If Δ≥δ use the global comparison
in §3 with coefficient at least 1/A. If Δ<δ the next bound holds
directly. In either case

    Δ ≤ (1+S/K)δ < 14.5 δ

for positive δ (use a weak inequality when δ=0).

For any level z in [1,E(top)] put e=1−bar_x(z)/x(z−), using
the left inverse slope of the original seller. We have 0≤e<1.
On this interval P≥H−top≥H/(K+1)>1 by RATE §1 and S>1.
Thus the projected inverse slope grows backwards at log rate
at most one, also on its constant extension below 1. For 0≤s≤e,

    x(z−s)−bar_x(z−s) ≥ x(z−)[1−(1−e)exp(s)]
                      ≥ x(z−)(e−s)

almost everywhere, using exp(s)≤1/(1−s). Integrating and
using nonnegativity elsewhere gives Δ≥e²/2. At a seller atom
bar_x(z)≤x(z)=1/F_i, hence a_i=f_i/F_i≤e. Also
bar_x(z)/x(z−)≤P₀(z−)/P(z) by LEVEL §1. Therefore

    max_i a_i ≤ √(29δ),
    1−P₀(z−)/P(z) ≤ √(29δ).

The maximum is over positive costs. These are absolute bounds
on individual hazards and relative shortfalls from the suffix
profit maximum. They do not bound the total decline in that
maximum between the first and last costs. In particular the
ordered-strip hypothesis of UNIFORM does not yet follow.


Both implementations returned PASS with identical box counts
57141, 36725, 74557, 12649, 15605, 29257, 50403, 60201, 71499
in the nine bands in increasing order. The integer Python replay
reported maximum scaled sum 2650822658103. This cross-check
concerns the numerical margin, not an independent review of
the finite reduction.
