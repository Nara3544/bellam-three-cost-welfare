# Bounds using just the live high branches

Take an attaining seller as in TERMINAL_GLOBAL, k≥8. No activation
or ordering hypothesis is imposed. Write l for the last inactive
high rank (zero if none), F=F_l, Q=q/F, C=1/F,
μ=Σ_{i≤l} fᵢ cᵢ/F, z=Σ_{i>l} fᵢ(1−cᵢ)/F, d=M/F=C−1−z+μ.
Let U=θ_m(1), D=E(U)/F, and use H from TERMINAL_GLOBAL.

If l>0 put h=M/(qK). Then h<c₁ by INACTIVE_TRANSFER.
Below and at c₁ there are no positive-cost gains, so the
canonical formula is n(v)=max(0,K−M/(qv)) for 0<v≤c₁.
In particular n(c₁)>0. Above c₁ monotonicity keeps n positive.
Consequently the inactive ranks form exactly the first high
record block: a reserve c₁ yields positive envelope score, and
at c₁ the smallest maximizing cost index l' has all ranks through
l' covered, with every higher rank missed. Below c₁ only the
zero-cost group can displace this bid, hence all these first
l' cutoffs coincide with the first one, which has zero score
by hypothesis. Every later cutoff is at least c₁ and hence
has positive score. Thus l=l'. In particular c_l is a high
contact. At reserve c_l it still wins, so every live high bid
profit divided by F is at most 1−c_l. With a=Σ_{i>l} fᵢ/Fᵢ,

    C≥exp(a),  z≤(1−c_l)a,  C≤(K+1)z,
    (1−Q)h≤μ≤(1−Q)c_l,   d<KQ c₁.

The last inequality is for l>0 only. The first three also hold
for l=0 since θ₁(1)>0 then. In particular 1−c_l≥exp(1)/(K+1).

## Two moment bounds

Write L_v=E(v)/F and g_vi=fᵢ(v−cᵢ)₊/F. Every selected
nonroot value v is positive and at most U. The following hold:

    C+dH ≤ K D z/(Q U),                                       (1)
    C ≤ K D H − d Q U H²/z.                                   (2)

Indeed Σ w v≤z/Q by edge cancellation as in INACTIVE_TRANSFER.
Convexity and E(0)=0 give L_v≤Dv/U. Summing the frozen equations
L_v n_v=K L_v−d+Σg_vi n_child with weights w over nonroots gives
C=KΣw L_v−dH by cancellation. This proves (1).
Instead divide each equation by L_v before summing. Each child
of a nonroot then has coefficient w_child L_child/L_parent
on the right, at most w_child because values decrease. The
first-level sum Σ w n_v is at least C/D by high equality.
Consequently C/D≤KH−dΣ w/L_v. Cauchy gives
Σ w/L_v≥H²/(Σ w L_v)≥Q U H²/(Dz), proving (2).

The exact sum in (1) also gives C/D≤KH−KdH²/(C+dH)
by the same Cauchy argument. Multiplying by D(C+dH)/C gives
0<C≤(KD−d)H, proving KD>d and H≥C/(KD−d).
Changing normalization from q to F scales all edge gains,
denominators and mean by the same Q. Child weights are ratios
and scores are unchanged. The affine variation proving (2) in
INACTIVE_TRANSFER uses only positivity of retained arguments
and high equality, so applies also when l=0. In unnormalized
units its root derivative is 1 and each nonroot source is
1−q(K+1−n_v), yielding Σw(K+1−n_v)=(1+H)/q with 1/q=C/Q.
For the radial identity (2) in INACTIVE_TRANSFER the first-level
scores alone contribute at least C/D. Thus

    (K+1−C/Q)H ≥ C/Q+C/D.

These estimates remain valid for an arbitrary choice of maximizers.

## At least two high branches are live

Suppose only rank m is live. Put b=f_m. Then F=1−b,
C=1/(1−b), U=1−(1−c_m)/F by EXPOSURE, z=b(1−U),
D=U−μ. Set d₀=b²/(1−b)+bU, so d=d₀+μ. Necessarily

    μ≥d₀(1−Q)/((K+1)Q−1),   d<KQU,
    (K+1−C/Q)Kz ≥ d(C/Q+C/D).

The first bound uses μ≥(1−Q)h and the positive denominator
from radial stationarity. The second uses c₁≤U. The third
uses H≤z/(Qh)=Kz/d by cancellation, since every selected
value exceeds h by the minimum-value argument.

Finally n=n(U)=C/z≤K+1. At its selected maximizing value v,
all child scores are ≤n, so nQv+d≤K L_v. Convexity gives
L_v≤Dv/U, whence

    n Q U + d ≤ K D.

Run python3 -B verify_live.py (PASS 2549). The cube coordinates
are b,U,Q. Use K≤91/20 everywhere, C and d₀ at lower endpoints,
z at upper b and lower U, μ at lower d₀ and upper Q. The radial
test multiplies by z only when its coefficient is nonnegative
(otherwise rejection is automatic). All rejected boxes contradict
one of the displayed necessary conditions or the score ceiling.

## At least three high branches are live

Suppose exactly two are live. Write a=f_{m−1}/F_{m−1}, b=f_m,
y=F_{m−1}(1−c_{m−1})/F, x=(1−c_m)/F. EXPOSURE gives
0<x≤y, and the preceding contact implies y≤1−c_l.
Consequently the two cutoffs and denominators are

    V=1−y, U=1−(1−a)x, E=V−μ, D=1−x+ay−μ.

Indeed at V bidding the reserve matches the best live profit
and misses both, with the lower acceptance winning ties. Above
V no bid missing both can win. The top cutoff follows similarly.
Here C=1/((1−a)(1−b)), z=ay+bx, d₀=C−1−z, d=d₀+μ.
As before μ≥d₀(1−Q)/((K+1)Q−1), d<KQV since c₁≤V.
For either live cutoff T (also in the single-branch proof),
a selected maximizer v≤T satisfies n(v)=n(T): monotonicity
gives the upper bound and its raw score already equals n(T).
With n=n(V), N=n(U) the same convexity argument gives

    C=ay n+bx N,   n,N≤K+1,
    Qn≤K−(Kμ+d)/V,  QN≤K+[K(a(y−x)−μ)−d]/U.

In the radial test keep both first-level contributions separately:

    (K+1−C/Q)Kz ≥ d[C/Q+C/D+ay n(1/E−1/D)].

Run verify_two_live.cpp as in its first line. PASS 6436311.
Both hazards are below 7/8 since C≤1/q<K+1≤111/20 by
radial stationarity. Use the same interval arithmetic as in
verify_first_global.cpp, with no transcendental functions.
C and d₀ are bounded below via positive terms, z above. In
the two score ceilings first replace K by κ using positivity
of E and D, then use μ,d lower bounds. The signed correction
in the N ceiling uses interval division by U. If a divisor
touches zero, the corresponding ceiling is skipped. The radial
test uses ay n≥max(0,C−bx N) and the positive part of the
difference of reciprocal upper endpoints for E,D. This works
because the full expression is equivalently the sum of the two
nonnegative contributions divided by their respective denominators:
if the D upper endpoint is at least the E upper endpoint,
replace both denominators by their upper endpoints and minimize
over the contribution split. Otherwise use the D upper endpoint
for both, since true E≤true D. This gives exactly the positive
part rule. An uncertain sign of the divisor for μ forces further
subdivision. The width and node limits abort on failure.
