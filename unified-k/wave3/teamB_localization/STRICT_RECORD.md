# No strict first positive record at an inactive attaining seller

Assume k≥8 and the attaining hypotheses of INACTIVE_BYPASS.
If the first high branch is inactive and Y₁≥max_{i>1}Y_i, then
equality holds. This leaves ties and bypasses open.

Suppose the inequality is strict. Use RECORD_CAP notation, with
H now the suffix nonroot weight and T the total nonroot weight.
Put A=RC/Q², j=e_J, y=Kj, v=1−b, r=1−√b, τ=u/(Rv).
In particular δ=KRb=B−1−R−a, e=a−RH, and τ>3/2
by ADAPTIVE_REINSERT. Here K is the actual odds, κ=91/20.

## Stationarity and the price equation

At active first leaves set Z=R−uℓ. Average over their parents
with probabilities wℓ/j, writing expectations as brackets.
INACTIVE_STATIONARY and the strict case of RECORD_GAP give

    A(1+T)=y[1−b〈(R/Z)²〉],
    T=H+(uj/R)〈R/Z〉,
    (1+u)y=2A(1+T)+R Σ_J w n₁.

The last identity is the only step needing a strict record.
Since n₁≥K−δR/Z² and n₁≥0, the right side lies between
(2+R)A(1+T) and 2A(1+T)+RKvH. Cauchy gives 〈ℓ〉≥j/H.
Writing s=uj/(RH) and w₀=1−s>0, Jensen gives

    T≥H+uj/(Rw₀),   b≤w₀²[1−A(1+T)/y],
    T−H ≤ min(uy/δ, u√(y(y−A(1+T))/b)/(KR)).

For the upper bounds use Z>Rb and Cauchy respectively.
Also 〈ℓ〉≤x=(R/u)(1−√(b/[1−A(1+T)/y])) by Jensen.
With m=min(1,x), the suffix sum of wℓ/(R+ℓ) is at least

    loss = j[1/(R+m)−1/(R+1)]+e/(R+1).

Indeed apply convexity of the reciprocal on J and ℓ≤1 elsewhere.
The radial argument of RECORD_MASS before replacing T by H
therefore yields

    C/Q²+(C/Q²−1)T ≤ Kb(H−loss)+uy/R,

since every suffix denominator is at least R+ℓ.

## Gain and weight tests

Let G be the weighted sum of suffix denominators. By the gain
argument in RECORD_CAP, retaining FIRST_GLOBAL's integral,

    G ≤ t+∫₀ᵗ p²/[2(R+p)] dp ≤ t+t²/4−3Rt²/[4(3R+2t)].

For the second inequality apply Jensen to 1/(R+p) with density
2p/t². First leaves contribute uj to the full gain, so
B+δT=KG+uy. In particular KR≥R(B+δT)/(G+ue).
Replacing K by κ in B=K(G−RbT)+uy is valid since
B>1 and uy≤(13/50)κ(14/25)<1.

Use RECORD_CAP's H≥a/(R+1+a/2−a/t). Also for M=R+shift,
s₀=shift²/(R+2 shift), DEEP_WEIGHT in suffix units gives

    H≥log(1+a/(R+s₀))−(t−a)/M².

Here the first-level gains are a_i y_i, the denominator is at
most R plus preceding gains plus 1−y_i, and the product bound
uses n[(1+x)^(1/n)−1]≥log(1+x). Use three positive terms of
2 atanh(x/(2+x)) to bound log(1+x) below.

## Two reinsertion estimates

RECORD_REINSERT gives H≥1+e+λ(1+H). In the same comparison
the old total leaf contribution divided by KR is at most
(uj/R)(1−b/w₀) by Jensen. Consequently

    uy(1−b/w₀) ≥ KR [r²(1+j)+C(u−Rr)(1+H)/(KQ)].

For the adaptive comparison take k'=τ/(2τ−1), p=Rvk',
d=u−p, L'=R(τ−vk'). The algebra in ADAPTIVE_REINSERT through
its stationary cancellation holds for every τ>1, since
active parents have ℓ<1/τ. Retaining the ratio there gives

    [1+v/(1+3b)]/[4(τ−1)] ≤ L' B(d)/K
       ≤ e + A [u b(1+T)/v−Q]/[K(Q+d)].

Indeed the lower factor before weakening is
(τ−vk')/[τ(1−vk')]=1+v(τ−1)/[(2−v)τ−1],
increasing in τ and evaluated at 3/2. For the upper bound
use L'−d=ub/v. Dropping the negative term and using
A(1+T)≤Ke gives cap=e(1+ub/(Qv)). When the bracket is
negative also use cap2=e+A[ub(1+T)/v−Q]/κ since Q+d≤1.
Each positive cap U forces b≥1−u/[R(1+(1+v/(1+3b))/(4U))].

## Verification

Run clang++ -std=c++17 -O3 -ffp-contract=off verify_strict.cpp
-o /tmp/bstrict && /tmp/bstrict. PASS 3152895.

Coordinates are t,c,u,H. Use RECORD_MASS, RECORD_REINSERT
and INACTIVE_BYPASS for 9/40<t<14/25, c<3/25, u<13/50,
H>1. Also c>h≥t²/(2κ) and QUADRATIC gives
H≤κt/(4h)≤κ²/(2t)<128. Endpoints are widened dyadics.
The degree-ten exponential has remainder below 10⁻⁹ on
[0,9/16] by geometric tail comparison. Use the same padded
binary64 primitives as THREE_LIVE. Every division checks its
denominator and unresolved boxes exit unsuccessfully.

Code K is κ. Only lower d (δ), lower b, upper e, lower y and
upper Y (both bounding Kj), lower total (T), upper ymax (T)
and lower kr (KR) are used. The initial lower d uses increasing
exp(t)−1−t at the left endpoint. The first price inequality
initializes y, then six passes refine these one-sided bounds.
The variable bh bounds b above using lower s, lower T and upper
Y. The old upper r remains valid after b increases. The two
cap substitutions use upper bh in v/(1+3b), giving a lower
numerator. The test for loss recomputes the upper bound for
1−A(1+T)/y after Y changes. A zero lower u skips the loss
improvement. All shifts in the log test are merely nonnegative
binary64 choices. The check needs no limiting convergence.

Combined with FIRST_GLOBAL, this rules out Y₁>max_{i>1}Y_i
for every attaining seller in the stated k≥8 setting without
an activation restriction. It does not rule out a shared
maximum or a strictly higher later bid.

A replay using nextafter toward each infinity for lo and hi
respectively also visited 3152895 boxes and passed.

## Details of normalization and strict signs

The lower endpoint follows from h≥t²/(2κ)>(9/40)²/(2κ)>1/200.
QUADRATIC's nonroot weight is T here, so its upper bound applies
to H≤T. In the adaptive comparison the total weight is likewise T.
On J, uℓ/R<1−b, hence s≤sup_J uℓ/R<1−b and w₀>0.
Also u>3R(1−b)/2>Rr, so dropping 1/(1−Rr) weakens the cost.

For DEEP_WEIGHT divide first-level gains and denominators by
1−c in F₁ units. With z_i=a_i y_i and p_i the preceding sum
of z_i, the denominator is at most R+p_i+1−y_i. The penalty
numerator is bounded by Σ z_i(1−y_i)≤Σ a_i−a≤t−a.
This gives the shifted estimate directly in suffix units.
