# Using the exact hazard deficit as a penalty

In the first-level estimate of SHARED_RECORD take any suffix
length N≥2, R>0, 0≤s≤a and M=R+s. No tie is needed initially.
Use x=R+P_i, d=1−y_i. Then z_i d/(1−d)=a_i−z_i exactly.
Consequently the first-level weight is at least the left sum
with widths z_i of

    f(x) = min_{0≤d<1} [1/(x+d) + d/((1−d)M²)]

minus (S−a)/M². Differentiating gives d=(M−x)₊/(1+M).
Above M we retain 1/x. Below M we obtain

    f(x) = ((1+M)²/(1+x)−1)/M²
         = (2M−x)/M² + (M−x)²/[M²(1+x)].

Thus the integral gains at least s³/[3M²(1+M)] relative to
SHARED_RECORD. Also g=√(−f′) equals (1+M)/(M(1+x)) below M
and 1/x above. It is nonincreasing and continuous, so the
left rectangle argument applies. Its integral gains at least
s²/[2M(1+M)] since g−1/M=(M−x)/(M(1+x)) below M.

With I=s/M+log((R+a)/M), the resulting bound is

    H ≥ I + [s²/2−(S−a)]/M² + s³/[3M²(1+M)]
          + [I+s²/(2M(1+M))]²/(2N) + (G−a)/(R+1+L).

The final term counts only deeper suffix weight: the first
level contributes a to G and every denominator is at most
R+1+a≤R+1+L. In particular the cubic improvement persists
even upon dropping the finite rectangle correction entirely.

At a shared maximum use FINITE_GAIN's first rectangle correction
with λ≤min(1,s²/[R(1+R)]), since 1/R−f(R)=s²/[R(1+R)M²].
The unused penalty for this rectangle is still (a₂−z₂)/M².
For N=6 on the central interval use the same completed square
as there. The checker uses G=(B+δT−uy)/K and a=B−1−R−δ
for the deeper term, flooring its lower bound at zero.

## Consequence for eight costs

Under the attaining hypotheses of INACTIVE_STATIONARY with k=8,
an inactive first high branch implies Y₁ < max_{i>1} Y_i.
Indeed STRICT_RECORD excludes a strict first maximum, SHARED_RECORD
restricts a shared maximum to the central interval, and the present
check excludes that closed interval. This leaves first-rank bypass
and the fully active case.

Run python3 -B verify_penalty.py for 16384 exact regression checks
of the scalar minorant. Compile verify_weighted.cpp as indicated
on its first line. The central run returned PASS 162769109.
The earlier verify_tied.cpp alone hit its width guard at
(.3781418800,.0388098452,.0285337456,1.9221555889,1.2855377197).

## Dependence on the shared maximum

The central check uses STRICT_RECORD first, so the hypothesis
of a weak first maximum forces a tie with a later positive rank.
Only then does FINITE_GAIN give the forced child at c and allow
the bonus. In code the bonus replaces the bracket containing
S−a, rather than being added to that bracket: s²/2≥L−a leaves
at least L−S before applying the completed square. Removing
the bonus did not certify the central interval (WEIGHTED_REVIEW).

For the deeper denominator bound, monotonicity of E gives
E(v)/(qx)≤E(1)/(qx). The zero and first atoms at one contribute
1/x+u=1+R, and all suffix atoms together contribute a. This
proves the bound even below cost steps or at a tied cutoff.
