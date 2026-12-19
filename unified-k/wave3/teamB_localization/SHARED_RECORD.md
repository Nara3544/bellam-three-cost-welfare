# Finite suffix corrections for an inactive weak first record

Under INACTIVE_STATIONARY with k=8, an attaining seller must satisfy

    45/128 < log(1/F₁) < 13/32.

This is a necessary condition only. Use STRICT_RECORD symbols.
Drop the upper price test. RECORD_PRICE (1) retains the lower
bound (1+u)y≥(2+R)A(1+T) even at ties, since the additional
parents at c have nonnegative scores. All other steps there
use only weak records.

## Finite gain

Write N=k−2, S=Σ a_i over suffix hazards. By AM-GM on 1−a_i,

    a ≤ S ≤ N(1−exp(−t/N)) ≤ L=t−t²/(2N)+t³/(6N²).

Use L instead of t as upper bound on a and S, retaining exp(t)
for C. This adds t−L to the initial lower bound on δ.
In FIRST_GLOBAL's gain proof, the quadratic numerator at a
root child is the sum of pair products of preceding hazards
(LAST-SPLIT §2). For preceding sum p this is at most
α p²/2, α=(N−2)/(N−1), by Cauchy on at most N−1 entries.
Thus G≤S+α Σ a_i p²/[2(R+p)]. Integrating as in STRICT_RECORD
gives the first code bound at L. Alternatively p/(R+p)≤L/(R+L)
and Σ a_i p≤(N−1)L²/(2N), giving the second bound.
Likewise in RECORD_CAP's first-level weight bound the preceding
gain product sum is at most (N−1)a²/(2N). Hence

    H ≥ a/[R+1+(N−1)a/(2N)−a/L].

## A lower bound with a finite left rectangle error

Let z_i=a_i y_i and P_i be the preceding sum of z. For any
s≥0 with s²≥2(L−a) and s≤a put M=R+s. Define f(x) as
the minimum of 1/(x+d)+d/M² over d≥0. Then f(x)=(2M−x)/M²
below M and 1/x above. By STRICT_RECORD's normalization,

    H ≥ Σ z_i f(R+P_i) − (L−a)/M².

Set g=√(−f'), which is nonincreasing. On a rectangle [l,r]
the excess over the integral equals the integral over
l≤x≤y≤r of g(x)², at least that of g(x)g(y), thus at least
one half the squared integral of g. Summing and using Cauchy
gives a total correction of at least I²/(2N), where

    I = ∫₀ᵃ g(R+p) dp = s/M + log((R+a)/M).

The integral of f over the same interval equals I+s²/(2M²).
Consequently H≥I+I²/(2N). The checker rounds s upward using
upper L and lower a, skips when s exceeds lower a, and uses
four positive terms of the atanh series for the log.

## Verification

Use the conventions and compilation flags of STRICT_RECORD with
verify_shared.cpp. The fifth coordinate is y=Kj≤κt<3. Cover
both closed outer intervals in t. Upper dh follows from
δT=KG+uy−B, giving a lower bound on a=B−1−R−δ.
Conversely lower δ bounds e=a−RH above. Jensen gives
B+δH≤KG+uy(1−b/w₀) by the lower bound on T−H.
In cap2 retain j≤min(e,Y/K) from ADAPTIVE_REINSERT before
replacing j by e. The final update to upper Y uses
uj/(RH)≤1−√(b/[1−A(1+T)/y]) from STRICT_RECORD.

The remaining open interval includes t=3/8 where the relaxed
box tests alone did not resolve all boxes. No seller is inferred.

Both the padded build and the nextafter replay returned PASS 1035406.
