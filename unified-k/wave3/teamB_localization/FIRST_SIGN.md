# First transverse derivative at every minimizing diagonal, k ≥ 8

Use FIRST_IDENTITY.md and the notation of continuous/rate/TRUE-RADIAL.md.
The conclusion is J₁ < 0, so −qxu J₁ > 0. This proves the sign directly,
without asserting the stronger sufficient condition in FIRST_IDENTITY.
Write κ=91/20, C=(1+r)/q, δ=C−1−r−A, R=r+u. We have K≤κ by the
k=8 witness and FAMILY-INTERIOR, δ<Kr, KG=C+δH, A<9/5 by UNIFORM.
Also A>1/4 since 1+A≤κ(A+A²/4) fails below or at 1/4 by convexity.
And 1+r≤κ(A+A²/4)/(1+A)<5 (the fraction increases up to A=2).

## Enclosing the tree

Let p be the sum of hazards preceding a rank. The root child at
that rank has weight aᵢ/(r+p). Every edge of the rank has weight
ratio at most this, since its child is at least the preceding cost
(with denominator at least r+p). Summing over descending subsets
and telescoping the product of 1+aᵢ/(r+p) gives H≤A/r. Further,

    L=u/r+log((r+A)/R) ≤ H,
    G ≤ g=A+∫_u^A p²/(2(r+p)) dp.

The first uses left rectangles. For the second use FAMILY-INTERIOR
§1's nᵢ₋₁(0)≤1+p²/(2(r+p)) and increasing integrand, omitting the
first zero summand. The integral is (A²−u²)/4−r(A−u)/2+r² log((r+A)/R)/2.

Take t≤exp(A−u)/(1−u), c≤(1+r)t and d≤(1+r)(t−1)−A.
For this paragraph one may replace d by the maximum with A²/2
provided t is taken as the exact exponential quotient in the proof
(that quotient is ≥exp(A), and the checker uses lower enclosures).
Let y=Σ_{i>1}(−log(1−aᵢ)−aᵢ)≥Σ_{i>1}aᵢ²/2. Then
C≥c(1+y), δ≥d+cy. The excess of the root rectangle sum over L
is at most y/R² by bounding the integrand derivative. Deeper
nodes weigh at most (G−A)/r since Σ_nonroot w(r+b)=G and the
root children account for A. Thus for any upper B≥L+(g−A)/r,

    H ≤ min(A/r, (κg−c)/d, B+(κg−c−dB)₊/[d+c(1+B)R²]) =: h.

For H>B use y≥(H−B)R² in κg≥c+dH+cy(1+H).
The checker uses upper g, lower L for rejection and upper L for B.
Also T=(1+H)/q≤[κg+(1+r+A)h]/(1+r) and K≥(c+dL)/g.

## Three lower bounds for −J₁

Let e=Σ_nonroot,v≥c₁ wℓ. Then e≤G−rH since ℓ≤1−h_v≤b_v
(h_v the price coordinate). Also Σ_nonroot w(1−h_v)=A−rH since
Σ w b_v=G−rH and outgoing gains from nonroots total G−A.
The first root child has 1−h_v=0 and weight u/r. All other
nonroots have 1−h_v≤u+(1−u)ℓ with ℓ set to zero below c₁.
Hence e≥max(0,A−RH+u²/r). Also W−1≤H−u/r≤V=h−u/r.

Put Q=δ V/R−T−K(1+V). Substituting V for W−1 lowers
the bound because δ/R<K. Each of the following bounds −J₁ below:

    Q + δ(1+R)/r² + δ e(1+2u)/R²
    Q + δR/r² + K(1+e)/R − T/(1−u)
    Q + (1+R)[K/R−T/((1−u)(1+e))] + δ e(1+2u)/R².

Indeed (R+ℓ)/z²≥1/R+(1+2u)ℓ/R² by the positive power series.
Keep the exact root for the first bound. For the second use
FAMILY-INTERIOR §2 (3)–(4) at stationarity, giving exactly

    δ Σ_{v≥c₁} wℓ/z² = K(1+e)/R − T/(1−u).

Keep the root R/z² separately. For the third use z≥r in that
same identity to lower bound δ/r² in the first bound. In each
bound substitute lower e,d and upper T. In the first one use
κ for K, and in the other two collect K before interval evaluation.

## Radial rejection

Write D=Σ_nonroot w/(r+b). By FIRST_IDENTITY's radial derivative
and n≥K−δ/(r+b) (all child scores positive by activation),

    δ[D−(1+H)/(1+r)] ≥ 1+A(1+H)/(1+r).

For u≤b≤A the chord bound for 1/(r+b) is 1/R−(b−u)/(R(r+A)).
Below u the excess is at most u/(rR), by convexity on [0,u].
Only rank-one leaves can lie below u. Their total weight is at
most u(1+e)/r by the edge formula. Hence

    D ≤ H/R + u²(1+g−rH)/(r²R) − (A−RH)/(R(r+A))
      = slope (1+H) − J,

using G≥A. With v=1+H, Z=κg−1−r−A≥δv, this requires

    Z(slope−1/(1+r))−1 ≥ ZJ/v + Av/(1+r).

For positive Z,J use AM-GM, or the value at 1+h when the RHS
is decreasing up to that endpoint.

## Reproduction

Run the command atop verify_first_sign.cpp under IEEE binary64,
round to nearest, gradual underflow and no fast math. Every basic
operation is enclosed by nextafter, with contraction disabled.
The exp lower polynomial has degree 10. log(1+x) uses twice the
atanh series through degree 31 in x/(2+x) plus an upper geometric
tail with denominator 33. The minimum of exp(A−u)/(1−u) occurs at
the lower u and A=max(lower A,lower u). Integral upper bounds use
upper A and lower u,r. The initial dyadic box includes the entire
range proved above. Unresolved boxes abort or exit nonzero.
Observed PASS 64127 (including internal boxes).

An independent Python implementation, verify_first_rational.py,
uses Fraction endpoints throughout. Run python3 -B verify_first_rational.py
for the same PASS 64127 without floating point.

## Response to the independent review

The statement concerns exact global minimizing diagonals. No
stationarity is assumed for the rounded examples. In the C++
checker p,b,w are all declared as I, including when initialized
from a double endpoint. Their products and differences therefore
call the widened interval operators. The same holds for I(a.l)*a.l/2
and I(u.h)/r. Compile-time type assertions now check this explicitly.
A simulation treating those terms as plain doubles does not simulate
the checker. The independent Fraction replay also avoids that issue.
For A≤1/4 the increasing function κ(A+A²/4)−1−A is still negative
at 1/4, so A>1/4.
