# A mesh-independent interior estimate for the adjacent margin

Use ADJACENT_MARGIN.md. Fix j<m, P=pⱼ, b=aⱼ₊₁, D=r+P.
Suppose

    (r+P)P ≤ r(1−P).                                       (A)

Then the prefix average rises at j provided

    δ [P²/(r D²) + log(D/r) − P/D]
      > K (1+A+A²/4) [2(P−r log(D/r)) + b P/D].             (B)

Only the terminal hazard remains in this sufficient condition.

## Proof

At any i≤j, put d=r+pᵢ. The left slope p of ADJACENT_MARGIN
satisfies p d²≥δ. In the covariance identity before (15) of
DIAGONAL_TELESCOPING, retain just the pairs (0,l) for l<i.
In normalized units their contributions are

    a_l H (r+1−P_l) n_l,     H=Pᵢ₋₁/P_l.

The corresponding negative term is at most
d a_l² H (1−h) K/V by (14), with h=Pᵢ/P_l and
V=r+p_{l−1}+a_l h. Since n_l≥K−δ/V≥K a_l h/V, it suffices
that (r+1−P_l)h≥d(1−h), which follows from (A) using h≥1−P.

In Bᵢ discard positive slope terms from nonroot common parents
(the coefficient is nonnegative since l≥h in that note). Their
sum of w h is at most G≤A+A²/4 by h≤1−h_v≤b_v in price
coordinates. Write a=aᵢ and z=d−a. The root alone therefore gives

    Bᵢ ≥ δ [a/(zd) + 1/z² − 1/d²]
             − K(1+A+A²/4)(aᵢ+aᵢ₊₁)/d.

Here we also dropped the positive a/d² term. Multiply by pᵢ
and sum. The positive brackets integrate 1/(r+t)²+2/(r+t)³
exactly over each cell. Replacing pᵢ by t gives the LHS of (B).
For the negative part let F(t)=t/(r+t). Pair the two appearances
of each aᵢ, giving aᵢ[F(pᵢ₋₁)+F(pᵢ)] since F(0)=0. Concavity
bounds the sum by twice the integral, leaving just b F(P).
This proves (B)'s implication with no lower spacing assumption.

This test does not cover all switches. In particular the b term
can dominate as P tends to zero, and (A) limits the upper range.

## Sharper form

In (B) one may simultaneously double the term log(D/r)−P/D
and replace 1+A+A²/4 by 1+G−rH. For the latter, simply sum
w(1−h_v)≤w b_v over nonroots. For the former retain the omitted
a/d². On a cell ending at pᵢ, 0≤t≤pᵢ≤1 by (A), so

    t[(r+t)⁻²−d⁻²] ≤ (pᵢ−t) 2/(r+t)³.

The extra integral of t/(r+t)² is therefore covered by the
retained pᵢ a/d² and the unused rectangle excess of the cubic
denominator term. This proves the improvement.

## First cell and terminal hazard

Let u=a₁, R=r+u, T=A−P−b, U=D+b. In (A) replace P on the
left after (r+P) by P−u, and r(1−P) by R(1−P+u):
in the covariance comparison h≥1−P+u and 1−P_l≥u. This
relaxation also applies to the early test of HYBRID.

In the doubled-log version add to the bracket multiplied by δ

    u [u/(rR) + 1/r² − (1−u)/R²]
        − u²/(rR²) − 2[log(R/r)−u/R].

This simply uses the exact first cell of the root lower sum in
place of its integral. Similarly add δ u²/(P r² R) to the early
test's left side by retaining that first left rectangle exactly.
Finally the factor 1+G−rH multiplying b P/D alone may be replaced
by 1+T+T²/4−U log(1+T/U) by the suffix bound of HAZARD_ROWS
at rank j+1, since the unpaired term comes only from Bⱼ.

## Retaining the terminal nonroot slopes

Use T,U from the previous paragraph. In its improved test replace
G−rH by A−rH and T+T²/4−U log(1+T/U) by T−U log(1+T/U)
by the exact suffix moment of HAZARD_ROWS. Also add to the LHS

    P b δ [(1+U) log(1+T/U) − T] / D².

Indeed in Bⱼ of ADJACENT_MARGIN the coefficient of p is at least
l−h=b(1−h) at every common nonroot. The slope is at least δ/D².
Summing these formerly discarded terms gives the stated improvement
since the suffix moment bounds W−e from below.

Run Python 3.12 -B verify_prefix_integral.py to check the base
estimate (22 cases), the strengthened estimate (28) and its
HYBRID_BOX covariance-loss extension (8) against exact adjacent
bounds. These inequalities do not assume stationarity. The use
of zero total adjoint at a minimizer is analytic, not a numerical
assertion about these rational witnesses.
