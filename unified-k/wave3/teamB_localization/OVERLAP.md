# Using both prefix and second-level scores

Assume SECOND_LAYER. Both improvements here apply irrespective of
the number of ranks. Use D=Sy, A=py, z=Jy and κ≥K, B=1+κ.

## Keeping the part not paid for by the second level

Write P for the weighted score of all nodes entered through a
positive inactive rank. No such node is first level. By
GEOMETRIC_WEIGHT and FINITE_PRICE,

    P ≥ (C/Q) (1−Q)/(1+L) (1+H) ≥ (R₀−R)(1+H),

where R is the lower bound on C/Q and R₀−R is computed directly
by rounding down R times [L/(p+L)]/(1+L).

For those occurrences at depth two, SECOND_LAYER charges only
weight times score times L_child/(D−A) before rescaling.
Since L_child≤b−μ=(1+L)y, this fraction is at most
(1+L)/(1+L+J). Deeper prefix occurrences are not charged.
Thus the second-level lower bound N₀ of SECOND_LAYER leaves
at least JP/(1+L+J) of additional weighted score. In the
radial bound with N₀ we may replace R by

    R' = R + (R₀−R) J/(1+L+J).

Use lower J and upper L. In particular R'≤R₀<B on surviving boxes.

## A lower score at each live cutoff

Let w_i=z_i n_i/B, Z=Σw_i=C/B, u_i=Σ_{j<i}w_j over live ranks,
and m=z−Z. At reserve b the high bid b wins, so each live cutoff
is at least b. Testing the raw score at b and dropping nonnegative
terms gives n_i≥K L/(1+L). Thus w_i≥λz_i for
λ=(4.037/B)L/(1+L), or any smaller positive λ.

In HARMONIC the upper bound on L_i+Y_i is D−Z+u_i. Also
it is at most D−z+u_i/λ by the preceding gain sum.
The improvement to its reciprocal is at least

    [m−(1/λ−1)u_i]₊ / D²,

since when positive both denominators are at most D. Summing
with weights w_i is a left rectangle sum on [0,Z] of a decreasing
function. Its triangle ends by Z since λz≤Z. Thus add

    λ/(2(1−λ)) (m/D)²

to the previous j, on top of the finite AM-GM correction on
the original reciprocals. At λ=0 take zero. The code uses
m/D=[J−(S+K)/B]/S with a lower numerator and upper denominator.
The same upper hazard budget applies.

## 227 through 241 costs

Use SECOND_LAYER with m_chord=226 (excess 18803965 trillionths),
n=241, δ≤.016, κ=4.054 and PROJECTED errors
.051, .058, .043, .034, .026, then zero. Minimum margin
231426145 trillionths. The sub-24 errors and shift allowances
of SECOND_LAYER remain valid by the embedded rational checks.
In the local error term use S≤min(S_band_hi,1+p_hi(1+k'_hi)).
In FINITE_GAP's initial segment use max(.134,x₀) for bands
from 24 to 30, since the first affine piece extends to c₁/h=1+x.
This affects only the lower bound on Δ, leaving the isolated
tail term unchanged. As before box_x defaults to zero outside
the tangent test.

    python3 -B verify_overlap.py
    python3 -B verify_overlap.py --python

C++ box counts in band order are

    5221 8603 270849 299353 72809 26325 13247 16271 19703

## Audit clarifications

The unrestricted bound in WINDOW gives K≥4.037. Summing
w_i≥λz_i over **all live ranks** gives Z≥λz, because
Σz_i n_i=C. This holds for every actual configuration in
the box, and still holds with the smaller rounded λ. It is
not a comparison of independent box endpoints. In particular
the triangle ends at λ(z−Z)/(1−λ)≤Z without a numerical
precondition. This argument concerns the actual score floor,
not the larger trial parameter used later in DUAL_GAP.

Both shift allowances are attained at the upper bound on δ.
Only weak inequalities are required. The wrapper checks both
equalities with fractions. The saved box_x is the fourth
validated lower bound in TANGENT_PRICE, with no limit taken.

The independent Python replay agrees on all nine triples of
boxes, cells and depth, totaling 732381 boxes and 21823984 cells.
