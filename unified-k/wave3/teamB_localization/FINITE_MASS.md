# Finite correction to the startup mass floor

Use SHORT_STARTUP §1 with B=1+κ, t=log C. Suppose there are
at most N live ranks. Put a_i=f_i/F_i on these ranks. Since
Π(1−a_i)=1/C, padding with zero hazards and using AM–GM gives

    Σa_i ≤ N(1−exp(−t/N)) ≤ t−t²/(2N)+t³/(6N²) = A(t).

The last inequality is Taylor with signed remainder. A is
increasing since A'=(1+(1−t/N)²)/2. Thus z≤A(t)(1−h).
Keep the old lower bound on Qh computed with t, before making
this replacement.

In INACTIVE_MASS, Σs_i/y_i≤B Σa_i gives
Σs_i y_i≥C²/(B A(t)). Moreover

    Σs_i Σ_{j≥i}s_j = (C²+Σs_i²)/2 ≥ (1+1/N) C²/2.

Consequently one may take

    D=1+z−(1+1/N) C/(2B)−C/(B A(t))

in SHORT_STARTUP, and retain W≥(C+C/D)/(B−C). The remaining
steps are unchanged. The substitution T=A(T) in the checker
takes place after computing the lower bound on Qh. It affects
only z and the last denominator of D.

## Parameters for 110–112

Use N=112, κ=4.071, e=.033 and UPPER408 above 54. Use
verify_110.py, retaining the refreshed mesh of PROJECTED_MASS
and the additional credit of CLIPPED_GAP. The 109-step chord
has excess 60067189 trillionths. The mass floor 1.2 uses 157
boxes. The length tests use 129,181,99,169,87,113,73,51,51.
The separate [24,30] mass check for 1.42 uses 423 boxes.
The shifts are .09075 and .0825. Use denominator 4.037·4.070,
legacy .099, below 20 error .141 and below 24 error .0862,
reduced to .0847 at r≥.0261. Initial projected totals are
7542,9085,8298,7461,5354,2098 in units of 10⁻⁵. Use the
driver's optional and steps lists as in PROJECTED_MASS.
These scalar checks alone do not prove activation.

## Extension to the moment test for 98–109

Take N=109, κ=4.075, e=.037. In verify_step_moment.py
compute the exponential upper bound on C with the original
upper t endpoint T. Only then replace T by A(T). In order,
the subsequent occurrences use the bound on Σa_i for z≤A·Σa_i
(here A=1−b or its upper bound), the first-level reciprocal
and unused-gain budget of HARMONIC, the Cauchy bound for W,
the prefix rectangle shift, and the tax with z≤A·Σa_i.
Every one uses an upper bound on Σa_i. The moment test keeps
the older 1/2 coefficient on C/B. The separate scalar mass
and length checks use 110/218, as above.

Use UPPER408. The 97-step witness excess is 29808002 trillionths.
The shifted allowances .10175 and .0925 use coefficient caps
1.11 and 1.12. The local denominator is 4.037·4.074. Use
.158 below 20, .097 below 24 and .095 for r≥.0293 there.
The initial length in the finite decrement remains .133.
The initial projected totals through 24,29,30,32,36,42 are
8457,10112,9396,8595,6560,3473 in units of 10⁻⁵. Root refresh
on every band gives 534 intervals, 144024 cells and minimum
margin 1053404 trillionths. The mass and band mass checks
use 227 and 603 boxes respectively. The six moment tests use
2253,1183,1227,1119,393,169. These are preparatory checks.
