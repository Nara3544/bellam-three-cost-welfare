# Axis-wise lower bounds for Bernstein conversion

The dense conversion in A1 multiplies by a common factor for
all axes before division. The product of maximum binomial
coefficients exceeds its int64 guard for the tangent-cut2
polynomial. The one-axis weights can instead be normalized
after each axis, preserving the direction of the bound.

For a power coefficient of degree j and a Bernstein coefficient
of index k in degree d the weight is binom(k,j)/binom(d,j) if
j≤k, and zero otherwise. These weights are nonnegative. On each
axis take D to be the least common multiple of binom(d,j) and
write the weight numerators as w_kj. If C_j are scaled integer
lower bounds, the next coefficient has lower bound

    floor(Σ_j w_kj C_j / D)
      = Σ_j w_kj Q_j + floor(Σ_j w_kj R_j / D),

where C_j = D Q_j + R_j with 0≤R_j<D. This identity also holds
for negative C_j. It avoids forming the full unnormalized dot
product. The quotient and remainder dot products have separate
int64 range guards, including the addition after division.
If more headroom is needed the grid exponent decreases by one
and the entire input is divided by two with downward rounding.
A tensor entry always represents a lower bound in the current
dyadic grid. Per-axis rounding errors therefore propagate only
in the safe direction.

The [converter](bernstein_axis.py) updates the C-contiguous array
in blocks of axis lines. The tests compare mixed-sign coefficients
against the independent rational formula, including a case that
requires four downward rescalings. On the A1 polynomial, the
conversion processes 5,443,200 entries at dyadic exponent 24.
The 13 independently computed exact coefficients all dominate
their lower bounds, with maximum probe gap about 6.18×10^-5.
Run `python3 -B bernstein_axis.py --a1` to reproduce.

The eight tangent degrees satisfy the separate axis guards.
The implementation requires a scaled power-coefficient tensor.
It does not construct that tensor from the full polynomial DAG.
The full degree profile still has 193,536,000 entries, and the
global subdivision with that input has not been run.

## Exact tangent restrictions

[diag_tangent_slice.py](diag_tangent_slice.py) restricts the
tangent polynomial to selected free coordinates of a box. All
other coordinates are fixed at rounded CENTER. It evaluates the
cleared polynomial at an exact rational grid with d+1 nodes on
each degree-d axis, then interpolates by finite differences in
the Newton basis. For y_j at nodes j/d the power expression is
Σ_k Δ^k y_0 · Π_{i<k}(d t−i)/k!, so interpolation and the
degree bounds identify the polynomial exactly. Two additional
points check the interpolation. The directional Bernstein
conversion bounds the resulting exact coefficients, and
de Casteljau subdivision verifies nonnegativity. On the open
diagonal cube the clearing factor is positive.

Recorded checks at odds 204903/45097:

| Free coordinates | Domain | Leaves | Depth |
| --- | --- | ---: | ---: |
| a_7,s | [0,9/10] × [9/1033,73/137] | 26 | 18 |
| a_1,a_7,s | radius 1/40 about rounded CENTER | 62 | 13 |
| a_6,a_1,a_7,s | radius 1/40 about rounded CENTER | 189 | 19 |
| a_5,a_6,a_1,a_7,s | radius 1/40 about rounded CENTER | 482 | 23 |
| a_1,a_7,s | sharpened stationary coordinate bounds | 68 | 24 |
| a_6,a_1,a_7,s | sharpened stationary coordinate bounds | 154 | 33 |

The three-coordinate attempt over the broad rectangle stopped
unresolved at depth 55. The table certifies restrictions of the
diagonal family. The eight-dimensional domain remains open.

Replay the radius checks with
`python3 -B diag_tangent_slice.py --dimensions 5 --radius 1/40`
(change 5 to 3 or 4 for the lower dimensions). For the sharpened
rectangles run `python3 -B diag_tangent_slice.py --dimensions 4 --stationary-domain`
or use dimension 3. The hazard interval is [0,37/100] on each
free hazard and the s interval is [31/2031,2/7]. The positivity
certificate comes from the polynomial restriction itself, so it
applies to the entire indicated slice inside the open cube,
including values that fail other stationarity constraints.
