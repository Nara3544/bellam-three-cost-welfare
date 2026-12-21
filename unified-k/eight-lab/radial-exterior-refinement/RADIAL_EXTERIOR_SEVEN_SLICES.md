# Refined top-hazard cuts for a hypothetical minimizing diagonal

In the [previous exterior chamber and comparison level](../radial-exterior/RADIAL_EXTERIOR.md), the strict lower sign \(D_K>0\) is now certified for \(a_7\le87/1000\) and \(a_7\ge7/50\). These two enlargements use no extra stationary shape or top-gap property. Separately, for a hypothetical globally minimizing equal-profit eight-cost diagonal below the milestone, the existing necessary shape, radial, and top-gap constraints let us exclude \(21/200\le a_7\le17/100\). The same conditional check also excludes \(92/1000\le a_7\le21/200\). The same conditional check additionally excludes \(87/1000\le a_7\le9/100\). Combined, any such minimizer still to check must have
\[
             \boxed{9/100<a_7<92/1000.}
\]
The middle interval remains open. This is a restriction on a hypothetical minimizing **diagonal**, not a lower bound for all diagonals or for all unrestricted sellers. The conditional middle-high cut is not asserted for arbitrary points of the original chamber which fail the additional necessary constraints.

## Additional constraints only on the middle-high slice

On the five additional slices, namely the four adjacent slices with \(92/1000\le a_7\le17/100\) and the low adjoining slice \(87/1000\le a_7\le9/100\), put \(u=a_6,v=a_7,A=\sum_j a_j\), \(p=\sum_{j=1}^5a_j\), and \(S_2=\sum_j a_j^2\). Use the previously proved [necessary shape-moment bounds](https://github.com/Nara3544/bellam-three-cost-welfare/blob/48b802b8e8bb8541719f46c505505f022da672fd/unified-k/eight-lab/shape-moment/SHAPE_MOMENT_GATE.md), [tilted radial stationary gate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/99154b2113b3379c800c044d0e3b4bf758f95819/unified-k/eight-lab/first-stationary-moment/FIRST_STATIONARY_MOMENT.md), and [top-gap bound](https://github.com/Nara3544/bellam-three-cost-welfare/blob/15ee93b30b3fdd71c327c37f07a12fffdb94c728/unified-k/eight-lab/top-stationary-gap/TOP_STATIONARY_GAP.md):
\[
 S_2\le 11A^2/28,\qquad S_2-A^2/7\le13/200,\qquad
 r\ge3A^2/20,\qquad u^2/37\le v-u\le3u^2 .
\]
The first two are the equivalent variance bounds of the shape-moment gate. The last is the closed weakening of the strict comparison in the top-gap result. The older ordered-face bound \(a_j\ge A/40\) gives \(p\ge A/8\) by summing the five lower hazard bounds. The implementation does not impose any additional tighter \(A,r\) boxes from those notes. The gap and moment tests in the solver exclude a box only when its entire outward interval violates the displayed necessary inequalities.

The top two gaps also allow harmless contraction. For a tentative lower endpoint \(m\) of \(u\), the upper inequality \(v\le u+3u^2\) and lower box bound \(v_{\rm lo}\) imply \(u\ge m\) whenever \(m+3m^2\le v_{\rm lo}\), since \(u+3u^2\) strictly increases on \(u\ge0\). The checker tests this via interval comparison at exact dyadic trial points, taking just five ordinary bisection steps. Then it replaces \(v_{\rm lo},v_{\rm hi}\) by the intersected outward endpoints of \([u_{\rm lo}+u_{\rm lo}^2/37,\ u_{\rm hi}+3u_{\rm hi}^2]\). This loses no point satisfying the gap. A lower bound \(3 A_{\rm lo}^2/20\) on \(r\) is similarly added on this slice only. The sum interval need not be recomputed after the contraction, since its old enclosure still contains all retained points.

## Shared sign computation and replay

The outward arithmetic, actual-threshold-tree evaluation, scalar flow gate, radial halfline projection, and Taylor polynomial tests are unchanged from [RADIAL_EXTERIOR](../radial-exterior/RADIAL_EXTERIOR.md). The endpoints \([177/3584,87/1000]\) for the low slice follow from \(a_7\ge A/7\); the unconditional high slice starts at \(7/50\) and goes to the original cap \(3/10\). No local certified box is used in any of the seven whole-slice runs.

```sh
g++ -std=c++17 -O3 verify_radial_exterior_seven_slices.cpp -o verify_radial_exterior_seven_slices
for branch in 0 1 2 3 4 5 6; do ./verify_radial_exterior_seven_slices "$branch" || exit $?; done
```

| Branch and slice | Geometric/activation/other candidate masks | Scalar flow | First-order radial | Taylor radial | Splits | Max depth |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0: Unconditional within the previous chamber, \(a_7\le87/1000\) | 99 | 0 | 1 | 20638 | 20737 | 37 |
| 1: With the further necessary conditions, \(21/200\le a_7\le17/100\) | 109 | 0 | 1 | 27562 | 27671 | 29 |
| 2: Unconditional within the previous chamber, \(a_7\ge7/50\) | 630 | 225 | 6 | 25687 | 26547 | 31 |
| 3: With the further necessary conditions, \(1/10\le a_7\le21/200\) | 5 | 0 | 0 | 11139 | 11143 | 26 |
| 4: With the further necessary conditions, \(97/1000\le a_7\le1/10\) | 3 | 0 | 0 | 13515 | 13517 | 28 |
| 5: With the further necessary conditions, \(92/1000\le a_7\le97/1000\) | 6 | 0 | 0 | 50808 | 50813 | 39 |
| 6: With the further necessary conditions, \(87/1000\le a_7\le9/100\) | 12 | 0 | 0 | 122360 | 122371 | 45 |

Both children of every split are checked, and a failed arithmetic test, unresolved interval, or guard limit cannot return a pass. The high-side bands meet or overlap without a seam above \(92/1000\), and the low-side bands share their closed boundary \(87/1000\); no interpolation or sample-based extrapolation is used.
