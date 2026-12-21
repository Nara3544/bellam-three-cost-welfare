# Independent audit of the tilted first-hazard floor

**Audited statement.** Under the public strict-activation and scalar premises for a hypothetical sub-milestone minimizing eight-cost equal-profit diagonal, $u=a_1>A/40$. Only the separate ordering theorem permits replacing $a_1$ by the minimum over ranks. There is no global lower bound on arbitrary eight-cost sellers.

1. **Insertion identities.** Starting from the six-hazard suffix at $R=r+u$, inserting $t$ at the first rank and changing the scale to $R-t$ fixes every old node weight. Each old node, including the root, can add only a rank-one leaf of gain $c_i t$ and denominator $R-t\ell_i$, where $c_i=w_i(1-h_i)$ and $\ell_i=1-h_i$. Summing over nonroot suffix nodes gives $e=p-RH_0$: the identity $b_v=(1-h_v)+\sum_{v\to j}g_{v,j}$ has totals $G_0-RH_0$ on the left, and $e+G_0-p$ on the right. This exact identity, not an unsupported scale-independent slope bound, is used by both checkers.
2. **Slope and curvature.** $C'(0)=d'(0)=RQ$ and $H'(0)=(1+e)/R$. Thus $T'(0)=RQ(1+H_0)-(K_*-d_0/R)(1+e)$. The coefficient $K_*-d_0/R$ is positive because tilted deletion decreases $d$ and increases the radial coordinate. Taking a lower bound on $d_0/R$ and on $RQ(1+H_0)$, and an upper bound on $e$, is conservative. The stated second derivative bound follows termwise from the old subtree plus just the new leaf at the root; it is uniform on $0\le t\le u$. The loss slope is clipped only after computing an upper bound, so even a positive derivative cannot yield a false exclusion.
3. **Flow and ratio bounds.** AM–GM applies to the other six original hazards without sorting them. At fixed $A$, the survival-product upper bound is increasing in $w$ up to $1/7$, and it decreases with $A$ at fixed $w$. The dyadic implementation subtracts rounded-down terms when forming that upper bound. Each root denominator equals its running total plus $r$ and all descendant denominators are at most $r+A$. The midpoint and trapezoid directions follow from convexity, and the positive coefficient $K_*-d/(r+A)$ justifies substituting the gain upper bound in the original and suffix residuals. Conditional suffix gain slabs sharpen the lower $H_0$ bound using actual $G_0\ge p$ and never use a heuristic lower bound.
4. **Coverage and arithmetic.** Read both endpoints of the affine activation envelope, both children at each split, and all 16 outward-overlapping suffix-gain slabs before a positive lower-bound verdict. At domain limits unresolved boxes abort. The dyadic integer products widen to 128 bits; endpoint products of signed 64-bit integers fit. The few grid-index products and widths outside the interval primitives are bounded by the initial domain scale (and for the suffix-gain slabs by the positive gain bounds). The separately implemented Python cover instead uses exact rational endpoints and unbounded integers, with no directed-rounding library, and recomputed the entire domain.

## Replays and provenance

The C++ reproduction supplied with the proof and the independent Fraction replay on Python 3.12.16 give the same counts: **3 activation exclusions, 944 additional scalar exclusions, 4,312 transport exclusions, 5,258 splits, maximum depth 26**. The original dependencies' exact scalar gate and tree-flow gate were separately replayed: 2,542 slabs and 13,256 boxes, respectively. The seven-cost prefix floor also replayed independently: 1,036 signed terminal leaves, depth 47.

The stronger preliminary $A/31$ attempt is withdrawn, not used by this proof. It subtracted the prefix sum on the wrong side of the tree-flow identity and is not established by these calculations. A repaired, weaker $A/44$ variant was independently replayed before incorporating the exact initial slope; no step of the $A/40$ proof depends on that variant's numerical verdict.

Source SHA-256, LF with final newline:

| File | Digest |
| --- | --- |
| verify_ordered_face_a40.cpp | de0819c9cb6464c86e4cb528268dd8e9e27f3eeda8076426828a3cc60695cf5b |
| verify_ordered_face_fraction.py | c56a1a844ec4ddd69730e0e3f49d4608e8c067dd936f90f441dfb11d7d92f18b |
