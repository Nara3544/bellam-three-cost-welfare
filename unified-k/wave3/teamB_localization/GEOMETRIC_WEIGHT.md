# Two lower bounds without a live-count restriction

Assume the inactive setting and notation of THREE_LIVE with n live
ranks. Write B=b−μ>0, L=111/20, D* as in SPARSE_FLOW, and
β_j=h+(c_j−h)/L. The following strengthens radial stationarity:

    (L−P)H ≥ P+C/D*,
    P=(C/Q)(1+Σ_{1≤j≤l}(f_j/F) β_j/L_{c_j})
      ≥ (C/Q)(1+(1−Q)h/B).

Indeed keep the actual child scores in BLOCK_TRANSFER's source
inequality before replacing them by n(c_j). It gives

    Σ_nonroot w(v−c_j)₊ n_child ≥ β_j C(1+H)/Q.

Multiply by f_j/F. Every retained summand on the left now has
the form w_child L_child n_child. Since L_child≤L_{c_j}≤B,
divide through by L_{c_j} and sum. These children are distinct
tree occurrences and none is first level because all j≤l are
inactive at the root. Thus their weighted scores add to the
first-level lower bound C/D* in INACTIVE_MASS. Apply the radial
identity. In particular L>P. An alternative lower bound on the
sum in P follows from L_{c_j}≤Bc_j/b by convexity and Jensen:

    Σ (f_j/F) β_j/L_{c_j}
      ≥ (1−Q)b/B [1/L+(1−1/L)h(1−Q)/μ].

## First-level product

For a≥Σ a_i over live ranks, A=1−b, Δ=Aa−z, take any s≥0.
Set M=B+s and V=n[(1+z/M)^(1/n)−1]. Then

    W ≥ V + s V²/z − AΔ/M².

Let p_i=Σ_{l<j<i} z_j and δ_i=A−y_i≥0. The first-level
denominator is at most B+p_i+δ_i by INACTIVE_MASS. For its
reciprocal take the tangent at M+p_i. Summing with weights z_i
yields a first term U=Σ z_i/(M+p_i), a second term at least
s U²/z by Cauchy, and a debit at most AΔ/M² because
Σ z_i δ_i≤AΣ a_i δ_i≤AΔ. The product of 1+z_i/(M+p_i)
telescopes to 1+z/M, giving U≥V by AM-GM. The same argument
works with any upper bound for B in place of B.

## Four live ranks

Under PREFIX_SPREAD, Q>11/16. Compile and run

    clang++ -O3 -std=c++17 -ffp-contract=off verify_geometric.cpp -o /tmp/bg4
    /tmp/bg4

PASS 19954009. Start with Q in [5/8,11/16] since smaller
values were excluded in PREFIX_SPREAD. All other coordinates
and tests are as in verify_four.cpp with two changes.

* During each refinement use the weaker displayed P lower bound
  with upper B and lower h (floored at zero). Reject nonpositive
  upper B or nonpositive upper L−P. Otherwise divide the lower
  numerator by the positive upper denominator.
* After the original test fails to reject, try the product bound
  with upper B and five nonnegative shifts. Use lower Z for z
  in V, padding each binary64 square root downward as for basic
  operations. Use upper z in the denominator of the second term.
  Each improved lower W is substituted into THREE_LIVE (1).
  No test requires a shift to be optimal.

This excludes only the indicated Q range. It does not assert
that the surviving boxes correspond to attaining sellers.
