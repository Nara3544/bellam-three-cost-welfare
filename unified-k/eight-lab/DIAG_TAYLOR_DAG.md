# Centered polynomial certificate for the tangent correction

Use the cap-20 tangent polynomial N of DIAG_TANGENT_CUT2 at odds
204903/45097. In the interior of the diagonal cube its clearing
factor is positive and N>0 gives B−KL>0. The certificate below
uses all eight coordinates (a₁,…,a₇,s) on a closed box about
rounded CENTER. The reference coordinates and rational tangent
anchors are those used in DIAG_TANGENT_CUT2.

## Exact truncated expansion and remainder

Write each coordinate as c_i+r u_i with u_i∈[−1,1]. At each node
of the division-free polynomial graph, retain the power
coefficients through total degree p and a rational uniform
error bound ε. Addition sums the coefficient arrays and error
bounds. Negation preserves the error bound.

For a product of P+e and Q+f, compute exactly the retained
coefficients of PQ. Group the retained coefficients of P and Q
by total degree and bound the omitted part of PQ by

    Σ_{i+j>p} ‖P_i‖₁ ‖Q_j‖₁.

The additional error is bounded by
ε_P ‖Q‖₁+ε_Q ‖P‖₁+ε_P ε_Q. Here ‖·‖₁ sums absolute
power coefficients, so it bounds absolute evaluation on the
unit cube. Induction over the graph proves the remainder bound.
All coefficient and error computations use rational arithmetic.

## Positivity on every orthant

Keep the constant, linear and quadratic terms. In a fixed
orthant each higher-degree monomial has a definite sign.
Discard a term when its sign is nonnegative. For a negative
term with total degree d, choose any two factors from its d
coordinate factors, counting repetitions. Its absolute monomial
value is at most the absolute value of the chosen pair product,
because all other factors have magnitude at most one. Average
over the binom(d,2) pairs and use the fixed coordinate signs
to turn this bound into a quadratic debit. For two copies of
coordinate i the count is binom(α_i,2). For distinct i,j it
is α_i α_j.

The resulting quadratic gives a lower bound on that orthant.
Verify positive definiteness by exact Schur elimination and
complete its square, minimizing the quadratic over all real
displacements. Subtract the uniform remainder bound afterward.
The least of the 256 exact floors is valid over the entire box.
The orthants include all coordinate hyperplanes.

## Replay

Run from eight-lab with assertions enabled:

    python3 -B diag_taylor_dag.py --order 5 1/550

The verified lower bound for the cleared N is at least
658201695/10^18 throughout the box of radius 1/550. This box
contains the earlier radius-1/1160 direct certificate despite
the small difference between rounded CENTER and A2 CENTER.
The fourth-order check also passes at radius 1/625. Its
remainder was too large at 1/600, where the fifth-order check
passes. The fifth-order attempt at radius 1/500 stopped at the
quadratic definiteness test.

The certificate uses rational arithmetic throughout. The sign
test still requires a separate cover outside this centered box.
