# First-cutoff slack bounds for the eight-cost forced majorant

## Status and main result

This note concerns the equal-profit diagonal with `m=7` positive costs
(`k=8`).  It derives a new lower bound on the slack between the forced
majorant and the raw threshold-tree recursion.  The bound uses the **actual
first child cutoffs**, rather than replacing every child value by its own
cost, and uses the derivative of the forced majorant `h` on each cost
interval.

The exact rational point obtained by rounding every coordinate of A2's
`CENTER` to four decimals is the point used in
[forced_limit.py](forced_limit.py).
At that point the original forced residual has its unique zero in

```
4.538525597 < K < 4.538525598.
```

Thus the original A1 polynomial is negative at `K=4.54` after clearing its
positive denominators; no subdivision depth can repair that pointwise
obstruction.  The new bounds give the following **pointwise** affine roots at
the same rational point:

| bound | what is retained | exact root interval (scale `10^12`) | approximate root |
|---|---|---:|---:|
| `der1` | first-generation right-derivative lower bound | `[4543163461108/10^12, 4543163461109/10^12]` | 4.543163461108239 |
| `cut1` | exact first-generation `h`-drop | `[4543536450385/10^12, 4543536450386/10^12]` | 4.543536450385954 |
| `cut2` | exact first generation, derivative bound in the second | `[4543610211082/10^12, 4543610211083/10^12]` | 4.543610211082804 |

Consequently, at this one exact profile, `cut2` has strictly positive improved
residual at all of the following rational targets:

* `K=227/50=4.54`;
* `K=204903/45097=4.543606004834...`, equivalent to the lab milestone
  `tau=819612/1000000`;
* `K=454361/100000=4.54361`.

For example, the exact-sign margins `bound-(F-1)` at `K=4.54` are approximately
`+9.211172679378e-4` for `der1` and `+1.051193509009e-3` for `cut2`.
At the milestone the `cut2` margin is approximately `+1.224743183341e-6`;
at `K=4.54361` it is `+6.146146806041e-8`.  The full-precision A2 `CENTER`
also has positive `cut2` margin at `K=4.54361` (approximately
`+3.277803263794e-8`).  These decimals are display only; the checker uses
`Fraction` assertions for every sign and equality.

**These are not yet global lower bounds on `K_D^{(8)}`.**  A whole-cube
nonnegativity certificate for the cleared polynomial is still required.
The pointwise results do, however, remove the particular obstruction that
invalidates the original forced-majorant argument at `4.54`.

## 1. Notation and the raw/forced difference

Follow [seven-cost/DIAGONAL-LOWER.md](../../seven-cost/DIAGONAL-LOWER.md).
Put `x=1-s`, `P_0=1`, `P_i=prod_{l<=i}(1-a_l)`, `q=P_m`, and

```
c_i=1-P_i x,   U_i=1-P_{i-1}x,   W_i=a_i x,
D_i=s+sum_{l<i}W_l,   Z_i=D_i+W_i,   d=1/q-1-x*sum_i a_i.
```

Let `e(v)=E(v)/q`, including the zero-cost seller, and normalize
`f_i/q=a_i/P_i`.  On the diagonal, `e(U_i)=D_i` and `e(c_i)=Z_i`.
The actual missed-cost cutoff is

```
t_j(v)=c_j-rho_j(v-c_j),   rho_j=a_j/(1-a_j).
```

Write `n` for the unclipped raw recursion and `h` for the forced majorant.
Their difference comes only from the child arguments:

```
n(v)=K+[sum_{c_j<v}(f_j/q)(v-c_j)n(t_j(v))-d]/e(v),
h(v)=K+[sum_{c_j<v}(f_j/q)(v-c_j)h(c_j)-d]/e(v).
```

On `[c_j,c_{j+1}]`, write `h(v)=K+A_j-L_j/e(v)`, with
`A_0=0`, `L_0=d`, and the recurrence in the seven-cost note.  Every `L_j` is
positive on the open diagonal, so `h` is continuous and strictly increasing.
The forced score and raw score are

```
F=q*sum_i W_i h(U_i),   S_raw=q*sum_i W_i n(U_i).
```

The unconditional telescoping identity is `1-S_raw=B-KL`; no raw monotonicity
assumption is needed for that algebraic identity.

## 2. Edge lemma: actual cutoff and `h` derivative

Consider any actual tree edge from a parent value `v` to
`u=t_j(v)`, where `c_j<v`.  Define the normalized edge coefficient

```
b_j(v)=(f_j/q)(v-c_j).
```

On the interval `[c_{j-1},c_j]` containing `u` and ending at `c_j`,
`e'(w)=1/P_{j-1}` and `h(w)=K+A_{j-1}-L_{j-1}/e(w)`.  Direct substitution
gives the two useful identities

```
c_j-u=P_{j-1} b_j(v),       e(u)=Z_j-b_j(v).
```

Therefore the exact forced-`h` drop is

```
h(c_j)-h(u)
  =L_{j-1}(1/e(u)-1/Z_j)
  =L_{j-1} b_j(v)/(e(u) Z_j).                         (1)
```

Moreover `h''(w)=-2L_{j-1}/(P_{j-1}^2e(w)^3)<0`, so concavity and the
right-hand derivative at `c_j` give

```
h(c_j)-h(u) >= h'(c_j-)(c_j-u)
             =L_{j-1} b_j(v)/Z_j^2.                    (2)
```

Since `e(u)<=Z_j`, (2) is also immediate from (1).  The raw/forced difference
at the parent is

```
h(v)-n(v)=sum_j b_j(v)[h(c_j)-n(u_j)]/e(v).           (3)
```

Inductively `n(u_j)<=h(u_j)`.  Hence each summand in (3) is bounded below by
the exact drop (1), or by the weaker derivative drop (2), plus any retained
slack at the child.  Dropping the remaining nonnegative child slack gives a
rigorous lower bound; retaining one more generation gives a stronger one.

## 3. Closed-form first-generation bounds

At a root child `U_i`, the actual children are precisely `j=1,...,i-2`.
Define

```
H_ij=P_{i-1}/P_j=prod_{l=j+1}^{i-1}(1-a_l),
b_ij=a_j x(1-H_ij)=(f_j/q)(U_i-c_j).
```

Then `e(t_j(U_i))=Z_j-b_ij`.  The first-generation derivative bound is

```
der1 = q*sum_{i=3}^m sum_{j=1}^{i-2}
           W_i b_ij^2 L_{j-1}/(D_i Z_j^2).              (4)
```

Retaining the exact first drop instead gives

```
cut1 = q*sum_{i=3}^m sum_{j=1}^{i-2}
           W_i b_ij^2 L_{j-1}/(D_i Z_j(Z_j-b_ij)).      (5)
```

Both are lower bounds on `F-S_raw`.  There are 15 pairs `(i,j)` when `m=7`.

For the stronger `cut2` bound, put `u_ij=t_j(U_i)`.  In addition to (5), retain
the derivative bound at each child of `u_ij`:

```
cut2 = cut1 + q*sum_{i,j} W_i b_ij/(D_i e(u_ij))
         * sum_{l:c_l<u_ij} b_l(u_ij)^2 L_{l-1}/Z_l^2.   (6)
```

All deeper nonnegative slack is discarded.  This is exactly the
`max_depth=2, exact_depth=1` recursion in `slack_check.py`.

## 4. Cleared polynomial form

The simple bound (4) has an explicit polynomial clearing.  Let `K=k'/t` and
define the polynomial-scaled coefficients

```
Lambda_0=t*q*d=t*M,   M=1-q(1+sum_i W_i),
Lambda_j=(1-a_j)Lambda_{j-1}+q*k'*a_j*Z_j.
```

Thus `Lambda_j=t*q*L_j`, and (4) becomes

```
t*der1=sum_{i,j} W_i b_ij^2 Lambda_{j-1}/(D_i Z_j^2).
```

Every numerator and denominator factor here is polynomial in
`(a_1,...,a_m,s)`.  Set

```
Pi_D=prod_r D_r,       Pi_Z2=prod_r Z_r^2,
S_pol=sum_{i,j} W_i b_ij^2 Lambda_{j-1}
              *(Pi_D/D_i)*(Pi_Z2/Z_j^2).
```

`S_pol` is a polynomial in factored form (15 terms for `m=7`), and
`S_pol=Pi_D*Pi_Z2*t*der1`.  If `H_K=Pi_D*t*(1-F)` is A1's forced polynomial,
the improved cleared lower bound is

```
P_K=H_K*Pi_Z2+S_pol
   =Pi_D*Pi_Z2*t*(1-F+der1).                           (7)
```

On the open cube all cleared denominators are positive.  If `P_K>=0`
everywhere, then

```
1-S_raw = 1-F+(F-S_raw) >= 1-F+der1 >= 0,
```

and telescoping gives `B-KL>=0`, hence `B/L>=K`.  This is the route to a
*global* diagonal lower bound.  This note does not run that whole-cube
certificate.  The finite `cut1`/`cut2` refinements likewise have rational
forms; their additional actual-node denominators would also have to be cleared
and certified before making a global claim.

## 5. Exact checks and replay

Run from this directory with assertions enabled:

```sh
cd unified-k/eight-lab
python3 -B forced_limit.py
python3 -B slack_check.py
python3 -B slack_polynomial.py
```

[slack_check.py](slack_check.py)
uses only the standard library and exact `Fraction` arithmetic.  It
independently builds the 65-node tree, checks its ratio against
[a2_hessian.py](a2_hessian.py)
`ratio`, checks `1-S_raw=B-KL`, and audits every nonroot tree edge
for (1), (2), `n<=h`, and the truncated slack inequality.  It also checks three
off-center rational profiles and computes the affine roots from exact values
at `K=0` and `K=8`.

[slack_polynomial.py](slack_polynomial.py)
evaluates a small addition/multiplication DAG, not an expanded tensor.  It
verifies the A1 forced-polynomial identity, the 15-term `S_pol` identity, and
(7) at the rounded center and off-center rational probes.  The replay uses no
Bernstein subdivision, large tensor, network access, or long compute.

## 6. A1/A2 limitations and required next step

1. **A1's global status is unchanged.**  [A1.md](A1.md)
   records a global diagonal lower bound `907/200=4.535`.  The new pointwise
   inequality does not prove `4.54` globally.  A global upgrade requires
   nonnegativity of the appropriate cleared polynomial on the full domain,
   including an explicit boundary argument, or a separate localization proof.

2. The earlier attribution of 4.54 to A1 has been corrected in A2.

3. **A2 is local, and these probes are not localization.**  A2's Hessian
   certificate proves strong convexity and a unique minimum only inside its
   stated small box.  Evaluating the new bound at `CENTER` or at its rounded
   rational version does not prove that the global minimizer lies there, and
   says nothing about off-diagonal sellers or the unrestricted `gamma_8`.

4. **Raw monotonicity remains a separate issue.**  The algebraic telescoping
   and raw/forced comparison used here are unconditional.  Identifying the raw
   recursion with the true clipped canonical score still requires the active
   and monotonicity hypotheses; this note does not close that open global
   question for `k>=5`.

The immediate reproducible next step is to apply an exact whole-domain
certificate to `P_K` in (7), or to clear and certify the stronger finite
`cut2` expression.  Until then, the rigorous claim is the exact pointwise
slack inequality and the positive target margins reported above, not a new
global `K_D^{(8)}` theorem.

## 7. Uniform check around the rational center

Run `python3 -B slack_box.py`. Round each A2 CENTER coordinate to
the nearest multiple of 10⁻⁸, obtaining c. For every point of the
closed cube of sup radius r=1/14000 around c, the cut2 margin at
K=204903/45097 is at least 2673/10¹². This proves the target welfare
floor for this part of the diagonal family only.

Indices in the script start at zero. D[i] is the normalized gain at
U_i, and D[j+1] is its value at cost j. For a first edge i to j the
weight is B=x z with z=a_j(1−∏_{j<t<i}(1−a_t)).
The cutoff u has gain D[j+1]−B and satisfies
1−u=x∏_{t<j}(1−a_t)(1−a_j+z). Substituting this into the next edge
gives C in the inner loop. The adjacent first edge has zero weight.
Thus margin evaluates exactly the two-generation bound above.

For the margin function f, Taylor along a segment from c gives
f ≥ f(c) − r Σ|∂ᵢf(c)| − r² Σ sup|∂ᵢⱼf|/2.
A2 interval differentiation encloses the first two terms at c and
the Hessian over the entire cube, rejecting nonpositive denominator
bounds. The two rational point comparisons with Evaluation are
regressions only. The uniform result uses the Taylor inequality.

## 8. Centered curvature and response to AUDIT_SLACK

The same command also certifies r=1/5000 with margin ≥381784/10¹².
At c the symmetric Hessian H has AᵀHA strictly diagonally dominant
with positive diagonal by A2's margins routine. This implies A is
injective (a null vector would contradict positive definiteness),
so H is positive definite. In the segment Taylor remainder discard
the nonnegative quadratic form of H and bound only the difference
from H. The checker uses the sum of entrywise interval absolute
bounds on Hessian(box) − Hessian(c). This result is local.

The audit correctly flags the tensor cost. Two algebraic details
affect the suggested global strategy.

* At s=0 with all hazards interior, H_K equals t M W₁ times the
  product of D_i for i>1 (see A1). All Z_i are positive and each
  summand of S_pol retains D₁ since i≥3. Thus P_K is positive on
  this relative interior, despite the singular rational expression.
  No division at s=0 or strict d>0 at zero hazards is needed.
  The infimum over the open family only needs the interior
  implication of (7). Any limit of interior welfare ratios inherits
  their common lower bound. This says nothing about arbitrary
  sellers assigned directly to boundary coordinates.
* In (6) the indices are positive, with l<j. Section 7 eliminates
  the apparent survival denominators from C by cancellation.
  The additional E=Z_j−B denominators remain, so a direct dense
  conversion still looks expensive.
