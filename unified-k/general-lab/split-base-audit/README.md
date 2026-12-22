# Split-base audit

## Verdict and scope

This directory audits the inputs left open by `rows-audit`, `uniform-bounds`,
and `sharpenings` (OB-2/OB-4), and by `original-split` O5.  The reviewed C++
source is `../drop-uniform/verify_order_split_drop_uniform.cpp`, SHA-256
`a3b3b14556ee66da3d5c3b4a656a6efd78907c9ff17adfc16aaee580dcd5e97f`.

**Primary verdict: PROVED conditionally for every targeted inference.**  Here
PROVED means that the inference was re-derived below from the recurrence and
variation definitions, not that an existing note asserts it.  The hypotheses
are those explicitly assumed by the target notes: an attaining, fully active
seller; FULL_ORDER's ordered raw agreement, positive-slope and concavity
certificate; TOP_FLOOR/FIRST_GLOBAL flow and stationarity identities; and the
first-drop chamber.  Those inherited theorems and the numerical odds caps are
not re-proved here.

| Item and exact source range | Verdict | Count and direction |
|---|---|---|
| `ORDER_ROWS.md:15-27`, the row identity (1), and `:29-32`, its subtraction from the adjoint | **PROVED** at the stated attaining two-sided maximum | Algebra holds for every finite rank count.  The displayed LHS additionally uses `Z_b=C_b`; without that stationarity hypothesis the displayed identity is **REFUTED**, as the exact controls below show. |
| `ORDER_SPLIT.md:3-24`, setting, covariance loss, and early deficit bound; `HYBRID_BOX.md:52-61` | **PROVED** conditionally | `P<1`, positive denominators, and the stated slope/flow hypotheses are sufficient.  Lowering `d` to `d0` lowers positive LHS terms and raises the deficit RHS, so the direction is safe.  No fixed hazard count is used. |
| `ORDER_SPLIT.md:26-47`, adjacent comparison and base equation (1) | **PROVED** conditionally | The weighted lower bound is no greater than the actual adjacent telescope, which is `P J_j-Σ_{i<j}a_iJ_i≤0`.  It holds for every finite prefix with `j≥3`, `j<m`, and the stated certificates; no finite count is hidden in the algebra. |
| `ORDER_SPLIT.md:86-101`, gain corrections and inverse-mass bound; `HYBRID_BOX.md:63-69` | **PROVED** conditionally | Both corrections are lower bounds on losses and are subtracted from an upper gain bound.  The ordered-profit slack identity is nonnegative.  The two-factor exponential bound is count-free; distinct floored coordinates follow from `j>1`. |
| C++ sites `verify_order_split_drop_uniform.cpp:158-169`, `:180`, and `:222-227` | **PROVED** for the pinned source's analytic directions | `loss`/`dl`/`need` are lower-bound constructions, `gg`/`gd` are upper gain bounds after subtracting lower losses, and `invB` is a lower inverse-mass bound.  This is not a rerun or a proof of the interval cover. |

The first-drop setting also has `j<m`: FULL_ORDER's terminal tie rules out a
first strict drop at the last positive rank.  Thus the `j<m` hypothesis of
PREFIX_INTEGRAL is available.  The algebraic results themselves do not depend
on `k=9`, `k=110`, or any other finite value; the separate cap and chamber
certificates determine where they may be applied.

## 1. Notation and the row identity

Write `P_i=∏_{l≤i}(1-a_l)`, `q=P_m`, `Q=P_{j-1}`, `b=a_j`, `x=Y_1`, and
`y_i=Y_i/x`.  The costs and masses are

```text
c_i=1-xP_i y_i,       f_0=q,       f_i=q a_i/P_i.
```

At a parent `v`, put `L(v)=E(v)/(qx)`, `h_v=(1-v)/x`, and
`g_i=a_i(y_i-h_v/P_i)` on active ordered extension edges.  The raw recurrence
is

```text
L(v)(n(v)-K) = -δ + Σ_i g_i n(t_i(v)),
δ = C-1-r-Σ_i a_i y_i,       C=1/(qx).
```

Let `S_raw` be the root high sum, `Z=S_raw/(qx)`, and let `H` be the total
nonroot weight.  Denote the right side of ORDER_ROWS (1) by `R_j`.

### Direct hazard differentiation

Differentiate `b` directly, holding every `Y_i` and every other hazard fixed.
For parents above `j`, both `1-v` and the relevant survivals scale by `1-b`.
Consequently `α=(1-v)/(xP_j)` and `l=y-α` stay fixed, and the derivative table
is

```text
rank > j:  g_i' = 0;
rank j:    g_j' = l,       t_j' = xQα;
rank i<j:  g_i' = α a_i Q/P_i,
           t_i' = -xP_{i-1} g_i'.
```

Off the root the normalized denominator derivative is `y`; at the root the
row has `α=0`, `l=y`, and `d_root=0`.  Also

```text
C_b=C/(1-b),       δ_b=C/(1-b)-y.
```

Differentiating the finite frozen recurrence and unfolding with the incoming
weights gives the **unstationary** identity

```text
R_j = Z_b + δ_b H.                                      (A)
```

This is the algebraic content of the derivation in `ORDER_ROWS.md:18-27` and
in `FIRST_DROP.md:11`; it does not require stationarity.

At an attaining two-sided maximum, the frozen raw score is dominated by the
canonical score, so `Z≤C` after either small motion and `Z=C` at the base.
Differentiability of the fixed labeled rational recurrence therefore gives
`Z_b=C_b`.  Substitution into (A) yields

```text
R_j = C/(1-b) + H(C/(1-b)-y)
    = C(1+H)/(1-b)-yH,
```

which is exactly `ORDER_ROWS.md:15-16`.  Subtracting this row from the
`Y_j` adjoint gives the displayed `J_j` expression at `:31-32` by the same
unfolding; no slope beyond `U_m` is needed.

### Ties, zero-gain edges, and the top buyer

* The differentiation uses the full labeled descending tree.  Zero-gain edges
  may be omitted only **after** unfolding: their base weights and all their
  descendants' weights are zero, but their derivatives are already accounted
  for in the parent local sources.
* At a common parent, `v-c_j=xP_j l`.  This difference scales by `1-b`, so a
  zero gap remains zero throughout the hazard motion.  Profit ties therefore
  do not require a strict-gap limiting argument.
* At a tied root cutoff `U_j=c_{j-1}`, the rank-`j` slope is the right
  derivative into cell `j`.  The entering-cost jump is
  `n'_+-n'_-=K f_{j-1}/E(c_{j-1})`; the scaled slope `xQ n'` receives exactly
  that jump.  Lower-row and nonroot endpoint conventions are the ordered
  one-sided conventions stated in `rows-audit` §7.
* The top buyer `v=1` has `α=0`, so no unavailable comparison with `n(1)` is
  used.  For `j=m`, the parent set reduces to the root and the same identity
  remains valid.  This last-rank case is outside the first-drop setting because
  of the terminal tie, but is included in the exact row checks.

The smallest statement needed if stationarity is not already inherited is
precisely **`Z_b=C_b`** (two-sided high-score stationarity).  Equivalently, one
can retain the unconditional RHS `Z_b+δ_bH` instead of the displayed LHS.

Exact controls in the verifier illustrate the distinction:

* `a=(1/4,1/8)`, `Y=(4/5,4/5)`, `K=9/2`, `j=2` (a tied top row) gives
  `R_j=331/84`, displayed LHS `715/196`, and residual `43/147`.
* `m=1`, `b=1/4`, `x=8/9`, `K=10` gives row `9`, displayed LHS `4`, and
  residual `5`.
* `m=1`, `b=2/9`, `r=1/27`, `x=27/28`, `K=8` is an exact own-odds stationary
  point.  Its score is `1`, its residual is zero, and its row and displayed LHS
  are both `6`.  Exact perturbations `b±1/1000` have score strictly below `1`.

These are controls outside the `k≥9` chamber, not counterexamples to the
conditional theorem.

## 2. Covariance loss and the early deficit bound

The target formula is `ORDER_SPLIT.md:18` and `HYBRID_BOX.md:55`:

```text
d0=[d-Λ P/(1-P+u)]_+,
Λ=[D(P-u)-R(1-P+u)]_+,
D=r+P, R=r+u, d=δ/K.
```

For a prefix cell ending at rank `i`, retain the zero-cost covariance pairs.
For pair `l<i`, define

```text
H_il=P_{i-1}/P_l≤1,       h_il=P_i/P_l,
V_l=r+p_{l-1}+a_l h_il,   A_l=r+1-P_l≥R,
d_i=r+p_i≤D.
```

After normalization, the retained pair's possible debit has the sign of
`A_l h_il-d_i(1-h_il)`, with the positive factor `a_l²H_il/V_l`.  Put
`h0=1-P+u`.  Weierstrass gives `h_il≥h0` and `1-h_il≤P-u`; hence

```text
A_l h_il-d_i(1-h_il) ≥ R h0-D(P-u) = -Λ.
```

Moreover `V_l≥a_l h0`, so

```text
Σ_l a_l² H_il/V_l ≤ Σ_l a_l/h0 ≤ P/h0.
```

Thus the uniform normalized slope-numerator loss is at most `ΛP/h0`, exactly
the displayed formula.  Other covariance pairs are nonnegative under the
ordered score monotonicity.  FULL_ORDER's nonnegative slope certificate makes
the outer positive floor valid.  In the deficit inequality, replacing `d` by
`d0≤d` decreases the positive left terms and increases
`1-(d-P²/2)/D` on the right; the necessary inequality is therefore preserved.

The additional early term at `ORDER_SPLIT.md:22-24` is also justified, rather
than double-counted.  In the per-rank adjoint bound, the included-parent
weight satisfies

```text
W_i≤1+H-log(1+p_i/r)
```

by excluded root children.  Averaging with weights `a_i/P` and using right
rectangles for the increasing logarithm gives

```text
Σ_i a_i log(1+p_i/r) ≥ ∫_0^P log(1+t/r)dt
                     = D log(D/r)-P.
```

Moving the resulting `-K(D log(D/r)/P-1)` to the left produces exactly the
added term after division by `K`.  TOP_FLOOR's additional inverse-square and
nonroot-slope terms come from different factors in the same per-rank bound,
so they can be retained simultaneously.

## 3. Base equation (1)

For pair `r<j`, write `a=a_r`, `b=a_{r+1}`, `P_r=Σ_{l≤r}a_l`,
`D_r=r+P_r`, and define at a common parent

```text
L_r=(v-c_r)/(1-c_r),
l_r=(v-c_{r+1})/(xP_{r+1}),
U_r=E(c_{r+1})/(qx),       z_r=D_r-aL_r.
```

Let `s_r=xP_{r-1}n'(c_r-)`.  The ordered extension of ADJACENT_MARGIN gives
the lower bound

```text
B_r ≥ Σ_w w { s_r[aL_rD_r/z_r+L_r(D_r/z_r)²-l_r(1-a)]
              -K l_r[a/D_r+b/(U_r-b l_r)] }.             (B)
```

For `r<j-1`, the next profit is on the flat prefix and (B) is the original
adjacent formula.  For `r=j-1`, it is the nonflat first-drop extension.  The
required hypotheses are positive raw slopes, segment concavity and the
endpoint jump from FULL_ORDER, together with `z_r>0` and `U_r-b l_r>0`.
Since `D_r/z_r≥1` and `L_r≥l_r`, the coefficient of `s_r` in (B) is
nonnegative (it is at least `2a l_r`); thus replacing the slope by its lower
covariance-adjusted bound is conservative even though `s_r` also occurs in a
negative-looking term.

At the final pair, with `α=(1-v)/(xP_j)` and `l=l_{j-1}`,

```text
L_{j-1}=1-(1-b)α,       l=y-α,
L_{j-1}-l=h+bα≥0.
```

Thus nonroot positive slope terms may be dropped.  A lost rank-`j` child has
weight `w b l/(U-bl)`, and `U-bl=D+h+bα≥D`; its weight is at most `wbl/D`.
The paired negative multipliers are bounded using
`(v-c_i)/(xP_i)≤(v-s)/x` and the flow `Σ_nonroot wv=xa`, giving
`a-rH≤A-rH` (and the root contributes the leading `1`).  For the unpaired
final `b` term, the root multiplier is `y` and the nonroot multipliers sum to
`e`; replacing the root `y` by `1` gives the base coefficient `1+e`.  A
positive-weight rank-`j` node has `v<c_j`; one at `v=c_j` has zero incoming
gain, so this nonroot sum is exactly ORDER_ROWS' `e`, with no extra tied node.
Retaining `y` gives the later refinement at `ORDER_SPLIT.md:149-158`.

Summing (B) with cumulative-hazard weights and integrating the positive root
brackets gives `F+add`, where

```text
F=P²/(rD²)+2[log(D/r)-P/D].
```

The first-cell rectangle excess is `add≥0`; the verifier uses a positive-part
interval enclosure for it.  The covariance reduction above replaces `d` by
`d0`.  Finally, summation by parts gives

```text
Σ_{r<j}P_r(J_{r+1}-J_r)
   =P J_j-Σ_{r<j}a_rJ_r≤0,
```

because TOP_FLOOR gives `Σ_{r<j}a_rJ_r=0` and the feasible increasing-`Y_j`
variation gives `J_j≤0`.  Since the weighted lower bound is no greater than
the actual differences, this proves

```text
d0(F+add)≤2(1+A-rH)[P-r log(D/r)]+(1+e)bP/D,
```

which is `ORDER_SPLIT.md:43`.  Every inequality direction in this chain is
stated above; none uses a fixed number of hazards.

## 4. Gain corrections and `invB`

Let

```text
Φ(p)=p²/[2(r+p)],
Φ'(p)=[1-r²/(r+p)²]/2,       Φ''(p)=r²/(r+p)³≥0.
```

The uncorrected FIRST_GLOBAL bound is `G≤A+∫_u^AΦ(p)dp`.  On the `b` cell
`[P,P+b]`, convexity gives the unused left-rectangle loss

```text
∫_P^{P+b}Φ(p)dp-bΦ(P) ≥ b²Φ'(P)/2
                         =b²[1-r²/D²]/4.                  (C1)
```

For later root terms, the exact pair numerator is

```text
Σ_{l≤i}a_l p_{l-1}=(p_i²-Σ_{l≤i}a_l²)/2.
```

If `b` is in that prefix, retaining `b²` rather than replacing the numerator
by `p_i²/2` gives an additional loss `b²/[2(r+p_{i-1})]`.  Since `1/(r+p)` is
decreasing, the later **left** rectangles satisfy

```text
Σ_later a_i/(r+p_{i-1})
   ≥∫_{P+b}^{A}dp/(r+p)=log(1+T/U),
T=A-P-b, U=D+b.                                           (C2)
```

(C1) concerns the integral-versus-left-rectangle error on the `b` cell; (C2)
concerns reduced later left values.  They are disjoint.

For arbitrary ordered profits, let `0<y≤1`, `B_y=r+p+1-y`, and
`Γ=1/(r+p)-y/B_y≥0`.  The FIRST_GLOBAL y-weighted ratio estimate has slack

```text
(1-y)(1-y p/B_y)+(p²-b²)Γ/2≥0,       0≤b≤p.               (C3)
```

On the `b` cell use `b=0` in (C3); on later cells use the actual included `b`.
This is the precise nonflat-profit justification for retaining both (C1) and
(C2), rather than an appeal to the diagonal proof alone.

For the inverse mass, with distinct coordinates `u=a_1` and `b=a_j`,

```text
1/q ≥ exp(A-u-b)/[(1-u)(1-b)].
```

On `A≥u+b`, the logarithm of the RHS has derivatives `1`, `u/(1-u)`, and
`b/(1-b)` with respect to `A,u,b`, all nonnegative.  Lower endpoints are
therefore safe.  If a box has `A_lo<u_lo+b_lo`, evaluating the exponential at
zero is still conservative because the true exponent is nonnegative and the
true denominator is no larger than the endpoint denominator.  No coordinate
count or water-level bound enters.

### C++ direction inventory

* `:158-159`: `loss` encloses the covariance loss upward and `dl=pos(dn-loss)`
  is a lower bound on `d0`.
* `:163-165`: `F` and `add` are directed downward; `need` subtracts an upward
  enclosure of the positive first RHS term, so it is a lower bound on
  `d0(F+add)-2(1+A-rH)(P-r log(D/r))`.  The loop at `:166-169` uses `m≥e` and
  therefore produces only a conservative lower bound on `b`.
* `:180`: `gg` subtracts a lower enclosure of (C1) from an upper gain bound.
* `:222-225`: `invB` is the two-factor lower inverse-mass bound; `gd` subtracts
  the incremental (C1) loss and a lower enclosure of (C2).  Its `D+B` is the
  gain-integral denominator, intentionally distinct from the suffix-flow
  variable `U1=V+B*y`.
* `:226-227` and `:228`: the predicates compare lower LHS enclosures with
  upper RHS enclosures.  The refined `need` uses the same directions as the
  base equation; no predicate relies on a sampled sign.

## 5. Exact finite verification

Run from this directory with Python 3.10+ (the audit used Python 3.12):

```sh
uv run --python 3.12 python -B verify_split_base_audit.py
```

The script uses only the standard library and `Fraction` arithmetic.  It
independently implements the raw recurrence, direct hazard and profit dual
numbers, full tied-tree weights, right derivative jumps, rigorous logarithm
enclosures, adjacent lower bounds, and gain integrals.  Logarithms use exact
power-of-two reduction and a positive atanh series with a geometric tail; no
floating-point logarithm is used.

Observed final output:

```text
ROW_IDENTITIES 128 ZERO_EDGE_CASES 114
BASE_CASES 3 POSITIVE_LOSS 1 ZERO_EDGE_CASES 3 SKIPPED 3
GAIN_CASES 4 ZERO_EDGE_CASES 4 SKIPPED 2
COVARIANCE_LOSSES 0 501/2000 12/5 0
PASS exact finite split-base audit checks (sampled evidence, not a uniform proof)
```

The row cases enumerate tie patterns and include top rows and zero-gain edges.
The base cases include a large-`P`, large-`r` positive-loss example with
`P=4/5`, `r=19/5`, six equal prefix hazards, and a terminal tie.  Skipped
cases fail explicit activation, slope, or first-drop structural guards and are
not counted as evidence.  All counts are **finite sampled checks**, not a
uniform proof; the universal arguments are in §§1-4.

## Open points

1. FULL_ORDER, TOP_FLOOR, FIRST_GLOBAL, attainment, the chamber constants, and
   the actual odds caps remain inherited hypotheses.  This audit does not
   certify the `k≥9` or `k≥110` composition end to end and does not rerun the
   C++ cover.
2. If the attaining two-sided stationarity hypothesis is removed, the first
   unsupported inference is the step from (A) to the displayed ORDER_ROWS LHS.
   The minimal repair is to add `Z_b=C_b`, or to use `Z_b+δ_bH` instead.  The
   exact nonstationary controls above show why this qualification matters.
3. No other unsupported inference was found in the requested line ranges.
