# Rows audit: ORDER_ROWS flow, rectangles, and row bounds

## Verdict and scope

This audit reconstructs the two inputs left open in
[uniform-bounds/README.md §8](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/uniform-bounds/README.md:283):

1. the ORDER_ROWS suffix flow `e = t − U W` and root-rectangle bound
   `W ≥ log(1 + t/(U + y − y_m))`; and
2. the row comparisons `n_i ≤ n_j ≤ n(v)`, nonnegative lower slopes,
   `n_j ≥ N`, and `p_j ≤ p`, including their use in ORDER_SPLIT.

The targeted statements are **proved below under the ordered attaining-seller
hypotheses of FULL_ORDER**, including raw agreement and the nonnegative
one-sided slope certificate on `[s,U_m]`. The proof does not assume that
DIAGONAL_TELESCOPING (14) is unconditional. It also makes the root exception
and the one-sided derivative convention at ties explicit.

This closes the corresponding part of
[original-split/OBJECTIONS.md O5](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/original-split/OBJECTIONS.md:116),
but **not all of O5**: the adjoint identity ORDER_ROWS (1), the FULL_ORDER
computer-assisted slope certificate, the other ORDER_SPLIT bounds, and the
interval implementation are outside this audit.

Source basis: [ORDER_ROWS.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ORDER_ROWS.md:35),
[ORDER_SPLIT.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ORDER_SPLIT.md:77),
[FULL_ORDER.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/FULL_ORDER.md:59),
[ENDPOINT.md](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/ENDPOINT.md), and
[DIAGONAL_TELESCOPING.md (13)–(14)](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/prover/DIAGONAL_TELESCOPING.md:189).

## 1. Notation and exact denominator identities

Use positive ranks `1,…,m`, `x=Y_1`, `y_i=Y_i/x`, `y=y_j`, and
`P_i=∏_{l≤i}(1−a_l)`, `P_0=1`, `q=P_m`, `Q=P_{j−1}`, `b=a_j`.
The costs and masses are

```text
c_i = 1 − x P_i y_i,       f_0 = q,       f_i = q a_i/P_i,
F_i = q/P_i,               r = 1/x − 1,   s = 1 − x.
```

Put `L(v)=E(v)/(qx)`, where `E(v)=Σ_i f_i(v−c_i)_+`, and let
`δ=M/(qx)` with `M=Σ_i f_i c_i`. At a parent `v=1−xh`, the normalized
rank-`i` edge gain and adjacent cutoff are

```text
g_i(v) = a_i (y_i − h/P_i),
t_i(v) = c_i − ρ_i(v−c_i),       ρ_i = a_i/(1−a_i).
```

The normalized weight rule is `w_child = w_parent g_i(v)/L(t_i(v))`, and
the ordered raw recursion is

```text
L(v)(n(v)−K) = −δ + Σ_{i:c_i<v} g_i(v)n(t_i(v)).
```

Write `S_i=Σ_{l≤i}a_l y_l`, `S_0=0`, and `U_i=t_i(1)=1−xP_{i−1}y_i`.
The telescoping identity `Σ_{l≤i}a_l/P_l = 1/P_i−1` gives the two
identities used repeatedly below:

```text
L(U_i) = r + 1 − y_i + S_{i−1},                         (D1)
U := L(c_j) = r + 1 − y + S_j.                          (D2)
```

At `c_j`, the rank-`j` term is zero, so including it in the sum in (D2)
is valid even at that endpoint. In particular, the denominator at the
high root cutoff `U_j` is

```text
D := L(U_j) = r + 1 − y + S_{j−1} = U − b y.             (D3)
```

This is the precise meaning of ORDER_ROWS' statement that the high cutoff
has normalized denominator `D`.

For a nonroot parent `u` of incoming rank `r_u>j`, put

```text
α_u = (1−v_u)/(xP_j),       l_u = y−α_u = (v_u−c_j)/(xP_j).
```

The parent set is the root together with nodes of incoming rank `>j`;
equivalently, in the ordered tree, it is the root together with nodes
`v_u≥c_j`. Thus `0≤α_u≤y≤1` and `0≤l_u≤y`. If `h_u=(1−v_u)/x`, then
`h_u=P_j(y−l_u)`. Subtracting the outgoing gains of ranks `>j` from the
denominator and using the same telescoping identity gives

```text
L(v_u) = U + l_u + Σ_{j<i<r_u} g_i(v_u).                 (D4)
```

Only active children occur in the last sum; adding a zero-gain ordered
extension term does not change (D4).

## 2. Suffix flow `e=t−UW`

Let `W=Σw_u` and `e=Σw_u l_u` over nonroot parents in the suffix tree
`T_{>j}` (the root and all labeled nodes of incoming rank `>j`), and put
`t=Σ_{i>j}a_i y_i=S_m−S_j`.

For every nonroot `u∈T_{>j}`, multiply (D4) by `w_u` and sum:

```text
Σ_u w_u L(v_u)
 = U W + e + Σ_u Σ_{c: u→c in T_{>j}} w_u g_{u,c}.       (F1)
```

For every suffix edge `u→c`, the weight rule gives
`w_u g_{u,c}=w_c L(v_c)`. The double sum in (F1) contains exactly the
suffix nodes whose parent is nonroot, so those terms cancel the
corresponding terms on the left. The only uncancelled left terms are the
depth-one suffix children of the root. For those children,
`w_c L(v_c)=g_{root,c}=a_i y_i`; their gains sum to `t`. Therefore

```text
t = U W + e,       equivalently       e = t − U W.         (F2)
```

The root itself is deliberately not included in the denominator sum.
If `j=m`, the suffix is empty and (F2) is `0=0`. Zero-gain extension
edges have zero weight and cancel trivially; profit ties do not alter the
labeled-edge cancellation.

## 3. Root rectangles, including ties

Only depth-one suffix children are needed. For rank `i>j`, define
`z_i=a_i y_i>0`, so the root child has value `U_i`, denominator `L(U_i)`,
and weight `w_i=z_i/L(U_i)`. Let

```text
Z_i = Σ_{j<l<i} z_l,       B = U + y − y_m.
```

By (D1)–(D2),

```text
B + Z_i − L(U_i) = y_i − y_m ≥ 0.                         (R1)
```

Indeed `B+Z_i=r+1−y_m+S_{i−1}`, while `L(U_i)=r+1−y_i+S_{i−1}`.
Consequently

```text
W ≥ Σ_{i>j} w_i
  ≥ Σ_{i>j} z_i/(B+Z_i).                                  (R2)
```

On the interval `[Z_i,Z_i+z_i]`, the decreasing integrand `1/(B+z)` is
at most `1/(B+Z_i)`. Thus each term in (R2) is a left rectangle above
its integral, and the intervals concatenate from `0` to `t`:

```text
W ≥ Σ_{i>j} z_i/(B+Z_i)
  ≥ Σ_{i>j} ∫_{Z_i}^{Z_i+z_i} dz/(B+z)
  = ∫_0^t dz/(B+z)
  = log(1+t/B)
  = log(1+t/(U+y−y_m)).                                   (R3)
```

No distinctness of buyer values or strict profit gaps is used. If
`y_i=y_m`, (R1) is an equality; other suffix and prefix ties merely make
some gains zero at endpoints. The widths `z_i` remain positive because
`a_i>0` and `Y_i>0`. For an empty suffix, `t=0` and (R3) is `W≥0`.

## 4. Cutoff order and score order

The score comparison is a consequence of cutoff order plus raw
monotonicity, not of (14) alone.

Fix a parent `v=1−xh` in the parent set, so `0≤h≤P_j y`, and write the
price coefficient of `t_i(v)` as

```text
χ_i = P_{i−1}y_i − ρ_i h,       t_i(v)=1−xχ_i.
```

For `i<j`, `χ_i−χ_j` is affine in `h`. At `h=0` it is nonnegative because
`P_{i−1}≥P_{j−1}` and `y_i≥y_j`. If `ρ_i≤ρ_j`, the difference is
nondecreasing in `h`, so this suffices. If `ρ_i>ρ_j`, its minimum on
`0≤h≤P_j y` occurs at the right endpoint. There `χ_j=P_j y`, and

```text
χ_i−χ_j ≥ y[P_{i−1}−(1+ρ_i)P_j] ≥ 0,
```

because `1+ρ_i=1/(1−a_i)` and `P_j≤P_i=P_{i−1}(1−a_i)`. Hence

```text
t_i(v) ≤ t_j(v)       (i<j).                              (S1)
```

Also `t_j(v)=c_j−ρ_j(v−c_j)≤c_j≤v`, with equality at `v=c_j`. FULL_ORDER
places all these arguments and every nonroot parent in `[s,U_m]`, where
the raw score is nondecreasing. Therefore

```text
n_i=n(t_i(v)) ≤ n_j=n(t_j(v))                 (i<j),       (S2)
n_j ≤ n(v)                                      (nonroot v). (S3)
```

At `v=c_j`, (S3) is equality. At the root, only (S2) is needed: the root
bracket has `d_v=0` and `α=0`, so no unavailable comparison with `n(1)`
is used. All inequalities are weak, so tied cutoffs and tied profits need
no separate limiting argument.

## 5. The bounds `n_j≥N` and `p_j≤p`

Define, as in ORDER_ROWS,

```text
N_OR = K − δ/D,       p_OR = (K − Q N_OR)/D.
```

For any parent, `t=t_j(v)` lies in `[U_j,c_j]`, hence `L(t)≥D`.
Nonnegativity of the child scores in the ordered raw recursion gives

```text
n(t) ≥ K − δ/L(t) ≥ K − δ/D = N_OR.                       (N1)
```

On cost cell `j`, `F(t)=q/Q` and `E(t)=qxL(t)`. The conditional segment
bound (14), applied as a one-sided limit at endpoints, yields

```text
p_j^row := xQ n'(t)
         ≤ xQ (K F(t)−q n(t))/E(t)
         = (K − Q n(t))/L(t).                              (P1)
```

Now `n(t)≥N_OR` and `L(t)≥D` imply

```text
p_j^row ≤ (K − Q N_OR)/D = p_OR.                           (P2)
```

For the last comparison, if `K−Q n(t)` is negative the inequality is
immediate because `p_OR≥0`; otherwise both numerator and denominator are
nonnegative and the stated bounds apply directly. The required positivity
is exact:

```text
K − Q N_OR = K(1−Q) + Qδ/D ≥ 0.
```

Thus (N1)–(P2) hold at every root and nonroot parent, including endpoint
cutoffs.

### Normalization used by ORDER_SPLIT

At a first drop at `j`, write `P_<j=Σ_{i<j}a_i` and `η=1−y`. Then
`S_{j−1}=P_<j`, so (D3) becomes

```text
D = r + P_<j + η = V,
```

where `V` is ORDER_SPLIT's `D+h` (its `h` is our `η`). With `d=δ/K`,
activation gives `D≥r` and `δ<Kr`, hence `N_OR>0`; therefore the positive
part in ORDER_SPLIT is redundant analytically and

```text
N_OR/K = 1 − d/V = N_OS.
```

ORDER_SPLIT uses `f=1−P_<j≤Q` and `p_OS=(1−fN_OS)/V`. Since `N_OS≥0`,

```text
p_j^row/K ≤ p_OR/K = (1−Q N_OS)/V ≤ (1−fN_OS)/V = p_OS.   (P3)
```

This is exactly the scalar `p` used in the ORDER_SPLIT nonroot bracket;
it is a deliberate weakening of the ORDER_ROWS bound.

## 6. Lower rows, `B_v`, and the nonroot bracket

For `i<j`, the parent-set inequalities give `g_i(v)≥0`:

```text
g_i(v)=a_i(y_i−αP_j/P_i) ≥ 0,
```

because `y_i≥y`, `P_j/P_i≤1`, and `α≤y`. FULL_ORDER's ordered slope
certificate gives `p_i^row≥0`. Together with (S2),

```text
n_i−g_i p_i^row ≤ n_i ≤ n_j.
```

The coefficients in `B_v` are nonnegative and telescope:

```text
Σ_{i<j} a_i Q/P_i = Q(1/Q−1) = 1−Q.
```

Hence

```text
B_v = Σ_{i<j}(a_iQ/P_i)(n_i−g_i p_i^row) ≤ (1−Q)n_j.       (B1)
```

For a nonroot parent, let its ORDER_ROWS bracket be

```text
br = y(K−n(v)) + l(n_j+bαp_j^row) + αB_v.
```

Using (S3), (B1), `l=y−α`, (N1), (P2), and `0≤α≤1` gives

```text
br ≤ Ky − Qα n_j + bαl p_j^row
   ≤ Ky − Qα N_OR + b l p_OR.                              (BR1)
```

Dividing by `K` and applying (P3) yields the precise ORDER_SPLIT bound

```text
br/K ≤ y − Qα N_OS + b l p_OS.                             (BR2)
```

At the root, `d_v=0`, `α=0`, and `l=y`, so the bracket is exactly
`y n_j`; (S3) and (BR1) are not applied there.

## 7. Tie and endpoint audit

* **Root tie `Y_{j−1}=Y_j` (`j>1`).** Then `U_j=c_{j−1}`. The rank-`j`
  row uses the derivative from the right into cell `j`, not the left
  derivative. Direct differentiation of the raw recursion at an entering
  cost gives

  ```text
  n'_+(c_r) − n'_-(c_r) = K f_r/E(c_r).
  ```

  Thus the scaled rank-`j` slope includes the jump
  `xQ·K f_{j−1}/E(c_{j−1}) = K a_{j−1}/D`. This is the same adjustment
  made in [verify_order_rows.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_order_rows.py:31).
  Applying (14) on cell `j` and taking the right limit proves (P1)–(P2)
  for this slope. For lower rows `i<j`, the supplied implementation uses
  `jet`'s left derivative even at a tied root cutoff; the checker uses
  that same convention, and the required nonnegativity is part of the
  FULL_ORDER endpoint certificate. The prose should retain this explicit
  one-sided convention rather than leaving “ordered” ambiguous.

* **Parent `v=c_j`.** Here `l=0`, `t_j(v)=v`, and `n_j=n(v)`. The rank-`j`
  slope multiplier in the bracket is zero, so the endpoint derivative
  choice cannot affect (BR1)–(BR2). The standalone bounds (N1)–(P2) use
  the left limit into cell `j`.

* **Other profit ties.** Prefix plateau ties and suffix ties require no
  strict inequality or division by a profit gap. Zero-gain terms may be
  omitted or retained in (D4) and (F1). Root rectangles remain valid when
  `y_i=y_m`, and the empty-suffix case is exact.

* **Vanishing first drop.** The strict ORDER_SPLIT setting has `η>0`, but
  none of (D1)–(D4), (F2), (R3), or (N1)–(P3) divides by `η`; the
  formulas have a continuous `η→0` limit.

## 8. Precise objections and residual gaps

### RA-1 — “by (14)” is not a standalone justification (scope objection)

DIAGONAL_TELESCOPING (14) is a conditional segment-induction bound. The
proof of (S2)–(S3) additionally needs cutoff order and raw monotonicity;
the proof of (P2) additionally needs (N1), `L(t)≥D`, and the sign case
stated above. Any unconditional reading of ORDER_ROWS' one-line citation
is therefore unsupported.

The checker includes a negative control showing that the slope hypothesis
is not automatic outside the certified strip: with
`a=(1/5,1/10,1/10)`, `Y=(17/20,1/20,1/20)`, and `K=9/2`, the seller
satisfies the first-cost activity condition `K s>d`, satisfies the
terminal tie `Y_{m−1}=Y_m`, and has `K≤91/20`, but
its final decline is `16/17>3/20`, outside FULL_ORDER's certified strip.
The exact left slope at `v=241/250` is

```text
−21063488/1382238675 < 0.
```

This is **not** a counterexample to the conditional ORDER_SPLIT theorem;
it shows that the FULL_ORDER hypothesis cannot be silently dropped.

### RA-2 — Root and one-sided-tie qualifications must be explicit

An unqualified assertion `n_j≤n(v)` at every parent would be unjustified
at the root `v=1`, because raw agreement is only on `[s,U_m]`. ORDER_SPLIT
needs it only for nonroot brackets, and the root is handled separately as
shown above. Likewise, “ordered extensions” must specify the right
derivative plus jump at a root tie for rank `j`; using an unspecified
one-sided derivative is not a complete tie proof. These are documentation
objections resolved by §§4–7, not failures of the targeted inequalities
under the stated convention.

### RA-3 — O5 remains only partially closed

No unsupported inference was found in the targeted flow, rectangle, row
order, `N`/`p`, `B_v`, or nonroot-bracket arguments under FULL_ORDER.
This audit does not re-derive ORDER_ROWS (1), the attained-seller slope
cover, `nmax`, the other `W`/`e` bounds, or the C++ interval arithmetic.
Those remain separate dependencies and must not be marked complete on the
basis of this directory alone.

## 9. Exact checks

Run the self-contained checker (stdlib `Fraction` only, no floats and no
repository imports):

```sh
python3 -B /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/general-lab/rows-audit/verify_rows_audit.py
```

The checker independently implements the ordered tree, raw left
derivatives, the entering-cost right derivative, and all algebraic
identities above. It examines every tie pattern for `m=2,…,8` in the
rational family `a_i=(3+i)/100`, `Y_1=4/5`, with each subsequent profit
drop either `0` or `1/100`, at `K=9/2` (254 sellers). Logarithms are
bounded rigorously by the atanh series with an explicit geometric tail;
no floating-point logarithm is used.

Observed output:

```text
NEGATIVE_CONTROL outside_FULL_ORDER v= 241/250 left_slope= -21063488/1382238675
B_bounds 33408
N_and_p_bounds 33408
cutoff_and_score_order 33662
denominator_decompositions 31616
flow_identities 1792
log_checks 1538
max_log_terms 8
nonnegative_lower_rows 33662
nonroot_brackets 31616
order_split_brackets 5334
order_split_normalizations 247
parent_score_order 31616
rectangle_bounds 1792
root_brackets 1792
root_child_rectangles 5630
root_tie_right_slopes 769
sellers 254
PASS exact ORDER_ROWS rows-audit checks
```

These are exact finite regression checks of the algebra and tie
conventions. The uniform claims are established by the analytic proofs in
§§2–7, not by the finite sample count.

### Source pins

```text
56a8d100533acd226c13eee8f06963e58c500b785974497817b03d7eec39309a  ORDER_ROWS.md
2392ef15e8dcfe0b43792f6febac68bd5811dc68a157a1be16cad07190da32c5  ORDER_SPLIT.md
2fd8042a76782d38833f3e4d45c2b71cd9df1af4dc2456c841d3c930caf4cd8e  uniform-bounds/README.md
6718c560f81e92c39000d24ebcf49f26dcd6ac22ea7c5607ff383b779454dcc3  DIAGONAL_TELESCOPING.md
c1b087151275b3d2e38a16e0986aa06457b53e98ee1d18a5d15a54bb42c009ae  FULL_ORDER.md
```
