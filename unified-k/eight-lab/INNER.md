# INNER: Low-cost rigorous interval floor for Pi_D * t * cut2 on subboxes

**Scope.** This note works in `unified-k/eight-lab/` only, writing
`INNER.md` and `inner_*.py`. No git, no delegation, single core, first pass
bounded to ~2 agent hours. It derives a rigorous interval lower bound for
`G = Pi_D * t * cut2` on axis-aligned subboxes in A1 coordinates
`(a_1,...,a_7, s)` with `x = 1-s`, so that the OUTER team can add it to
their minimum Bernstein controls of `H_K` on the same subboxes **without
dense polynomial expansion**. It compares two bounding methods (termwise
interval arithmetic vs mean-value Taylor correction), reports useful box
widths near CENTER at `K=4.54` and the milestone, specifies the OUTER
interface, and records explicit objections.

**Critical scope constraint.** This note provides **box-local lower bounds
only**. It does not prove a global lower bound on `K_D^{(8)}`. A global
certificate additionally requires: (a) a partition of the cube into
subboxes, (b) OUTER's Bernstein controls of `H_K` on every subbox,
(c) boundary arguments for the faces `s=0` and `a_i=0` where denominators
vanish, and (d) the implication chain from `Pi_D*t*(1-F+cut2) >= 0` to
`B/L >= K` (which requires `Pi_D*t > 0`, hence the open cube).

---

## 1. Problem statement and strategy

A1's forced polynomial `H_K = Pi_D * t * (1-F)` goes negative near CENTER
at `K=4.54` (the `forced_limit.py` obstruction: the cleared polynomial has
a pointwise zero at `K ≈ 4.5385`). No subdivision depth can repair this.

SLACK.md shows that the improved residual `1-F+cut2` is **positive** at
CENTER for `K=4.54`, the milestone `K=204903/45097`, and `K=4.54361`.
The cleared improved polynomial is:

```
Pi_D * t * (1-F+cut2) = H_K + Pi_D * t * cut2 = H_K + G
```

The dense-expansion route (AUDIT_SLACK Objection 1) clears all denominators
at once, producing `P_K = H_K * Pi_Z2 + S_pol` with degrees
`(23,20,17,14,11,8,5,22)` — a 373x tensor increase that trips A1's own
`OverflowError` guard by 12 orders of magnitude.

**Our strategy avoids dense expansion entirely.** On each subbox `B`:

1. OUTER computes `h_lo(B) <= min_B H_K` via their existing minimum
   Bernstein control machinery.
2. INNER computes `g_lo(B) <= min_B G` via cheap interval arithmetic on
   the rational expression for `G` (no polynomial expansion).
3. Then `h_lo(B) + g_lo(B) <= min_B (H_K + G) = min_B Pi_D*t*(1-F+cut2)`.

If `h_lo(B) + g_lo(B) >= 0` for every subbox `B` in a partition of the
cube, then `Pi_D*t*(1-F+cut2) >= 0` everywhere. On the open cube
`Pi_D*t > 0`, so `1-F+cut2 >= 0`. Since `cut2 <= F - S_raw` (SLACK.md §2),
`1 - S_raw >= 1 - F + cut2 >= 0`, and telescoping gives `B - K*L >= 0`.

---

## 2. Closed form for G = Pi_D * t * cut2 in A1 coordinates

### 2.1 Variables and basic quantities

Variables `(a_1,...,a_7, s) in (0,1)^8`, `x = 1-s`. All quantities below
are **polynomial** in `(a_1,...,a_7, s)` unless noted:

```
P_0 = 1,  P_i = prod_{l<=i} (1-a_l),  q = P_7
W_i = a_i * x
D_i = s + sum_{l<i} W_l          (i=1..7)
Z_i = D_i + W_i = s + sum_{l<=i} W_l
M   = 1 - q*(1 + sum_i W_i),  d = M/q
c_j = 1 - P_j * x,  U_i = 1 - P_{i-1} * x
H_ij = prod_{l=j+1}^{i-1} (1-a_l) = P_{i-1}/P_j
b_ij = a_j * x * (1 - H_ij)                    (first-generation edge weight)
e(u_ij) = Z_j - b_ij                            (polynomial! positive on open cube)
```

### 2.2 Forced recursion and polynomial Lambda

With `K = k'/t`:

```
L_0 = d,  L_j = (1-a_j)*L_{j-1} + a_j*K*Z_j     (j=1..6)
Lambda_j = t*q*L_j   (polynomial):
Lambda_0 = t*M
Lambda_j = (1-a_j)*Lambda_{j-1} + q*k'*a_j*Z_j
```

### 2.3 Second-generation edge coefficient

For `l < j`, the actual cutoff `u_ij = t_j(U_i)` satisfies:

```
u_ij = 1 - P_j*x*(1 - a_j*H_ij)/(1-a_j)
u_ij - c_l = x*(P_l*(1-a_j) - P_j*(1-a_j*H_ij))/(1-a_j)
b_l(u_ij) = (a_l/P_l)*(u_ij - c_l)
         = nu_{l,j,i} / (P_l * (1-a_j))
```

where `nu_{l,j,i} = a_l*x*(P_l*(1-a_j) - P_j*(1-a_j*H_ij))` is polynomial.

### 2.4 Structural condition (verified numerically)

On the open cube, `c_l < u_ij` **if and only if `l < j`**. The inner sum
in `cut2` is always over `l = 1..j-1`, independent of the point. This is
because `u_ij = t_j(U_i) in (c_{j-1}, c_j)` strictly on the open cube
(verified at rounded CENTER and 4 off-center probes in
`inner_cut2_floor.py::_self_test` and separately in the creation script).
Consequently `G` is a **smooth rational function** on the open cube with no
point-dependent branching.

### 2.5 G as a sum of 35 rational terms

```
G = G1 + G2

G1 = Pi_D * t * cut1   (15 terms, i=3..7, j=1..i-2):
  term(i,j) = W_i * b_ij^2 * Lambda_{j-1} * (Pi_D/D_i) / (Z_j * (Z_j - b_ij))

G2 = Pi_D * t * cut2_extra   (20 terms, i=3..7, j=1..i-2, l=1..j-1):
  term(i,j,l) = W_i * b_ij * (Pi_D/D_i) * nu_{l,j,i}^2 * Lambda_{l-1}
                / ((Z_j - b_ij) * Z_l^2 * P_l^2 * (1-a_j)^2)
```

Every numerator factor is polynomial. Every denominator factor is
polynomial and positive on the open cube. The denominator factors are among
`{Z_j, Z_j - b_ij, Z_l, P_l, 1-a_j}`. Term counts: G1 has 15 terms;
G2 has `sum_{i=3}^7 sum_{j=1}^{i-2} (j-1) = 0+1+3+6+10 = 20` terms.

---

## 3. Two bounding methods

### 3.1 Method A: Termwise interval bounds (`termwise_floor`)

For each of the 35 terms, bound every polynomial factor on the box using
exact `Fraction` interval arithmetic (class `FIV`). Then:

```
term_lo = (prod of numerator factor lower bounds) / (prod of denominator factor upper bounds)
G_lo = sum of term_lo
```

All terms are nonnegative on the open cube, so the sum of term lower bounds
is a rigorous lower bound for `G`.

**Cost:** ~35 terms x ~7 factors x O(1) interval ops ≈ 250 `FIV` operations.
Measured: **0.005–0.15 s per box** (rounded vs full-precision center).

**Error:** O(r) — first-order interval arithmetic suffers from the
dependency problem (the same variable appears in multiple factors of the
same term, and `Pi_D/D_i` appears in every term).

### 3.2 Method B: Mean-value Taylor correction (`meanvalue_floor`)

Evaluate `G(c)` exactly at the box midpoint `c` using `Fraction` arithmetic.
Compute rigorous upper bounds for `|dG/dx_i(c)|` and `sup_B |d2G/dx_i dx_j|`
using the dyadic interval AD infrastructure from `a2_hessian.py`
(`I`/`AD` classes, scale `2^-224`). Then for any `x` in the box with
sup-radius `r`:

```
order=1:  G(x) >= G(c) - r * sum_i sup_B |dG/dx_i|
order=2:  G(x) >= G(c) - r * sum_i |dG/dx_i(c)| - (r^2/2) * sum_{i,j} sup_B |d2G/dx_i dx_j|
```

**Cost:** one AD evaluation with value+gradient+Hessian on the box, plus
one at the center. The expression DAG for `G` has ~200 nodes, each Hessian
operation is O(64) interval ops. Measured: **0.56–0.76 s per box**.

**Error:** O(r^2) for order=2 — the gradient term uses the exact gradient
at the center (not a sup over the box), and only the Hessian needs a box
sup bound.

### 3.3 Comparison summary

| Method | Cost/box | Error order | Tightness at small r | Tightness at large r |
|---|---|---|---|---|
| termwise | 0.005–0.15 s | O(r) | good | poor (dependency) |
| meanvalue1 | 0.56–0.76 s | O(r) | poor (sup gradient) | poor |
| meanvalue2 | 0.56–0.76 s | O(r^2) | **best** | moderate |

At `r <= 1e-5`, meanvalue2 is typically 1.5–2x tighter than termwise.
At `r >= 1e-3`, termwise can be better because the mean-value Hessian sup
bound (sum of absolute values of all 64 entries) is very conservative.

---

## 4. Useful widths near CENTER

All tests use the **H_K mean-value floor** (`H_K_meanvalue_floor`) as a
proxy for OUTER's minimum Bernstein control. Both have O(r^2) error on
small boxes. The acceptance criterion is `H_K_proxy + G_floor >= 0`.

### 4.1 Exact values at center

| Point | K | H_K(c) | G(c) | H_K+G(c) |
|---|---|---|---|---|
| rounded CENTER | 227/50 = 4.54 | -5.81e-7 | +2.00e-6 | **+1.42e-6** |
| rounded CENTER | 204903/45097 (milestone) | -1.805e-3 | +1.807e-3 | **+1.49e-6** |
| full CENTER | 227/50 = 4.54 | -5.82e-7 | +2.01e-6 | **+1.42e-6** |
| full CENTER | 204903/45097 (milestone) | -1.808e-3 | +1.809e-3 | **+1.46e-6** |
| full CENTER | 454361/100000 = 4.54361 | -4.012e-3 | +4.012e-3 | **+8.88e-8** |

### 4.2 Maximum useful box half-width r (binary search, meanvalue2 floor)

| Case | margin | max useful r | method |
|---|---|---|---|
| K=4.54 (rounded or full) | 1.42e-6 | **9.05e-4** | meanvalue2 |
| milestone (rounded) | 1.49e-6 | **2.79e-6** | meanvalue2 |
| milestone (full) | 1.46e-6 | **2.73e-6** | meanvalue2 |
| K=4.54361 (full) | 8.88e-8 | **7.50e-8** | meanvalue2 |

### 4.3 Why the milestone needs 300x smaller boxes than K=4.54

At `K=4.54`, `H_K` and `G` are both O(1e-6) and their sum is O(1e-6) —
the relative margin is O(1). At the milestone, `H_K ≈ -1.8e-3` and
`G ≈ +1.8e-3` nearly cancel, leaving a margin of only O(1e-6) — a
**cancellation ratio of ~1200:1**. Any separate bound for `H_K` or `G`
has error at least `O(r * |grad|)` or `O(r^2 * |Hessian|)`, and the sum of
these errors must stay below the margin. Since `|grad G|` at center has
components up to 0.065 (sum ≈ 0.27) and `|grad H_K|` is similar, the
first-order error alone is `≈ 0.5 * r`, forcing `r <= margin / 0.5 ≈
3e-6`.

Measured gradient of G at rounded CENTER (milestone):
```
dG/da_1 = +6.55e-2   dG/da_2 = +4.79e-2   dG/da_3 = +3.67e-2
dG/da_4 = +2.89e-2   dG/da_5 = +2.30e-2   dG/da_6 = +1.83e-2
dG/da_7 = +1.43e-2   dG/ds   = +3.23e-2
sum |dG/dx_i| ≈ 0.266
```

### 4.4 Detailed width scan at K=4.54 (rounded CENTER)

```
  r          H_K_mv       termwise       mv2          tw+H_K      mv2+H_K
  1.00e-02  -1.52e-03    +3.86e-08      -5.97e-05     -1.52e-03    -1.58e-03
  2.00e-03  -1.02e-05    +1.06e-06      +1.20e-06     -9.18e-06    -9.04e-06
  1.00e-03  -2.04e-06    +1.46e-06      +1.67e-06     -5.72e-07    -3.63e-07
  5.00e-04  -8.62e-07    +1.71e-06      +1.85e-06     +8.52e-07    +9.87e-07  PASS
  2.00e-04  -6.34e-07    +1.88e-06      +1.94e-06     +1.25e-06    +1.31e-06  PASS
  1.00e-05  -5.83e-07    +2.00e-06      +2.00e-06     +1.41e-06    +1.42e-06  PASS
```

### 4.5 Detailed width scan at milestone (rounded CENTER)

```
  r          H_K_mv       termwise       mv2          tw+H_K      mv2+H_K
  1.00e-03  -3.23e-03    +1.32e-03      +1.51e-03     -1.91e-03    -1.72e-03
  1.00e-04  -1.83e-03    +1.77e-03      +1.79e-03     -5.89e-05    -3.85e-05
  1.00e-05  -1.808e-03   +1.801e-03     +1.804e-03    -6.80e-06    -3.88e-06
  1.00e-06  -1.806e-03   +1.8062e-03    +1.8065e-03   +6.67e-07    +9.60e-07  PASS
  1.00e-07  -1.8053e-03  +1.8067e-03    +1.8067e-03   +1.41e-06    +1.44e-06  PASS
  1.00e-08  -1.8053e-03  +1.80675e-03   +1.80675e-03  +1.49e-06    +1.49e-06  PASS
```

---

## 5. OUTER interface

### 5.1 Function signature

```python
from inner_cut2_floor import floor_on_box

floor, info = floor_on_box(box_lo, box_hi, k_prime, t, method="auto")
```

**Parameters:**
- `box_lo, box_hi`: tuples of 8 `Fraction`s, the box corners in A1
  coordinates `(a_1,...,a_7, s)`. Must satisfy `box_lo[k] < box_hi[k]` and
  lie strictly inside `(0,1)^8` (all denominator factors positive).
- `k_prime, t`: integers, `K = k_prime / t`.
- `method`: `"termwise"`, `"meanvalue1"`, `"meanvalue2"`, or `"auto"`
  (default: computes all three, returns the best).

**Returns:** `(floor, info)` where `floor` is a `Fraction` rigorous lower
bound for `G = Pi_D*t*cut2` on the box, and `info` is a dict with all
three method values and timing.

### 5.2 Usage pattern

```python
# For each subbox B in OUTER's Bernstein subdivision:
h_lo = OUTER_min_bernstein_control(H_K, B)   # existing machinery
g_lo, info = floor_on_box(B.lo, B.hi, k_prime, t, method="meanvalue2")
if h_lo + g_lo >= 0:
    # B is certified: Pi_D*t*(1-F+cut2) >= 0 on B
    pass
else:
    # B needs further subdivision
    pass
```

### 5.3 Cost budget

At ~0.6 s per box (meanvalue2, full-precision center), certifying a
partition of N subboxes costs ~0.6*N seconds. For the milestone, boxes
near CENTER need `r <= 3e-6`, so the CENTER region alone may need
`(0.01 / 3e-6)^8 ≈ 10^22` boxes if subdivided uniformly — **this is
infeasible**. OUTER must use adaptive subdivision: large boxes away from
CENTER (where `H_K >= 0` already), small boxes only near CENTER. The
number of small boxes needed depends on the size of the region where
`H_K < 0`, which is determined by OUTER's Bernstein subdivision of `H_K`.

---

## 6. Explicit objections

### Objection 1 (blocking for milestone): cancellation ratio forces tiny boxes

At the milestone, `H_K ≈ -1.8e-3` and `G ≈ +1.8e-3` cancel to a margin of
`+1.5e-6` (ratio ~1200:1). The sum-of-separate-bounds approach requires
**both** bounds to be tight to within `O(margin)`, forcing box half-widths
`r <= 3e-6` near CENTER. If the region where `H_K < 0` has diameter
`~0.01` (as suggested by the K=4.54 scans), a uniform subdivision at
`r = 3e-6` needs `(0.01/3e-6)^8 ≈ 10^22` boxes — infeasible. Adaptive
subdivision reduces this but the box count near CENTER remains large.
**The separate-bounds strategy may be fundamentally impractical at the
milestone.** A better approach might bound `H_K + G` directly on each box
(avoiding the cancellation), but that requires OUTER to change their
machinery from "Bernstein control of H_K" to "interval bound of H_K+G".

### Objection 2: H_K proxy is not the actual Bernstein control

This note uses `H_K_meanvalue_floor` (O(r^2) Taylor bound) as a proxy for
OUTER's minimum Bernstein control. The actual Bernstein control may be
tighter (Bernstein coefficients converge as O(r^2) with a smaller constant
than the sum-of-absolute-Hessian-entries bound used here) or looser
(depending on the polynomial's Bernstein basis). The reported useful
widths are therefore **estimates**, not guarantees. OUTER must replay with
their actual Bernstein controls.

### Objection 3: boundary faces are not handled

On the face `s=0` (i.e. `x=1`), `D_1 = s = 0`, so `Pi_D = 0` and `G = 0`.
The implication `G >= g_lo` is vacuously true but `Pi_D*t > 0` fails, so
the chain `Pi_D*t*(1-F+cut2) >= 0 => 1-F+cut2 >= 0` breaks. Similarly on
faces `a_i = 0` or `a_i = 1`, some denominator factors (`P_l`, `1-a_j`)
vanish. A global certificate must handle all boundary faces separately
(AUDIT_SLACK Objections 2 and 3). This note only provides bounds for boxes
strictly inside the open cube.

### Objection 4: termwise bound ignores inter-term correlations

The termwise method bounds each of the 35 terms independently. Factors
like `Pi_D/D_i` appear in every term, and the same `D_i`, `Z_j` appear in
multiple terms. Interval arithmetic does not account for these
correlations, making the termwise bound increasingly loose as the box
grows. At `r = 1e-2`, the termwise floor is `+3.9e-8` while the true
`G(center)` is `+2.0e-6` — a 50x underestimate.

### Objection 5: mean-value Hessian sup bound is conservative

The order-2 mean-value bound uses `sum_{i,j} sup_B |H_ij|` — the sum of
absolute values of all 64 Hessian entries, each bounded independently over
the box. This ignores the Hessian's structure (e.g., diagonal dominance,
sign patterns). At large `r`, this makes the mean-value bound looser than
termwise despite its better asymptotic order. A sharper bound would use
the quadratic form `(x-c)^T H (x-c)` directly rather than the
entrywise absolute sum.

### Objection 6: no global partition or box count estimate

This note does not estimate how many subboxes a full-cube certificate
would need. The useful-width data (§4) is local to CENTER. Away from
CENTER, `H_K` may already be nonnegative (certified by OUTER's Bernstein
control alone), requiring no G floor. The total box count depends on the
size and shape of the region `{H_K < 0}`, which is determined by OUTER's
subdivision and is not analyzed here.

### Objection 7: raw monotonicity remains open

The implication `1-S_raw >= 1-F+cut2 >= 0 => B/L >= K` uses the
telescoping identity `1-S_raw = B-KL` (unconditional) and the inequality
`cut2 <= F - S_raw` (proved in SLACK.md, unconditional). However,
identifying `S_raw` with the true clipped canonical score still requires
the raw monotonicity hypothesis, which is `[OPEN]` for `k >= 5`
(SLACK.md §6.4). This note does not address that question.

---

## 7. Replay commands

```sh
cd unified-k/eight-lab

# Self-test: G_expression and H_K_expression match slack_check.Evaluation
python3 -B inner_cut2_floor.py

# Full comparison: termwise vs mean-value at all widths and K values
python3 -B inner_compare.py

# Existing checkers (must still pass)
python3 -B slack_check.py
python3 -B slack_polynomial.py
python3 -B slack_box.py
```

**Environment:** Python 3.9+ with NumPy (for `a2_hessian.py` AD
infrastructure). Single core. No network, no cache, no external input.
All verdicts use exact `Fraction` or dyadic-interval (`2^-224`) arithmetic
with assertions enabled.

---

## 8. Files

| File | Role |
|---|---|
| `inner_cut2_floor.py` | Core module: `G_expression`, `H_K_expression`, `termwise_floor`, `meanvalue_floor`, `H_K_meanvalue_floor`, `floor_on_box` (OUTER interface), `_self_test` |
| `inner_compare.py` | Width scans and method comparison at K=4.54, milestone, K=4.54361 |
| `INNER.md` | This note |
