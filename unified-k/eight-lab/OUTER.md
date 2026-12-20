# OUTER: Coarse localization for the eight-cost diagonal at odds 4.54

**Scope.** This note works in `unified-k/eight-lab/` only.  It develops a
rigorous **coarse localization** for the eight-cost equal-profit diagonal
family at odds `K = 454/100 = 4.54`: an explicit central box `B` is exempted,
and the A1 forced-majorant polynomial `H_K` is certified nonnegative on the
complement `[0,1]^8 \ B` by exact integer Bernstein subdivision.  The
complement certificate implies that any diagonal profile with `B/L < 4.54`
must lie inside `B`.  A memory-bounded checker (`outer_check.py`) returns
the uncovered (deferred) boxes precisely.  Small instances are tested in
`outer_test.py`.  No git actions, no delegation, single core, RSS < 2 GiB.

**Relationship to prior work.**

* [A1.md](A1.md) proves the global diagonal lower bound `K_D^{(8)} >= 907/200
  = 4.535` by certifying `H_K >= 0` on the **full** cube at `K = 907/200`.
  At `K = 454/100 = 4.54` the full-cube certificate **fails**:
  [forced_limit.py](forced_limit.py) exhibits an interior rational point
  (the 4-dp rounded A2 CENTER) where the cleared polynomial is strictly
  negative.  No subdivision depth repairs a pointwise obstruction.
* [SLACK.md](SLACK.md) proves that at that same point the improved bounds
  `der1`, `cut1`, `cut2` have **positive** residual at `K = 4.54`.  The slack
  between the forced majorant `h` and the raw recursion `n` compensates for
  the forced-polynomial negativity.  These are pointwise results, not global.
* [AUDIT_SLACK.md](AUDIT_SLACK.md) shows that the natural cleared polynomial
  `P_K = H_K * Pi_Z2 + S_pol` for the `der1` improvement has degrees
  `(23,20,17,14,11,8,5,22)` — a 373x tensor increase over `H_K` — and trips
  A1's own `exact_tensor` overflow guard by 12 orders of magnitude.  A
  whole-cube Bernstein certificate for `P_K` is infeasible with the existing
  infrastructure.
* [seven-cost/DIAGONAL.md](../../seven-cost/DIAGONAL.md) §2 pioneered the
  **coarse localization** strategy for `k=7`: certify the forced polynomial
  nonnegative **outside** an explicit box around the witness, deferring boxes
  fully inside.  This note transfers that strategy to `k=8` at `K = 4.54`.

**Why coarse localization instead of a whole-cube certificate.**
The forced polynomial `H_K` at `K = 4.54` is negative at the rounded A2
CENTER (value approximately `-1.16e-6` in the scaled integer representation).
A whole-cube nonnegativity certificate is therefore impossible for `H_K`
itself.  The SLACK improvements (`der1`/`cut1`/`cut2`) repair the pointwise
obstruction but their cleared polynomials are too large for Bernstein
subdivision (AUDIT_SLACK Objection 1).  Coarse localization sidesteps both
problems: we certify `H_K >= 0` only **outside** a central box, and defer the
interior for separate treatment (SLACK pointwise bounds, A2 local Hessian,
fine localization).

---

## 1. Method

### 1.1 The polynomial

Let `m = 7`, variables `(a_1,...,a_7,s) in [0,1]^8`, `x = 1 - s`.  The A1
forced-majorant polynomial at `K = k'/t` is

```
H_K(a,s) = t * [1 - q * sum_i W_i h(U_i)] * prod_i D_i
```

built by `build_diagonal(m, k', t)` in [outer_poly.py](outer_poly.py)
(identical to `a1_diagonal_lower.build_diagonal`).  At `K = 454/100` it has
415,480 monomials and per-variable degrees `(9,8,7,6,5,4,3,8)`.  The exact
Bernstein tensor has shape `(10,9,8,7,6,5,4,9)` = 5,443,200 entries.

`H_K >= 0` on a box implies `1 - q sum W_i h(U_i) >= 0` there (since
`t * prod D_i > 0` on the open cube), which by the telescoping identity
`1 - S_raw = B - K L` and the forced majorant property `h >= n` implies
`B - K L >= 0`, i.e. `B/L >= K`.  Thus certifying `H_K >= 0` outside `B`
proves that any profile with `B/L < K` lies inside `B`.

### 1.2 Bernstein lower controls

The polynomial is converted to an exact integer Bernstein tensor by
`exact_tensor` (outward rounding: floor division at every step, so tensor
entries are **lower bounds** for the polynomial on each sub-box).  On any
sub-box, if all Bernstein coefficients are `>= 0` then the polynomial is
`>= 0` on that sub-box.  This is the **Bernstein lower control** principle.

De Casteljau subdivision at one half (`split` in outer_poly.py) produces
child tensors whose entries are again outward-rounded lower bounds for the
polynomial on the respective half-boxes.  All arithmetic is exact integer.

### 1.3 The exempted central box

The exempted box `B` is centered at the 4-dp rounded A2 CENTER (the same
rational point used by `forced_limit.py`):

```
center = (0.0476, 0.0598, 0.0692, 0.0761, 0.0813, 0.0858, 0.0898, 0.0833)
```

(in `(a_1,...,a_7,s)` coordinates; the last coordinate is `s = 1 - x`).
The per-coordinate radius `r` is a parameter (default `1/50 = 0.02`).
Box coordinates are tracked exactly on a dyadic grid of denominator
`2^grid_bits` (default `2^40`).  The exempted box bounds are inward-rounded
to the grid (ceil for lower bounds, floor for upper bounds), so the grid box
**is contained in** the physical exempted box.

A sub-box is **deferred** (recorded as uncovered) if and only if it is fully
contained in the exempted box on the grid.  Only fully contained boxes may be
deferred; a box that straddles the exempted boundary must be subdivided.

### 1.4 Memory-bounded checker design

The checker (`check_coarse` in [outer_check.py](outer_check.py)) uses:

* **int32 tensor storage.**  The root Bernstein tensor is rescaled so
  `max|coefficient| <= 2^29` (`rescale_to_int32`).  De Casteljau intermediate
  sums are then bounded by `2^30`, which fits in int32.  The int32 tensor
  occupies 21.7 MB (vs 43.5 MB for int64).  Splits use the fast int32 path
  when values are bounded by `2^29`, falling back to int64 computation with
  downcast verification otherwise.
* **Explicit DFS stack.**  Pending nodes are stored on an explicit stack as
  `(tensor, lo, hi, depth)`.  The stack depth is bounded by the maximum
  subdivision depth.  At depth `D` the stack holds at most `D` int32 tensors
  (one pending sibling per level), using `D * 21.7 MB`.
* **Negative-mass axis heuristic with prompt freeing.**  At each node, the
  full de Casteljau split is computed for each candidate axis, scored by
  `(sum of negative minimums, negative entry count)`, and only the best
  split is retained; non-best splits are freed immediately
  (`choose_axis_fast`).  Peak memory during selection is 5 tensor sizes
  (input + best pair + temporary pair).
* **RSS guard.**  `MemoryGuard` checks `resource.getrusage` before each node
  and aborts cleanly (recording unanalyzed boxes) before the configured
  limit (default 1800 MiB) is exceeded.
* **Precise uncovered-box reporting.**  Every deferred box (fully inside the
  exempted region) is recorded with its exact grid coordinates and depth.
  Every unanalyzed box (hit depth/memory limit while not fully exempted) is
  recorded with a reason string.

**Memory bound.**  At maximum stack depth `D`, peak RSS is approximately
`(D + 5) * 21.7 MB` for int32 tensors plus interpreter overhead.  For
`D = 60` this is about 1.4 GB, within the 2 GiB budget.  The RSS guard
provides a hard backstop.

---

## 2. Small-instance tests

Run `python3 -B outer_test.py`.  All tests use exact `Fraction` arithmetic
and assertions.

| Test | What is verified |
|---|---|
| `test_polynomial_construction` | `build_diagonal` matches `a1_diagonal_lower` for `m=2,3` |
| `test_bernstein_conversion` | Bernstein tensor sign consistency at cube corners |
| `test_box_geometry` | Dyadic split exactness, exempted-box containment/intersection |
| `test_split_correctness` | de Casteljau split produces correct outward-rounded children |
| `test_int32_rescale` | int32 rescaling preserves the lower-bound property |
| `test_memory_guard` | RSS guard trips on excessive allocation |
| `test_checker_deferral_logic` | Synthetic 2D polynomial with known negative circle: checker PASSes with correct deferred boxes when the exempted box contains the negative region; reports PARTIAL when it does not |
| `test_checker_small` (m=2,3) | Checker completes with PASS; dense sampling confirms no negative polynomial values outside the exempted box |

The synthetic deferral test uses `p(x,y) = 16(x-1/2)^2 + 16(y-1/2)^2 - 1`
(negative inside the circle of radius `1/4` centered at `(1/2,1/2)`).  With
an exempted box of radius `3/8` (strictly containing the circle with margin
`1/8`), the checker certifies 156 leaves, defers 12 boxes, and reports PASS.
Dense sampling (40x40 grid) confirms no negative values outside the exempted
box.  With a too-small exempted box (radius `1/8`), the checker correctly
reports PARTIAL with unanalyzed boxes.

---

## 3. Probe results on the full eight-cost instance

The checker was run on the real `m=7` instance at `K = 454/100`.  The
polynomial build takes about 14 s and Bernstein conversion about 1 s.  The
subdivision is the bottleneck.

### 3.1 Probe at max_depth=15, radius=1/50

```
status: PARTIAL
certified leaves: 43
deferred (uncovered) boxes: 0
unanalyzed boxes: 37
max depth seen: 15
nodes visited: 155
max RSS: 971.7 MB
elapsed: 21.9s
```

### 3.2 Probe at max_depth=18, radius=1/40

```
status: PARTIAL
certified leaves: 103
deferred (uncovered) boxes: 0
unanalyzed boxes: 188
max depth seen: 18
nodes visited: 577
max RSS: 1036.8 MB
elapsed: 72.1s
```

All unanalyzed boxes in both probes are in **corner regions** (near
`a_i = 0` for some axes), not near the center.  The polynomial is positive
at all probed corner points; the negative Bernstein coefficients there are
control-polygon looseness that requires deeper subdivision to resolve.  The
central exempted box was not reached at these depths — the subdivision had
not yet localized to the central region.

### 3.3 Scaling behavior

| max_depth | nodes | certified | unanalyzed | RSS (MB) | time (s) |
|---|---|---|---|---|---|
| 15 | 155 | 43 | 37 | 972 | 22 |
| 18 | 577 | 103 | 188 | 1037 | 72 |

The node count grows roughly exponentially with depth (3.7x from depth 15 to
18).  Extrapolating, depth 25 would need ~10,000-50,000 nodes (20-100
minutes) and depth 30 would need ~100,000-500,000 nodes (3-15 hours) in
Python.  The memory bound scales linearly with depth (stack depth x 21.7 MB
per int32 tensor), so depth 60 would use about 1.4 GB — within the 2 GiB
budget.  **The limiting factor is computation time, not memory.**

### 3.4 Interpretation

The probes confirm:

1. **The checker is memory-bounded.**  Peak RSS 1037 MB at depth 18, well
   within the 2 GiB budget.  The int32 storage and prompt-freeing design
   keep memory proportional to stack depth, not to the number of nodes
   visited.
2. **The exterior certificate requires deeper subdivision.**  The corner
   regions need more depth to resolve Bernstein control-polygon looseness.
   This is consistent with A1's experience: at `K = 453/100` the full-cube
   proof reached max depth 42; at `K = 454/100` the full cube fails at
   depth 80.  The coarse localization exterior should certify at depth
   between these extremes.
3. **The exempted box was not yet reached.**  At depth 18 the subdivision
   had not localized to the central region.  Deeper runs are needed to
   determine the deferred box set.
4. **A compiled consumer would be needed for a complete proof.**  The
   seven-cost coarse localization used a C++ consumer processing a streamed
   tensor (verify_diagonal_localization.cpp).  A similar approach for
   eight-cost — Python generator streaming int32 tensors to a C++ consumer
   with pre-allocated depth slots — would be orders of magnitude faster
   while maintaining the same memory bound.

### 3.3 What a complete run would prove

If the checker completes with status PASS at `K = 454/100` with exempted box
`B`, the rigorous conclusion is:

> For every diagonal profile `(a_1,...,a_7,s) in [0,1]^8 \ B`, the A1 forced
> polynomial `H_{4.54} >= 0`, hence `B/L >= 4.54`.  Any diagonal profile with
> `B/L < 4.54` must lie inside `B`.

This is a **coarse localization**: it confines the sub-4.54 region to an
explicit box, without proving anything about the interior.  The interior is
then treated by SLACK pointwise bounds, A2 local Hessian strong convexity,
and (potentially) fine localization.

---

## 4. How the remaining (uncovered) boxes can use SLACK

The deferred boxes inside `B` are exactly where the A1 forced polynomial
`H_K` cannot certify nonnegativity.  [SLACK.md](SLACK.md) provides the tools
for the interior:

### 4.1 Pointwise SLACK bounds at the center

At the rounded CENTER (which lies inside `B`), SLACK.md proves:

| bound | root interval (scale 10^12) | margin at K=4.54 |
|---|---|---|
| `der1` | `[4543163461108/10^12, 4543163461109/10^12]` | `+9.21e-4` |
| `cut1` | `[4543536450385/10^12, 4543536450386/10^12]` | `~+1.0e-3` |
| `cut2` | `[4543610211082/10^12, 4543610211083/10^12]` | `+1.05e-3` |

All three improved residuals are **strictly positive** at `K = 4.54` at this
point.  The original forced residual has its unique zero at
`K approx 4.538525597`, so the forced polynomial is negative at 4.54; the
SLACK bounds repair this pointwise.

### 4.2 Uniform SLACK bound near the center

SLACK.md §7 (`slack_box.py`) proves a **uniform** cut2 margin on a small cube
around the center: for every point in the closed cube of sup radius
`r = 1/14000` around the 8-dp rounded center, the cut2 margin at
`K = 204903/45097` is at least `2673/10^12`.  The same command certifies
`r = 1/5000` with margin `>= 381784/10^12` using centered curvature
(§8).  These are **local** results — they cover a tiny box near the center,
not the full exempted box `B`.

### 4.3 Strategy for the full exempted box

The exempted box `B` (radius 0.02 per coordinate) is much larger than the
SLACK uniform box (radius `1/14000 approx 7.1e-5`).  Bridging this gap
requires one of:

1. **Shrink `B` to match the SLACK uniform box.**  Run the coarse
   localization with a smaller exempted radius.  The exterior certificate
   becomes harder (more subdivision near the boundary), but the interior is
   then covered by SLACK §7/§8.  The optimal radius balances exterior
   subdivision depth against interior SLACK coverage.
2. **Extend the SLACK uniform bound.**  Apply the same Taylor/interval-AD
   technique on a larger box, or tile `B` with smaller boxes each certified
   by a local SLACK bound.  The margin landscape (AUDIT_SLACK Objection 8)
   shows the cut2 margin *grows* away from the center, suggesting larger
   boxes away from the center are easier.
3. **Fine localization.**  Follow the seven-cost strategy
   (DIAGONAL.md §3): use the coarse localization box as the starting point
   for mean-value correction and directed interval derivatives, progressively
   shrinking to the A2 Hessian box.  This is the most demanding path but
   produces the tightest final enclosure.
4. **Cleared polynomial for der1 on sub-boxes.**  AUDIT_SLACK Objection 1
   blocks a **whole-cube** certificate for `P_K = H_K * Pi_Z2 + S_pol`.
   But on **small sub-boxes** inside `B`, the degree explosion is less
   relevant: one can convert `P_K` to Bernstein form on each sub-box
   individually (the tensor size depends on the box, not the global
   degrees).  This is computationally expensive but formally viable for
   small enough sub-boxes.

### 4.4 Boundary of the exempted box

Boxes straddling the boundary of `B` are **not** deferred; they must be
certified by the exterior subdivision.  If the exterior certificate
completes, the boundary is covered.  If it does not complete (PARTIAL), the
unanalyzed boxes are precisely the boundary-straddling boxes that need
extra attention — either deeper subdivision or a SLACK-based bound on those
specific boxes.

---

## 5. Objections from AUDIT_SLACK and their impact

[AUDIT_SLACK.md](AUDIT_SLACK.md) raises eight objections to the SLACK global
route.  Their impact on the coarse localization strategy:

| # | Objection | Impact on coarse localization |
|---|---|---|
| 1 | `P_K` degree explosion (373x tensor) | **Avoided.**  We certify `H_K` (not `P_K`) on the exterior.  The SLACK-improved polynomial is only needed inside `B`, where sub-box-wise conversion (§4.3 option 4) may be viable. |
| 2 | Face `s=0`: `P_K = 0`, implication chain not written | **Not directly relevant.**  We certify `H_K` (the A1 polynomial), whose boundary behavior at `s=0` was already handled in A1 (the cleared first numerator term survives).  The exterior certificate covers the closed cube minus `B`, including boundary faces. |
| 3 | Corner `a=0` has `d=0` | **Not directly relevant.**  The A1 polynomial `H_K` is well-defined at `a=0` (it is a polynomial).  The SLACK pointwise checker's `assert d > 0` does not apply to the Bernstein certificate path. |
| 4 | cut2 second-generation denominators are rational | **Avoided for the exterior.**  We use `H_K` (polynomial) on the exterior.  cut2 is only needed inside `B`. |
| 5 | Equation (3) sum range notation | Minor; does not affect the checker. |
| 6 | `affine_root` assumes root in `(0,8)` | Minor; does not affect the checker. |
| 7 | Tree-size assert is profile-dependent | Minor; does not affect the checker. |
| 8 | cut2 margin at K=4.54361 is only `+6.15e-8` | **Relevant for interior treatment.**  Any interior certificate must resolve signs at magnitude `1e-8`, requiring deep subdivision or high-precision interval arithmetic near the center.  This is consistent with the SLACK §7 uniform bound using `r = 1/14000` and margin `2673/10^12`. |

**Key takeaway.**  The coarse localization strategy deliberately certifies
the **A1 polynomial `H_K`** (not the SLACK-improved `P_K`) on the exterior,
avoiding Objections 1 and 4 entirely.  The SLACK improvements are reserved
for the interior, where their pointwise and local-uniform bounds (SLACK §5,
§7, §8) apply.  Objection 8 quantifies the precision required for interior
treatment.

---

## 6. Replay commands

```sh
cd unified-k/eight-lab

# Small-instance tests (all exact, assertions enabled)
python3 -B outer_test.py

# Probe the full m=7 instance at K=454/100
python3 -B outer_run.py --max-depth 15 --radius 1/50

# Deeper probe with output
python3 -B outer_run.py --max-depth 25 --radius 1/40 \
    --output outer_probe_r40.json --verbose

# Full-precision center variant
python3 -B outer_run.py --max-depth 20 --radius 1/50 --full-center
```

**Environment:** Python 3.9+ with NumPy.  Single core.  No network, no cache,
no external input.  RSS guard default 1800 MiB.

---

## 7. Limitations

1. **The probe is not a complete certificate.**  The depth-15 probe reports
   PARTIAL with 37 unanalyzed corner boxes.  A complete coarse localization
   requires deeper subdivision (estimated depth 30-60 based on A1's depth-42
   at K=4.53 and depth-80 failure at K=4.54).  The checker is designed to
   handle this within the memory budget; the limiting factor is computation
   time in Python.
2. **The exempted box radius is a parameter.**  The default `r = 1/50`
   (0.02) is chosen to match the seven-cost coarse localization radius
   (0.026).  The optimal radius trades exterior subdivision depth against
   interior SLACK coverage; this trade-off has not been optimized.
3. **No claim about the interior.**  The coarse localization says nothing
   about profiles inside `B`.  Interior treatment requires SLACK bounds,
   A2 local Hessian, or fine localization, as discussed in §4.
4. **Diagonal family only.**  As with A1, this concerns the equal-profit
   diagonal family only.  Off-diagonal sellers and the unrestricted
   `gamma_8` are separate questions.
5. **Raw monotonicity remains open.**  The telescoping identity
   `1 - S_raw = B - K L` is unconditional, but identifying `S_raw` with the
   true clipped canonical score requires the active and monotonicity
   hypotheses (SLACK §6.4), which remain open for `k >= 5`.

## Integration with curvature.py

Use --full-center --radius 1/1200 to defer only boxes covered by
the direct certificate. The original depth probes used a larger
radius and outward rounding. They never deferred a box. They do
not establish the exterior claim. The inward grid convention is
checked by outer_test.py even when neither endpoint is dyadic.
The signs in precision_probe.py compare only the root lower
polynomials at six points, not all descendants or unresolved boxes.
