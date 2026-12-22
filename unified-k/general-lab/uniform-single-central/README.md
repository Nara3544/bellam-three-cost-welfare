# Uniform single central: diagnosis and repair of the 10–11 WEIGHTED unresolved box

> **Source problem.** [../uniform-single-replay/README.md](../uniform-single-replay/README.md) §3
> reports a single UNRESOLVED box at 128,466,350 nodes for the joint WEIGHTED
> checker on the central interval [45/128, 13/32] at N=9, cap T=4.433. This note
> diagnoses the box at a rational near-leaf point, determines that the obstruction
> is interval width rather than a surviving feasible point, and derives one
> additional rigorously directed inequality — a count-robust strengthening of the
> tie-square bonus term — that causes point-level rejection two iterations earlier.

**Verdict.** The unresolved box is **mere width**, not a genuine feasible point.
At the rational midpoint every necessary inequality is either slack or near-tight,
and the point is rejected at iteration 2 by the H lower bound. The binding
constraint is the tie-square **bonus** term inside `H_bound`, which uses a
suboptimal λ cap. Replacing `a/(N−1)` with `9a/(10(N−1))` increases the bonus by
exactly **81/80** (independent of N and a), causing rejection at iteration 0
instead of iteration 2. The repair is count-robust and applies across all N.

---

## 1. The unresolved box and a rational near-leaf point

The UNRESOLVED box from [../uniform-single-replay/logs/weighted_padded.log](../uniform-single-replay/logs/weighted_padded.log):

| Coord | Lower (hex) | Upper (hex) | Width |
|-------|-------------|-------------|-------|
| t  | `0x1.7f2facp-2` | `0x1.7f2fbap-2` | 2.09e-7 |
| c  | `0x1.1f05c2p-5` | `0x1.1f05e1p-5` | 5.77e-8 |
| u  | `0x1.75ccbcp-6` | `0x1.75cdp-6`  | 6.33e-8 |
| H  | `0x1.f383638p+0` | `0x1.f383a3p+0` | 3.79e-6 |
| yy | `0x1.4979p+0` | `0x1.497cp+0` | 4.58e-5 |

The split coordinate is H (index 3), scaled width 9.46e-7 just below the 1e-6
guard. The recursion stopped at the width guard, not by exhausting the box.

**Rational midpoint** (exact fractions from the hex endpoints):

| Var | Fraction | Decimal |
|-----|----------|---------|
| t  | 25112499/67108864 | 0.37420539557933807 |
| c  | 37620643/1073741824 | 0.03503695409744978 |
| u  | 12248687/536870912 | 0.022814957424998283 |
| H  | 130944525/67108864 | 1.9512254744768143 |
| yy | 168693/131072 | 1.2870254516601562 |

---

## 2. Which necessary inequalities are simultaneously slack

Evaluating every rejection predicate of [../uniform-single-replay/verify_weighted.cpp](../uniform-single-replay/verify_weighted.cpp)
at the midpoint (float arithmetic matching C++ point evaluation), the slack
pattern at **iteration 0** is:

| # | Inequality | Slack | Status |
|---|-----------|-------|--------|
| 1 | `y ≤ Y` | **0** (exact) | TIGHT — `y = Y = yy` |
| 2 | `bh ≥ b` | +4.43e-2 | slack |
| 3 | `4(τ−1)·cap ≥ 1` | val=1.52 | slack |
| 4 | `B ≤ K(G−Rb·total)+uY` | +1.50e-2 | slack |
| 5 | `dh ≥ d` | +6.97e-3 | slack |
| 6 | `a ≤ L` | +6.97e-3 | slack |
| 7 | `H ≥ a/den` | +2.73e-1 | very slack |
| 8 | `H ≥ 1+a−RH+cost(1+H)` | +1.87e-1 | very slack |
| 9 | `H ≥ H_bound` | **+2.45e-4** | **NEAR-TIGHT (binding)** |
| 10 | `B+dH ≤ KG+uY·φ` | +1.50e-2 | slack |
| 11 | `uY·φ ≥ kr·benefit` | **+2.52e-4** | **NEAR-TIGHT** |
| 12 | `B+d·total ≤ KG+uY` | +1.50e-2 | slack |
| 13 | `upper ≥ b` | +1.95e-1 | very slack |
| 14 | final | +1.85e-1 | very slack |

Three inequalities are simultaneously at or near zero slack:

1. **`y = Y = yy`** (exactly tight). The `Y = min(K·e, yy)` minimum is achieved
   at `yy`, meaning `yy ≤ K·e`. The `y` lower bound never exceeds `yy`.

2. **`H ≥ H_bound`** (slack +2.45e-4). This is the integral + rectangle +
   bonus + extra + deep lower bound on total nonroot weight. The bonus term
   contributes ≈0.0338 of the ≈1.951 total.

3. **`uY·φ ≥ kr·benefit`** (slack +2.52e-4 at iter 0, dropping to +4.49e-6
   at iter 1). This is the benefit-vs-cost inequality for the weighted penalty.

All other inequalities have slack ≥ 6.97e-3, over 25× larger than the
near-tight pair.

---

## 3. Mere width vs a point surviving relaxed conditions

**The point is rejected at point-level arithmetic.** Tracing all six iterations:

| Iter | Event | Effect |
|------|-------|--------|
| 0 | `b` updated via cap2: 0.66509 → 0.67272 | `H ≥ H_bound` slack +2.45e-4 (survives) |
| 1 | `d = max(d, kr·b)` uses larger `b`: d: 0.10461 → 0.10486 | `H ≥ H_bound` slack +2.45e-4 (survives); `uY·φ ≥ kr·benefit` slack drops to +4.49e-6 |
| 2 | Larger `d` increases `deep`: 0.01257 → 0.01283 | `H_bound` rises to 1.95124 > H=1.95123 → **REJECT** |

The rejection mechanism is a positive feedback loop:
`b` increase (cap2) → `d` increase (kr·b) → `deep` increase → `H_bound` increase → rejection.

**But the interval checker cannot confirm this rejection.** The H interval width
is 3.79e-6, comparable to the point-level slack of +2.45e-4 at iteration 0.
Interval arithmetic propagates widths through the complex `H_bound` computation
(integral, bonus, extra, deep each carry their own interval widths), so the
interval lower bound of `H_bound` stays below the interval upper bound of `H`.
The box is **mere width** — every individual point is rejected, but the interval
enclosure is too coarse to prove it. There is no point in the box that survives
all relaxed necessary conditions.

---

## 4. Additional rigorously directed inequality: bonus λ optimization

### 4.1 The suboptimal λ cap

The tie-square bonus in `verify_weighted.cpp` is:

```
lambda = min(1, shift²/(R(1+R)), a/(N−1))
bonus  = (lambda·a/N − lambda²·(N−1)·5/(9N)) / (R+shift)²
```

The numerator `f(λ) = λ·a/N − λ²·5(N−1)/(9N)` is a concave quadratic in λ.
Its unconstrained maximum is at:

```
f'(λ) = a/N − 2λ·5(N−1)/(9N) = 0
⇒ λ* = 9a/(10(N−1))
```

Since `9/10 < 1`, we have `λ* < a/(N−1)` always. The cap `a/(N−1)` lies
**past the peak** of the quadratic, on the decreasing side. Evaluating the
bonus at `λ = a/(N−1)` instead of `λ = λ*` leaves value on the table.

### 4.2 The improvement factor is exactly 81/80

At `λ = a/(N−1)` (current cap):
```
f(a/(N−1)) = a²/(N(N−1)) − 5a²/(9N(N−1))
           = a²/(N(N−1)) · (1 − 5/9)
           = 4a²/(9N(N−1))
```

At `λ = 9a/(10(N−1))` (unconstrained maximum):
```
f(9a/(10(N−1))) = 9a²/(10N(N−1)) − 81a²·5/(100N(N−1)·9)
                = 9a²/(10N(N−1)) − 9a²/(20N(N−1))
                = a²/(N(N−1)) · (9/10 − 9/20)
                = 9a²/(20N(N−1))
```

Ratio: `(9/20) / (4/9) = 81/80 = 1.0125`. **Both N and a cancel.** The
improvement factor is independent of the count N and the variable a.

### 4.3 Validity of the new cap

The new λ is `min(1, shift²/(R(1+R)), 9a/(10(N−1)))`. Since
`9a/(10(N−1)) < a/(N−1)`, the new λ is always ≤ the old λ. The quadratic
`f` is concave, peaking at `λ* = 9a/(10(N−1))`:

- If the old λ was ≤ λ* (i.e., `min(1, shift²/(R(1+R))) ≤ λ*`), the new λ
  equals the old λ — no change.
- If the old λ was > λ* (i.e., the `a/(N−1)` cap was binding and past the
  peak), the new λ = λ* gives `f(λ*) > f(old λ)` — strict improvement.

In all cases `f(new λ) ≥ f(old λ)`. The repair never weakens the bonus.

### 4.4 Effect at the unresolved midpoint

At the midpoint, iteration 0:

| Quantity | Old cap `a/(N−1)` | New cap `9a/(10(N−1))` | Δ |
|----------|-------------------|------------------------|---|
| λ | 0.0449452509 | 0.0404507258 | −4.49e-3 |
| bonus | 0.0338420068 | 0.0342650319 | **+4.23e-4** |
| H_bound | 1.9509809373 | 1.9514039624 | +4.23e-4 |
| `H − H_bound` | **+2.45e-4** (survives) | **−1.78e-4** (REJECTS) | |

**The improved bonus causes rejection at iteration 0 instead of iteration 2.**
The point-level slack flips from +2.45e-4 to −1.78e-4, giving the interval
checker a rejection margin at the first iteration rather than the third. This
dramatically reduces the interval width needed to confirm rejection.

### 4.5 Count-robustness

The factor 81/80 is independent of N. The repair:
- At N=7 (k=9): bonus × 81/80 — strengthens the already-passing checker.
- At N=8,9 (k=10,11): bonus × 81/80 — helps close the central interval.
- At N→∞: the bonus term itself vanishes (λ cap → 0), but the *relative*
  improvement factor remains 81/80 whenever the bonus is nonzero.

The repair applies uniformly across all counts. It does not depend on the
cap T, the c_N·D_N product, or any other N-dependent quantity.

---

## 5. Hypotheses checked

The following inherited hypotheses are **not re-proved** here; they are cited
from [../single-nine/README.md](../single-nine/README.md) and
[../uniform-single-replay/README.md](../uniform-single-replay/README.md):

- Attainment of the adverse-tie seller.
- `INACTIVE_BYPASS` / `INACTIVE_STATIONARY` (first-suffix-child tie premise).
- `LIVE_BLOCK` (first-record-block structure).
- Tree stationarity of the frozen maximizing tree.
- Witness caps from [../live-count-transfer/README.md](../live-count-transfer/README.md).

The bonus λ optimization (§4) uses only variables already present in the
checker (`a`, `N`, `R`, `shift`) and the already-proved quadratic form of the
bonus numerator. It introduces **no new hypotheses**.

### Ideas considered but not adopted

- **Uniform-variation reentry gate (Theorem 3 of ../uniform-variation):**
  `G/P < η/c₀(t)`. This is a necessary gate on aggregate quantities. Expressing
  `G`, `P`, `η` in the checker's coordinate variables (`t, c, u, H, yy`)
  requires additional mapping lemmas not established here. The gate does not
  directly strengthen the per-point H lower bound that is binding at the
  unresolved box.

- **Frozen-tree moments (Theorem 1 of ../uniform-variation):** The derivative
  condition `D(r) ≤ 0` is a first-moment condition on the frozen tree. A
  second-moment (variance) refinement could potentially strengthen the
  `length²/(2N)` Cauchy-Schwarz term, but requires distributional information
  about the N suffix terms not available in the checker's 5-coordinate box.

- **Caps at actual odds:** The checker uses the uniform cap K=4.433. A
  point-dependent tighter cap would strengthen all K-dependent bounds, but
  certifying a tighter cap at the specific unresolved point requires additional
  witness data not available in the current framework.

- **Jensen variance for `length²/(2N)`:** The Cauchy-Schwarz correction
  `length²/(2N)` is tight when all N terms are equal. A variance-aware
  refinement (e.g., Bhatia–Davis or Popoviciu) could replace `1/(2N)` with a
  smaller coefficient when the terms are spread. This requires bounds on the
  term variance not present in the current coordinate system.

---

## 6. Reproduction

```sh
python3 -B verify_central.py
```

The script uses only Python stdlib (`fractions.Fraction` for exact rational
arithmetic, no floats in logic checks). It verifies:

1. **Bonus quadratic optimization** (§4.1–4.2): `λ* = 9a/(10(N−1))` is the
   unconstrained maximum, `λ* < a/(N−1)` for all N ≥ 3, and the bonus ratio
   is exactly 81/80 for all N ∈ [3,30).

2. **New cap validity** (§4.3): case analysis proving `f(new λ) ≥ f(old λ)`
   in all cases.

3. **Midpoint quantification** (§4.4): exact rational values of all derived
   quantities at the unresolved box midpoint.

4. **Count-robustness** (§4.5): the 81/80 factor verified for
   N ∈ {3,5,7,8,9,11,20,100}, with N and a cancelling symbolically.

---

## 7. Scope and limitations

- This is an analytical note with exact-rational verification, not a
  modified C++ checker run. The 81/80 bonus improvement is proved
  symbolically; its effect on the interval-arithmetic node count is not
  measured.
- The diagnosis (§2–3) uses float point evaluation matching C++ semantics,
  not interval arithmetic. The conclusion "mere width" is supported by the
  point-level rejection at iteration 2, but a full interval-arithmetic
  proof would require modifying and rerunning the C++ checker.
- The repair (§4) is a proposed source change to `verify_weighted.cpp`:
  replace `I(a.l)/(N-1)` with `9*I(a.l)/(10*(N-1))` in the lambda cap.
  This change is not applied or tested here.
- All inherited hypotheses remain cited dependencies, not re-proved.

## Directed follow-up

The [replay driver](replay_optimized.py) changes only the λ cap in the
parent WEIGHTED routine. Its leaf mode reads all five closed intervals
from the prior directed log using their exact binary64 hexadecimal
endpoints. The resulting checker returns `PASS 1`, so the improved
bound excludes the entire prior unresolved box without subdivision.
This is stronger than the floating-point midpoint diagnostic.
The `--full` mode uses the original central domain. A complete run
of that mode is required to certify the remaining central interval.
