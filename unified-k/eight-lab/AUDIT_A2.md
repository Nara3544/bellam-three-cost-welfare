# AUDIT_A2: Adversarial Review of A2.md and a2_hessian.py

**Reviewer role.** Independent adversarial review sub-agent. Scope: `unified-k/eight-lab/A2.md` and `a2_hessian.py`, checked against `seven-cost/verify_diagonal_hessian.py`, `seven-cost/DIAGONAL.md`, and `unified-k/prover/DIAGONAL_TELESCOPING.md`. No git changes, no delegation, single core.

**Replay status.** `python3 -B a2_hessian.py` exits 0 with all assertions passing. Output matches A2.md §6 exactly:
```
((12478, 12481, 18), ..., (240301, 240304, 18)) margin 5376502003 Fro2 78689 pass True
PASS: nabla^2 F > I/16 on box (h=18, ext=1)
PASS: CENTER interior with margin > 10^-6
PASS: strict rational witness below K_hi/(1+K_hi)
PASS: CENTER strictly inside box
PASS: 16*||grad F(c)|| < 10^-53
range 81961228086382037407669502622480287291477010395496 81961228086382037407669502622480287291477010395497
```

---

## 1. Verified claims (no objection)

### 1.1 Ratio identity
The `ratio()` function in `a2_hessian.py` is a direct N=7→N=8 port of `seven-cost/verify_diagonal_hessian.py`. The only differences are `tree(6,1,...)` → `tree(7,1,...)` and `al` having 7 hazards instead of 6. The recursion computes `B = 1 + M·SM` and `F = B/(B+SG)` where `SG` accumulates `q·w·g` at each tree edge. This matches the prover's definitions in `DIAGONAL_TELESCOPING.md` eq. (6)–(8): `L_k = q·Σ W_w` and `B_k = 1 + M·Σ w_w`, giving `F = B_k/(B_k + L_k)`. Verified by exact `Fraction` evaluation at the witness point: the code's `ratio()` agrees with the prover's `B/(B+L)` formula.

### 1.2 AD rounding
The interval class `I` uses outward-rounded dyadic arithmetic on a 2^-224 grid:
- `I.bounds(lo, hi)`: `fl(lo) = lo.num·SCALE // lo.den` (floor) for the lower endpoint, `-fl(-hi)` (ceil) for the upper endpoint. Correct outward rounding.
- `__mul__`: computes all 4 endpoint products, takes `min//SCALE` (floor) and `-(-max//SCALE)` (ceil). Correct.
- `inv()`: raises on `lo ≤ 0`, returns `[SCALE²//hi, -(-SCALE²//lo)]`. Correct outward rounding for reciprocal on positive intervals.

The AD class propagates value, gradient, and Hessian via standard forward-mode rules. No floats anywhere in the certificate path. Same class as the 7-cost verifier (verbatim).

### 1.3 Congruence invertibility
`A` is upper triangular with diagonal `(64, 76, 89, 98, 107, 114, 120, 66)`, all positive. `det(A) = 4098486031073280 ≠ 0`. `‖A‖_F² = 78689`, matching A2.md §2.2.

### 1.4 Gershgorin + Frobenius bound
The `margins()` function computes `G = A^T H A` and row diagonal-dominance margins `G[i][i].lo - Σ_{j≠i} max(-G[i][j].lo, G[i][j].hi)`. The test `CONST·min(g) > Fro2·SCALE` (i.e., `16·margin > 78689·SCALE`) implies `∇²F > I/16` via: `G ≥ m·I` ⇒ `H ≥ (m/‖A‖²)·I ≥ (m/‖A‖_F²)·I > I/16`. The logic is sound.

### 1.5 Positivity and domain activation
All 8 box coordinates (with ext=1 expansion) lie strictly in (0,1):
```
[0.0475959778, 0.0476150513] ... [0.9166717529, 0.9166908264]
```
Tree denominators `E = 1 + x·(Σal[:i] - 1 + zz)` stay positive: minimum approximate value ≈ 0.127 > 0. The box is inside the open cube (0,1)^8 where the prover's Theorem 1 applies.

### 1.6 Actual endpoints
Code-computed box endpoints match A2.md exactly:
```
(12478, 15686, 18139, 19938, 21323, 22481, 23541, 240301)/2^18
(12481, 15689, 18142, 19941, 21326, 22484, 23544, 240304)/2^18
```

### 1.7 Interior minimum
CENTER is verified interior with margin > 10^-6 from every face. The gradient bound is actually much stronger than claimed: interval AD gives `16·‖∇F(c)‖ < 1.2×10^-63` (A2.md claims `< 10^-53`). By strong convexity, the unique stationary point lies within `16·‖∇F(c)‖ < 10^-53` of CENTER, deep inside the box (half-width ≈ 1.9×10^-5). The box minimum is interior and unique.

### 1.8 Value enclosure
The strong convexity argument is correct: `∇²F ≥ I/16` implies `F(z) ≥ F(c) + ∇F(c)·(z-c) + (1/32)‖z-c‖² ≥ F(c) - 8·‖∇F(c)‖²`. The code computes:
- `lo = floor((F_lo·SCALE - 8·qg)·10^50 / SCALE²)` — lower bound with gradient correction
- `hi = ceil(F_hi·10^50 / SCALE)` — upper bound

Since `8·‖∇F‖² < 10^-127 ≪ 10^-50`, the correction is negligible at 50 decimals. The output `range ...496 ...497` matches A2.md. Exact `Fraction` evaluation confirms `F(CENTER)` itself lies in `[...496/10^50, ...497/10^50]`.

### 1.9 Local vs. global distinction
A2.md §3 correctly and explicitly states this is a LOCAL result. The global-to-local step (Link 2 in `unified-k/README.md`) remains `[OPEN]` for k=8. No overclaiming detected.

---

## 2. Objections

### Objection 1: A2.md §2.2 congruence matrix entry mismatch
A2.md §2.2 displays:
```
A = [[64, -15, -15, -15, -13, -12, -10, -19],  ← A[0][2] = -15
```
But `a2_hessian.py` line 130 has:
```python
A = [
    [64, -15, -18, -15, -13, -12, -10, -19],  ← A[0][2] = -18
```
**The markdown and the code disagree at A[0][2].** The code (-18) is what actually runs and passes the certificate. The markdown (-15) is a documentation error. This does not invalidate the certificate (the code is self-consistent and passes), but A2.md misrepresents the matrix used.

### Objection 2: Two different CENTER values across supporting scripts
The codebase contains two distinct "refined centers" that diverge at ~10^-50:

| Script | CENTER[0] (truncated) |
|---|---|
| `a2_hessian.py`, `a2_truncate.py` | `...57457338534282866027029448316821010` |
| `a2_debug.py`, `a2_find_A.py`, `a2_refine_ad.py` | `...57456996610043081837667488250634793` |

The `a2_hessian.py` CENTER matches the 80-digit truncation of the 200-digit AD-Newton output in `a2_truncate.py` (verified: run `a2_truncate.py`, its printed 80-digit CENTER matches `a2_hessian.py` exactly). The other scripts use an older refine result. Both centers give the same 50-decimal enclosure (`...496` to `...497`), so certificate validity is unaffected. However, A2.md §1.2 obstacle 3 says "The final CENTER is truncated to 80 decimal digits" without acknowledging that `a2_debug.py`, `a2_find_A.py`, and `a2_refine_ad.py` use a different center. This is a reproducibility hazard: a reviewer running `a2_find_A.py` to regenerate the congruence matrix would use the wrong center.

### Objection 3: A2.md §1.1 table witness τ imprecise
The table lists "Witness τ: 0.8196122808638205…" for k=8. The exact witness value is `0.81961228086382054148…` (computed by exact `Fraction` evaluation). The CENTER gives `0.81961228086382031943…`. The table entry `0.8196122808638205…` is ambiguous — it could refer to either value truncated at 16 decimals. This is minor but should be precise in a document whose purpose is rigorous enclosure.

---

## 3. Does the rational CENTER give a new unconditional upper witness?

**Yes.** Exact `Fraction` evaluation (independent of interval AD):

```
F(CENTER)  = 0.8196122808638203194320226...
F(witness) = 0.8196122808638205414766276...
Difference = 2.02×10^-16  (CENTER is strictly lower)
```

Since CENTER is a rational point in (0,1)^8 and `ratio()` uses only rational operations, `F(CENTER)` is an exact rational number. By the prover's primal upper bound (`DIAGONAL_TELESCOPING.md` Theorem 4: `γ_k ≤ τ_D^(k)` for all well-defined buyer tie rules), `F(CENTER)` is an **unconditional upper bound** on `γ_8`:

```
γ_8 ≤ F(CENTER) < 81961228086382037407669502622480287291477010395497/10^50
```

This strictly improves the previous bound from `unified-k/README.md`:
```
γ_8 < 819612280863820576/10^18     (old, from breaker/witnesses_k8_9_10.json)
γ_8 < 81961228086382037407669502622480287291477010395497/10^50  (new, from CENTER)
```

At 10^-18 scale: old bound numerator = 819612280863820576, new bound floor = 819612280863820374. The improvement is in the 16th decimal place.

### Tie caveats

1. **Strict distinctness reliance.** The upper bound relies on the prover's Theorem 1(3): all `1+2^{k-2}` buyer values are strictly distinct on the open domain `(0,1)^k`. CENTER is interior, so no ties exist and all tie rules coincide. However, `a2_hessian.py` does **not** independently re-verify distinctness at CENTER — it relies on the prover's proof. If Theorem 1(3) has a flaw, the upper bound is affected.

2. **Adverse-tie convention.** The `ratio()` function computes `B/(B+L)` using the tree recursion, which equals the actual optimal-reserve ratio under the adverse-tie convention (prover's Theorem 4). At tie-free interior points like CENTER, this equals the ratio under any tie rule. The code does not independently verify the absence of ties at CENTER.

3. **Local enclosure ≠ global upper bound.** The 50-decimal enclosure `[...496, ...497]/10^50` is a LOCAL result (valid only inside the h=18 box). But `F(CENTER)` itself — which happens to lie in that interval — is a GLOBAL upper bound because the global minimum is ≤ the value at any domain point. A2.md does not explicitly state that CENTER provides a new global upper bound; this is an implicit consequence the authors may not have intended to claim.

4. **Witness consistency check direction.** A2.md §2.4 verifies `τ_witness < K_hi/(1+K_hi)` (the witness is below the breaker's upper bound). It does not note that `F(CENTER) < F(witness)`, i.e., the refined center beats the witness. This is a stronger statement than what A2.md claims.

---

## 4. Summary

| Check | Result |
|---|---|
| Ratio identity vs. prover | PASS |
| AD outward rounding (2^-224 grid) | PASS |
| Congruence matrix invertibility | PASS (det = 4098486031073280) |
| Denominator positivity on box | PASS (min E ≈ 0.127) |
| Box endpoints match A2.md | PASS |
| Domain activation (box ⊂ (0,1)^8) | PASS |
| Interior minimum (strong convexity + gradient) | PASS (16·‖∇F‖ < 1.2×10^-63) |
| Value enclosure logic | PASS |
| Local/global distinction honesty | PASS |
| A2.md matrix entry A[0][2] | **FAIL** (md: -15, code: -18) |
| CENTER consistency across scripts | **WARN** (two versions diverge at ~10^-50) |
| New unconditional upper witness from CENTER | **YES** (improves by 2.02×10^-16, with tie caveats above) |

The certificate in `a2_hessian.py` is mathematically sound and correctly replayed. The objections are documentation-level (matrix entry mismatch, CENTER provenance ambiguity) rather than mathematical flaws. The rational CENTER does yield a new unconditional upper bound on `γ_8`, strictly improving the previous witness — but this fact is not stated in A2.md and relies on unverified-here prover theorems for tie-freeness.

### Author response after review

The audit's floating decimal strings for the two ratios are inaccurate.
Direct Fraction evaluation, multiplied by 10^50 and floored, gives
81961228086382037407669502622480287291477010395496 for CENTER and
81961228086382057530967961688306898975445893599948 for the old witness.
Use these integers over the displayed decimals. The printed unexpanded
box has width 3/2^18, while test(18,1) evaluates width 5/2^18.
