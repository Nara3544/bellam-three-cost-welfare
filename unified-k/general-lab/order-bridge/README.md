# Order-bridge: FULL_ORDER at k≥9 for fully active attaining sellers

**Question.** The drop-nine audit (`../drop-nine/AUDIT.md` Findings 6.1–6.2) cites
`FULL_ORDER_REVIEW.md` objections as open gaps blocking the k=9 transfer of
FULL_ORDER. Are those objections still valid against the **current** sources, and
do all transitive count regimes and seams cover k=9 (m=8 positive hazards)?

**Answer.** No — both cited objections are **stale**. Checked against actual
sources (not the review):

* **Objection 1 (`.27` vs `.2696`)** is resolved. `verify_wide.py` line 27 uses
  `Q(26,100)`, not `Q(27,100)`. FULL_ORDER.md §2 (lines 81–85) now proves
  `A > .26` via `1+A+A²/2−κ(A+A²/4)` strictly decreasing and equal to
  `.033905` at `.26`. FULL_ORDER.md lines 147–149 ("Review clarification")
  explicitly state: "The `.27` cutoff of the initial version was invalid. The
  `.26` cutoff and counts above supersede it."
* **Objection 2 (SPLIT_JOINT use (a) unargued)** is resolved. FULL_ORDER.md
  lines 66–75 now supply the missing suffix-maximum argument: the block
  algorithm ends each block at the first maximum of its remaining suffix;
  before the first nonsingleton block every rank is a suffix maximum; if that
  block starts after the last strict drop, all intervening ranks tie Y_m; any
  earlier rank strictly below its suffix maximum would itself have begun a
  nonsingleton block. "The completion is thus ordered."

All transitive dependencies are either **count-free given the cap** (no
m-specific or k-specific constants in their checkers) or **explicitly
regime-covered at k=9** (SPLIT_JOINT's `(4.55, m=8)` regime). The cap transfer
`K_+ = 448146/100000 < 91/20` is sound. All 13 checkers replay and pass.

**Conclusion: FULL_ORDER is established at k≥9 for fully active attaining
sellers.** The exact remaining gap is **not** in FULL_ORDER but upstream: the
"fully active" premise itself (excluding inactive branches j=1,2 at k=9) remains
open in nine-lab — see §5.

---

## 1. Stale objection resolution (checked against actual sources)

### 1.1 Objection 1: `.27` cutoff — RESOLVED (now `.26`)

| Source | Evidence |
|--------|----------|
| `verify_wide.py:27` | `if gap and B<=Q(26,100):return True` — uses `.26` |
| `FULL_ORDER.md:81-85` | "The total hazard A exceeds `.26` since exp(A)≤κ(A+A²/4) … impossible for A≤.26 since 1+A+A²/2−κ(A+A²/4) is decreasing there and equals `.033905` at `.26`. Hence B>.26." |
| `FULL_ORDER.md:147-149` | "The `.27` cutoff of the initial version was invalid. The `.26` cutoff and counts above supersede it. FIRST_PROOF C10 is not a dependency." |

**Exact rational soundness of `.26`** (reproduced by `verify_order_bridge.py`):

* `f(A) = 1 + A + A²/2 − (91/20)(A + A²/4)`
* `f(26/100) = 6781/200000 = 0.033905` **exactly**
* `f'(A) = (−142 − 51A)/40 < 0` for all `A ≥ 0` — strictly decreasing
* Quadratic crossover (where `1+A+A²/2 = κ(A+A²/4)`): `A ≈ 0.2687225 > 0.26` (margin `≈ 0.00872`)
* Exp crossover (where `exp(A) = κ(A+A²/4)`): `A₀ ≈ 0.2696214 > 0.26` (margin `≈ 0.00962`)

For `A ≤ 0.26`: `f(A) ≥ f(0.26) > 0`, so `1+A+A²/2 > κ(A+A²/4) ≥ exp(A)`,
contradicting the FIRST_GLOBAL sandwich `exp(A) ≤ κ(A+A²/4)`. Hence `A > 0.26`
and `B ≥ A > 0.26`. **Sound.**

**Replay:** `python3 -B verify_wide.py` → `PASS 1/10 3007`, `PASS 1/8 2283`,
`PASS 3/20 5085` — matching current FULL_ORDER.md §2 (the stale review recorded
`2993/2257/4915` from the old `.27` version).

### 1.2 Objection 2: SPLIT_JOINT use (a) — RESOLVED (suffix-maximum argument at lines 66–75)

FULL_ORDER.md §2 now argues (lines 66–75):

> "In either use, all ranks strictly above the terminal profit level have
> normalized gain at most .17(1+r) in total by SPLIT_JOINT. Indeed the block
> algorithm ends each block at the first maximum of its remaining suffix.
> Before the first nonsingleton block every rank is therefore a suffix maximum.
> In particular if that block starts after the last strict drop, all intervening
> ranks tie Y_m. Any earlier rank strictly below its suffix maximum would itself
> have begun a nonsingleton block. The completion is thus ordered."

This directly answers the review's counter-scenario (block after the last strict
split with holes below the tail maximum): if the block starts after the last
strict drop, all intervening ranks **tie Y_m** (no holes), and any earlier rank
strictly below its suffix maximum would contradict "first" nonsingleton block.

### 1.3 Objection 3: §3 transfer sketch — ADDRESSED

FULL_ORDER.md now includes a "Review clarification" section (lines 147–163) and
an "Endpoint needed by the block repair and active reduction" section
(lines 165–195) spelling out the transfer steps: prefix/completed recursion
identification by induction on cost cells, the `c_{r*}` endpoint bound, the
one-sided comparison for perturbed ordered sellers, and the raw-agreement
interval `[1−x, U_m]`.

---

## 2. Transitive count regimes

Each FULL_ORDER dependency, its declared scope, and its k=9 (m=8) status:

| Dependency | Declared scope | Checker | Count regime | k=9 status |
|------------|---------------|---------|-------------|------------|
| TERMINAL_GLOBAL | k≥8 | `verify_terminal.py` | **count-free** (no m parameter) | Cap `K≤91/20` from k=8 witness; at k=9 drop-nine gives `K_+<91/20` ✓ |
| TOP_CONTACT | k≥8 | `verify_top_contact.py`, `verify_low_tail.py` | **count-free** | ✓ |
| TOP_FLOOR | k≥8 | `verify_top_floor.cpp` | **count-free** (`k=91/20`, no m) | ✓ |
| FIRST_GLOBAL | k≥8 | `verify_first_global.cpp` | **count-free** | ✓ |
| TAIL_MOTION | inherits TERMINAL_GLOBAL | `verify_tail.py`, `verify_prefix_cap.py` | **count-free** | ✓ |
| SPLIT_JOINT | k≥8 | `verify_split_joint.py` | **explicit regimes**: `(4.55,8)` k=8,9; `(4.44,11)` k=10..12; `(4.36,∞)` k≥13 | **regime (4.55,8) explicitly covers k=9** ✓ |
| UNIFORM | "uniformly in the number of costs" | `verify_uniform.py` | **count-free by design** | ✓ |
| GAP_CONTACT | k≥8 | `verify_gap.cpp` | **count-free** | ✓ |
| EXPOSURE | general in k (`m=k−1`) | foundational | general | ✓ |
| PREFIX_INTEGRAL | `j<m` | `verify_prefix_integral.py` | **count-free** | ✓ |

**Count-constant scan** (reproduced by `verify_order_bridge.py` §G): none of the
12 count-free checkers contain `powp(...,5/6/7/8)`, `inv7`/`inv8`, `454362`,
`448146`, literal `m=7`/`m=8`, or literal `k=8`/`k=9` outside comments.
`verify_split_joint.py` is the sole exception: it explicitly parameterizes by
`(κ, m)` with the quadratic corrections `p²/(2m)`, `P²/(2m)` guarded by `if m:`
(skipped when `m=0`, the unbounded regime).

---

## 3. Seams

### 3.1 Cap seam: `K_+ < 91/20`

All inherited theorems use `K ≤ 91/20 = 4.55` as an **upper** bound. At k=9,
drop-nine establishes `K_+ = 448146/100000 = 4.48146 < 4.55`. A lower actual cap
only makes upper-bound inequalities **easier** to satisfy. Exact identities
(reproduced by `verify_order_bridge.py` §F):

* `454362/100000 − K_+ = 777/12500`
* `1/(1+K_+) = 50000/274073 > 1/8`

### 3.2 SPLIT_JOINT regime seam at k=9/k=10

SPLIT_JOINT's regimes are `(4.55, m=8)` for k=8,9 and `(4.44, m=11)` for
k=10..12. At k=9: `m=8` exactly hits the `m≤8` boundary of the first regime, and
`K_+ < 4.55` satisfies the cap condition. k=9 is **inside** the `(4.55, 8)`
regime. The seam at k=10 (where `m=9 > 8` exits the first regime) does not
affect k=9.

### 3.3 Chamber constant seams

FULL_ORDER uses three chamber constants inherited from dependencies:

| Constant | Source | k=9 status |
|----------|--------|------------|
| `.03(1+r)` lower | TOP_FLOOR | count-free given cap ✓ |
| `.17(1+r)` upper | SPLIT_JOINT | regime `(4.55,8)` covers k=9 ✓ |
| `3/20` decline | FULL_ORDER §1 (`verify_decline.cpp`) | count-free given cap ✓ |

---

## 4. Checker replay results

All 13 checkers replayed on Apple clang 21.0.0 (arm64), one core
(`bash replay_checkers.sh`):

| Checker | Result | Expected |
|---------|--------|----------|
| `verify_decline.cpp` (FULL_ORDER §1) | `PASS 10255577` | `PASS 10255577` ✓ |
| `verify_wide.py` (FULL_ORDER §2) | `PASS 3007 / 2283 / 5085` | `3007/2283/5085` ✓ |
| `verify_terminal.py` (TERMINAL_GLOBAL) | `PASS 6363` | `PASS 6363` ✓ |
| `verify_top_floor.cpp` (TOP_FLOOR) | `PASS 11001893` | — ✓ |
| `verify_first_global.cpp` (FIRST_GLOBAL) | `PASS 11181047` | — ✓ |
| `verify_tail.py` (TAIL_MOTION) | `PASS 2645` | `PASS 2645` ✓ |
| `verify_prefix_cap.py` (TAIL_MOTION) | `PASS 3363` | `PASS 3363` ✓ |
| `verify_split_joint.py` (SPLIT_JOINT) | `PASS 2385 / 431 / 811` + witnesses | — ✓ |
| `verify_uniform.py` (UNIFORM) | `PASS 3565 / 5877` | — ✓ |
| `verify_gap.cpp` (GAP_CONTACT) | `PASS 11382787` | — ✓ |
| `verify_top_contact.py` (TOP_CONTACT) | `PASS 100 43 49 1703` | — ✓ |
| `verify_low_tail.py` (TOP_CONTACT) | `PASS 169` | `PASS 169` ✓ |
| `verify_prefix_integral.py` (PREFIX_INTEGRAL) | `PASS 22 28 8` | — ✓ |

Note: `verify_prefix_integral.py` requires Python 3.11+ (`sys.set_int_max_str_digits`);
the system `python3` is 3.9.6. Use `python3.11` if available.

---

## 5. Exact remaining gap (outside FULL_ORDER)

FULL_ORDER at k≥9 for **fully active attaining** sellers is established (§§1–4).
The "fully active" condition is a **hypothesis** of FULL_ORDER, not a conclusion.
The exact remaining gap is upstream:

* **Inactive branches j=1,2 at k=9 are not excluded.** The nine-lab README lists
  "Exclude all remaining inactive configurations (one or two inactive positive
  ranks)" as open. Without this, one cannot conclude "fully active" (j=0) from
  attainment alone, so FULL_ORDER cannot be **invoked** at k=9 for unrestricted
  attaining sellers. The 8-cost ONE_INACTIVE and MAP_R5 machinery has not been
  transferred to k=9. (drop-nine/AUDIT.md Finding 6.3.)
* **Diagonal global minimum at k=9** (exterior band `0.090 < a_8 < 0.248`,
  nine-lab/k9-exterior) remains open independent of the off-diagonal reduction.

These are **not** gaps in FULL_ORDER itself. They are gaps in the surrounding
reduction chain that would allow FULL_ORDER to be applied.

---

## Reproduction

```sh
cd unified-k/general-lab/order-bridge

# 1. Source-level checks (stale objections, count regimes, cap transfer):
python3 -B verify_order_bridge.py

# 2. Full checker replay (all 13 transitive dependency checkers):
bash replay_checkers.sh
```

`verify_order_bridge.py` checks, from actual sources:
(A) `.26` cutoff soundness (exact rational: `f(0.26)=6781/200000`, crossovers);
(B) FULL_ORDER.md lines 66–75 suffix-maximum argument;
(C) FULL_ORDER.md Review clarification (`.27`→`.26`);
(D) `verify_wide.py` uses `Q(26,100)` not `Q(27,100)`;
(E) SPLIT_JOINT regime `(4.55,8)` covers k=8,9;
(F) cap transfer `K_+ < 91/20`;
(G) all 12 count-free checkers contain no count-specific constants.

`replay_checkers.sh` compiles and runs all 13 checkers from
`unified-k/wave3/teamB_localization/`.
