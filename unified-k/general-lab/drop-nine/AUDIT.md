# Independent audit: drop-nine inv8 cover against eight-lab/order-split-witness-cap and upstream FULL_ORDER

Auditor: independent replay on Apple clang 21.0.0 (arm64), one core, no git, no delegation.
Date: 2026-12-21. Scope: falsify water filling, hidden count constants, directions, cap, seams;
identify missing premises between fully active and diagonal at k=9.

## 1. Source comparison (inv8 vs inv7)

`diff -u` of `verify_order_split_witness_cap_inv8.cpp` against
`../../eight-lab/order-split-witness-cap/verify_order_split_witness_cap.cpp` shows exactly
four changes, nothing else:

| # | Location | inv7 (8-cost) | inv8 (9-cost) |
|---|----------|----------------|----------------|
| 1 | Header comment | `K <= 454362/100000` | `K <= 448146/100000`, "at most eight positive hazards" |
| 2 | `inv7`→`inv8` divisors | `/7`, `/6`, `/5` | `/8`, `/7`, `/6` |
| 3 | `inv7`→`inv8` powers | `powp(...,7)`, `powp(...,6)`, `powp(...,5)` | `powp(...,8)`, `powp(...,7)`, `powp(...,6)` |
| 4 | Cap initializer (line ~105) | `I(454362)/100000` | `I(448146)/100000` |
| 5 | Three call sites | `inv7(A,u.l)`, `inv7(A,u.l,b.l)`, `inv7(A,u.l,B.l)` | `inv8(...)` same signatures |

SHA-256 of the audited source: `5e7db4e738974a8e50b84cfbf9eb00785afebbeac5b9398afa586457c1d5aa3f`
(matches README). Every other byte — interval arithmetic (`lo`/`hi`/`operator+`/`-`/`*`/`/`),
`exp1` (degree-10 Taylor), `log_finite` (degree-23 atanh, log2 bracket, 2^-42 tail), `logR`,
`integral`, the entire `test()` function, `cover`, `prefix`, `decline`, `hazard` lambdas,
`rec`, `main` startup checks — is byte-identical to the audited 8-cost source.

**Finding 1.1:** No hidden count constant exists outside `inv8`. The chamber constants
`.03(1+r)`, `.17(1+r)`, `3/20` are inherited from TOP_FLOOR/SPLIT_JOINT/FULL_ORDER with
declared k≥8 scope (FULL_ORDER.md line 3: "k≥8"; SPLIT_JOINT.md line 71: "(4.55,8) for k=8,9").
The loop counts (4 iterations, 3 iterations, degree-10/23) are refinement parameters, not
seller-hazard counts. The node guard `150000000` and width guard `1e-6` are computational
guards, not mathematical constants.

## 2. Water-filling falsification (inv8 soundness)

See [audit_waterfilling.py](audit_waterfilling.py) for the full script.

**Method.** Exact rational mirror of the C++ `inv8` compared against (a) an independent
KKT/water-filling derivation written from first principles (different code path), and
(b) 100–500 random feasible vectors per input (each must be ≥ inv8 for inv8 to be a valid
lower bound). Tested 2062 inputs: systematic grid (A0 ∈ {0.1,...,2.0} × u,b ∈ {0,...,0.9}),
17 branch-boundary edge cases (u = A0/8 ± ε, b = t1 ± ε, A0 < u, A0 < u+b, A0 = u+b, u = b,
u = 0), and 1000 random fuzz cases.

**Result:** 2062/2062 passed. No input found where inv8 exceeds the true minimum or where
a random feasible vector falls below inv8. The three-branch structure (0/1/2 pinned floors)
matches the KKT conditions for minimizing the convex sum Σ −log(1−a_i) subject to
Σ a_i ≥ A0 and coordinate floors.

**Interval direction analysis.** The C++ pins a floor only when `u > t0.h` (resp. `b > t1.h`),
i.e. when the floor's lower endpoint exceeds the water-level interval's *upper* endpoint.
Since `t0.h ≥ A.l/8` (outward rounding), `u > t0.h` implies `u > A.l/8` definitely, so pinning
is necessary. When the comparison is ambiguous (`u ≤ t0.h` but possibly `u > A.l/8` in exact
arithmetic), the code drops the floor, which *enlarges* the feasible set and can only *decrease*
the computed minimum — preserving a valid lower bound. The same logic applies at the second
floor (`b` vs `t1.h`). No unsound acceptance path found.

**Finding 2.1:** inv8 is consistent with being a sound lower bound on 1/q at m ≤ 8 positive
hazards. The README's water-filling proof sketch (pairwise averaging + convexity of −log(1−a))
is correct. The exact values quoted in the README reproduce:
`inv8(4/5,0) = (10/9)^8 = 100000000/43046721` and
`inv8(1,1/2,1/4) = 509607936/148035889`.

**Finding 2.2 (confirmed from upstream):** inv8 is strictly weaker than inv7 at identical
inputs (CE-3a in `../drop/replay.py`): `2.323057312541877 < 2.338538119839222` at A0=4/5.
The refinement is load-bearing (CE-3b): inv7 exceeds the count-free `exp(A−u)/(1−u)` bound
in the same `max()`. So the inv8 cover is strictly weaker than the inv7 cover at the same cap;
the lower cap K_+ = 448146/100000 (vs 454362/100000) is what compensates.

## 3. Cap verification

The README's standalone exact-rational check was run independently and passed:

```
U_9^new/(1−U_9^new) < K_{w,9} < K_+ < 568/125 < 91/20
K_+ − K_{w,9} = 8629309333/10^16
454362/100000 − K_+ = 777/12500
K_+/(1+K_+) = 224073/274073
1/(1+K_+) = 50000/274073 > 1/8
```

where K_+ = 448146/100000 = 4.48146, K_{w,9} = 44814591370690667/10^16 ≈ 4.481459137069066.

**Finding 3.1:** The cap chain is exact. K_+ = 4.48146 is *lower* than the 8-cost cap
4.54362, reflecting the stricter 9-cost witness bound. Since all inherited theorems
(FIRST_GLOBAL, TOP_FLOOR, FULL_ORDER, UNIFORM, SPLIT_JOINT) use cap 91/20 = 4.55 as an
*upper* bound on K, a lower actual cap only makes their inequalities easier to satisfy.
The cap transfer is sound.

**Finding 3.2 (scope caveat):** The cap is *cap-conditional*, not an actual-odds
identification. At k=9 the actual attaining odds κ_9 are unknown (only γ_9 < U_9^new is
known). The cover rejects first drops at the cap K_+, which is valid because the actual
odds are strictly below K_+ (by the witness + strict decrease of γ_k). This is the same
logical structure as the 8-cost witness-cap variant, not a new assumption.

## 4. Slice coverage and seams

30 slices of width 1/16 cover A ∈ [1/8, 2] with r ∈ [0,4], u ∈ [0,1], H ∈ [0,128].
Verified: slices are adjacent (slice j ends where slice j+1 begins), no gaps, and the C++
float boundaries `.125 + j/16.` match the exact rational values 1/8 + j/16 for all j = 0..29.

**Finding 4.1:** No seam gaps. The box A ∈ [1/8, 2] is a superset of the inherited actual
box A ∈ (1/8, 9/5) (since K_+ < 91/20 implies exp(A)−1 < K ≤ 91/20 gives A < log(111/20)
≈ 1.714 < 9/5 = 1.8, and A ≥ 1/(K+1) > 20/111 ≈ 0.180 > 1/8 = 0.125). The cover box is
conservative in the correct direction.

## 5. Independent replay: all 30 slices

Compiled with `g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -fno-pie -no-pie`
(Apple clang 21.0.0, arm64; only the expected `-no-pie` deprecation warnings). Each slice
run sequentially, one core. All 30 passed; every node count matches the README exactly:

| Slice | README | This audit | | Slice | README | This audit |
|-------|--------|-----------|---|-------|--------|-----------|
| 0 | 6643703 | 6643703 | | 15 | 981 | 981 |
| 1 | 820911 | 820911 | | 16 | 475 | 475 |
| 2 | 303647 | 303647 | | 17 | 435 | 435 |
| 3 | 150911 | 150911 | | 18 | 409 | 409 |
| 4 | 64091 | 64091 | | 19 | 295 | 295 |
| 5 | 79353 | 79353 | | 20 | 269 | 269 |
| 6 | 85471 | 85471 | | 21 | 121 | 121 |
| 7 | 81931 | 81931 | | 22 | 109 | 109 |
| 8 | 76443 | 76443 | | 23 | 103 | 103 |
| 9 | 38233 | 38233 | | 24 | 95 | 95 |
| 10 | 11839 | 11839 | | 25 | 91 | 91 |
| 11 | 4827 | 4827 | | 26 | 91 | 91 |
| 12 | 2001 | 2001 | | 27 | 39 | 39 |
| 13 | 1255 | 1255 | | 28 | 39 | 39 |
| 14 | 1061 | 1061 | | 29 | 39 | 39 |

Total: **8,369,268** (matches README). Subtotals 0–4: 7,983,263; 5–8: 323,198;
9–15: 60,197; 16–29: 2,610 — all match.

The upstream `../drop/replay.py` also passed all parts (exact rational: cap chain, CE-1/2/3,
k=9 raw telescoping at m=8, dual-number adjoint identity, CE-2 first-drop profile inside
the cover box with S_raw > 1 at in-gap odds).

**Finding 5.1:** The cover passes at k=9 with inv8 and the lower cap. The node count
(8,369,268) is *lower* than the 8-cost inv7 run (10,169,124), consistent with the lower
cap making rejections easier despite inv8 being weaker than inv7.

**Finding 5.2 (platform caveat):** Counts are platform-specific (Apple clang 21.0.0 arm64
vs the 8-cost Linux x86_64 g++ 14.2.0). The README correctly states counts are "local
observed counts, not a cross-platform constant." The mathematical content (PASS/FAIL per
slice) is platform-independent under the stated IEEE binary64 contract; the exact node
counts are not.

## 6. Missing premises: fully active → diagonal at k=9

The drop-nine cover addresses exactly one step in the chain from "fully active ordered
seller" to "diagonal family member." The full chain and its k=9 status:

```
ATTAINMENT (k=9)          → attaining normalized pair          [inherited, not re-proved]
  ↓
Branch exclusions j=8,4..7,3  → at least 6 live ranks          [nine-lab: VERIFIED]
Branch exclusions j=1,2       → fully active (j=0)             [*** OPEN at k=9 ***]
  ↓
FULL_ORDER (k≥8 declared)     → ordered profits Y_1≥...≥Y_m    [*** premises unconfirmed at k=9 ***]
  ↓
First-drop cover (ORDER_ROWS+ORDER_SPLIT+inv8 cover)           [*** DONE by drop-nine ***]
  ↓
ACTIVE_REDUCTION step 4       → all Y_i equal → diagonal       [*** scope unconfirmed at k=9 ***]
  ↓
DIAGONAL_TELESCOPING Thm 2,4  → B_9 − κL_9 = 0, L_9 > 0       [raw identity verified; envelope needs FULL_ORDER]
  ↓
Global diagonal minimum       → sharp γ_9                      [*** OPEN: exterior band 0.090<a_8<0.248 ***]
```

### 6.1 FULL_ORDER premises at k=9 (the critical gap)

FULL_ORDER.md declares "k≥8" scope (line 3), which nominally includes k=9. But its proof
depends on the following upstream results, none of which have been independently confirmed
at k=9 (m=8 positive hazards):

| Dependency | Role in FULL_ORDER | k=9 status |
|------------|--------------------|------------|
| TERMINAL_GLOBAL | Terminal tie Y_{m−1}=Y_m; root rectangles for H bound (2) | Not replayed at k=9 |
| TOP_CONTACT §§1–5 | Block repair; suffix-record structure | Not replayed at k=9 |
| TOP_FLOOR | Lower chamber bound .03(1+r); δ lower bound | Checker count-free given cap (source inspection only) |
| FIRST_GLOBAL | Chamber constants; exp(A) ≤ κ(A+A²/4) sandwich | Checker count-free given cap (source inspection only) |
| TAIL_MOTION (1) | Decline inequality (1) in §1 | Not replayed at k=9 |
| SPLIT_JOINT | .17(1+r) prefix cap | Regime (4.55, m=8) covers k=9 (SPLIT_JOINT.md:71) |
| UNIFORM | Strict slope for ordered completion (§2) | Not replayed at k=9 |
| GAP_CONTACT | ν lower bound in verify_decline.cpp | Not replayed at k=9 |
| EXPOSURE | Activation premise | Not replayed at k=9 |

The two FULL_ORDER checkers (`verify_decline.cpp`, `verify_wide.py`) use cap 91/20 and were
inspected by `../drop/README.md` §3 as "count-free given cap," but this was source inspection,
not a replay at m=8 parameters. The `../drop/README.md` §5 item 2 explicitly lists confirming
these scopes as an open step.

**Finding 6.1:** FULL_ORDER's k≥8 declaration is necessary but not sufficient for k=9.
Each transitive dependency must be individually confirmed at m=8 positive hazards. None has
been replayed at k=9 by this audit or (per `../drop/README.md`) by the precursor analysis.

### 6.2 FULL_ORDER_REVIEW objections affect the k=9 transfer

The existing `FULL_ORDER_REVIEW.md` raised two objections that bear on k=9:

* **Objection 1 (.27 vs .2696):** §2's "A exceeds .27" is numerically false; the correct
  crossover is A₀ ≈ 0.26962. The review verified that replacing `.27` with `.2696` gives
  identical counts, but the document as written still states `.27`. At k=9 this affects
  the `B > .27` lower bound used in verify_wide.py's small-B exclusion.
* **Objection 2 (SPLIT_JOINT use (a) unargued):** For the repaired-block use case, the
  claim that pre-terminal normalized gain ≤ .17(1+r) "by SPLIT_JOINT" is not argued when
  the first nonsingleton block lies after the last strict split. This gap is independent
  of k but must be closed before FULL_ORDER can be invoked at any k ≥ 8.

**Finding 6.2:** Even at k=8, FULL_ORDER has two open review objections. At k=9 these
compound with the unconfirmed dependency scopes above.

### 6.3 Inactive branches j=1,2 at k=9

The nine-lab README states: "Exclude all remaining inactive configurations (one or two
inactive positive ranks)" remains open. Without excluding j=1 and j=2, one cannot conclude
"fully active" (j=0), so the entire fully-active → diagonal chain (including the drop-nine
cover) cannot be invoked at k=9. The drop-nine cover is necessary but not sufficient for
the k=9 unrestricted reduction.

**Finding 6.3:** The drop-nine cover does not and cannot close the j=1,2 inactive branches.
These require separate arguments (the 8-cost ONE_INACTIVE and MAP_R5 machinery has not been
transferred to k=9).

### 6.4 ACTIVE_REDUCTION and DIAGONAL_TELESCOPING at k=9

The algebraic core is count-independent: `../drop/replay.py` Part 3 verifies the raw
telescoping identity 1−S_raw = B_9 − K·L_9 exactly at m=8 on the 9-cost witness diagonal,
and the dual-number adjoint identity ∂S_raw/∂Y_j = q·a_j·J_j at m=8 with a strict drop.
However, the *envelope* identification (S_raw = S = 1 through U_m) requires FULL_ORDER's
raw monotonicity on [s, U_m], which is unconfirmed at k=9 (Finding 6.1). The structural
reduction in ACTIVE_REDUCTION step 4 also inherits this dependency.

**Finding 6.4:** The algebraic identities transfer to k=9; the analytic envelope and
structural reduction do not yet have confirmed k=9 scope.

### 6.5 Diagonal global minimum at k=9

Independent of the off-diagonal reduction, the global minimum within the 9-cost diagonal
family remains open, including the exterior band 0.090 < a_8 < 0.248 (nine-lab/k9-exterior).
No sharp γ_9 follows from the drop-nine cover alone.

## 7. Summary of findings

| # | Finding | Severity |
|---|---------|----------|
| 1.1 | No hidden count constants outside inv8; diff is minimal and clean | Info |
| 2.1 | inv8 water-filling is sound (2062/2062 falsification tests pass) | Info |
| 2.2 | inv8 strictly weaker than inv7; lower cap compensates | Info |
| 3.1 | Cap chain exact; lower cap is safe for inherited theorems | Info |
| 3.2 | Cap-conditional, not actual-odds identification at k=9 | Caveat |
| 4.1 | No slice seam gaps; cover box is conservative superset | Info |
| 5.1 | All 30 slices independently replayed; counts match README exactly | Info |
| 5.2 | Node counts are platform-specific; PASS/FAIL is not | Caveat |
| 6.1 | FULL_ORDER's k=9 scope unconfirmed: 9 transitive dependencies not replayed at m=8 | **Gap** |
| 6.2 | FULL_ORDER_REVIEW Objections 1 (.27 cutoff) and 2 (SPLIT_JOINT use (a)) remain open | **Gap** |
| 6.3 | Inactive branches j=1,2 open at k=9; "fully active" not reachable | **Gap** |
| 6.4 | ACTIVE_REDUCTION/DIAGONAL_TELESCOPING envelope needs FULL_ORDER at k=9 | **Gap** |
| 6.5 | Diagonal global minimum at k=9 open (exterior band 0.090<a_8<0.248) | **Gap** |

**Conclusion.** The drop-nine inv8 cover is arithmetically sound: the source diff is minimal,
the water-filling lower bound survives falsification, the cap identities are exact, slice
coverage is seamless, and all 30 slices independently replay with matching counts. The cover
closes exactly one step — the first-strict-drop exclusion at the witness cap — in the chain
from fully active to diagonal at k=9. It does not close the inactive branches j=1,2, does not
confirm FULL_ORDER's transitive dependency scopes at m=8, and does not address the diagonal
global minimum. The README's own "Gaps" section accurately discloses these limitations.
