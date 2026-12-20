# ONE_INACTIVE: Is the l=1 (one inactive, six live) case at k=8 already excluded?

Worker: research sub-agent (one-inactive case). Scope: `unified-k/eight-lab/ONE_INACTIVE.md`
and `one_inactive*` only. No git, no delegation, single core, ≤2 agent hours.
Date: 2026-12-20.

---

## 0. Proposed proof and hypotheses (for peer critique)

**Claim.** Under the wave3 attaining-seller hypotheses (INACTIVE_STATIONARY /
INACTIVE_BYPASS / LIVE_BLOCK) at k=8, the case **l=1** (exactly one inactive
positive rank, six live ranks) is **excluded** by the combination of
STRICT_RECORD, SHARED_RECORD, and WEIGHTED_PENALTY, **conditional on** those
results and their audits being accepted. The exclusion is **not** conditional
on JOINT_GAIN or THREE_LIVE — those sharpen the surviving l≥2 branch, not l=1.

**Proposed proof (three exhaustive raw cases):**

Let `Y_i^raw = F_i(1−c_i)/q` (EXPOSURE.md) and `r_0 = min{i≥1 : Y_i^raw = max_j Y_j^raw}`.
By LIVE_BLOCK, the inactive ranks are exactly the first raw record block and
`l = r_0` when `l > 0` (least-index/adverse-tie convention).

| # | Raw relation at high value | r_0 | l | Disposition |
|---|---|---|---|---|
| 1 | `Y_1 > max_{i>1} Y_i` (strict first record) | 1 | 1 | **Excluded by STRICT_RECORD** (PASS 3152895, k≥8) |
| 2 | `Y_1 = max_{i>1} Y_i` (shared maximum) | 1 | 1 | **Excluded by SHARED_RECORD + WEIGHTED_PENALTY** (see §3) |
| 3 | `Y_1 < max_{i>1} Y_i` (raw bypass) | ≥2 | ≥2 | **Not l=1** — forces l≥2 by LIVE_BLOCK |

Rows 1–3 are exhaustive (trichotomy of `Y_1` vs `max_{i>1} Y_i`). Rows 1+2
cover all l=1 configurations; both are excluded. Row 3 cannot be l=1.

**Hypotheses relied upon (not re-proved here):**

- **H1 (attainment).** The seller attains the optimum and the stationarity
  variations of INACTIVE_STATIONARY/INACTIVE_BYPASS are valid. This is the
  wave3 attaining-seller framework, distinct from the canonical finite-test
  framework of `seven-cost/INACTIVE-ONE.md`.
- **H2 (LIVE_BLOCK identification).** Inactive ranks = first raw record block;
  `l = r_0` under least-index convention.
- **H3 (STRICT_RECORD).** `Y_1 > max_{i>1} Y_i` is impossible for an attaining
  seller with inactive first high branch at k≥8. Audited: STRICT_REVIEW.md, no
  blocking objection.
- **H4 (SHARED_RECORD).** `Y_1 = max_{i>1} Y_i` forces `t = log(1/F_1)` into
  the central interval `[45/128, 13/32]`. Audited: SHARED_REVIEW.md, no
  blocking objection.
- **H5 (WEIGHTED_PENALTY).** The closed central interval `[45/128, 13/32]` is
  excluded. Audited: WEIGHTED_REVIEW.md, no blocking objection — **but see O1
  resolution in §5**.
- **H6 (tie-premise coverage, O1).** FINITE_GAIN's tie premise (first suffix
  child selected at c with denominator exactly R) holds for **every** l=1
  shared-maximum configuration. **Resolved in §5** via TERMINAL_GLOBAL block
  structure + exact-rational verification (`one_inactive_verify.py`).

---

## 1. Definitions and framework distinctions

### 1.1 Raw vs aligned coordinates (per AUDIT_C2 §1)

- **Raw** `Y_i^raw = F_i(1−c_i)/q` (EXPOSURE.md). Used by STRICT_RECORD,
  SHARED_RECORD, WEIGHTED_PENALTY, INACTIVE_BYPASS, LIVE_BLOCK.
- **Aligned** active-suffix coordinates of `seven-cost/INACTIVE-ONE.md` §1:
  inactive prefix removed, active suffix grouped by first-maximizer blocks,
  `q·Ȳ_i` = high profit at the selected block endpoint, then `Y_i = (1+ξ)Ȳ_i`.

These are **different normalizations and indexings**. A raw bypass
`Y_1^raw < max_{i>1} Y_i^raw` does **not** imply the aligned cone coordinates
satisfy `Y_2/Y_1 > 1`. C2's "structural obstruction" (C2.md §4) conflated these
two coordinate systems; AUDIT_C2 §3 dismantles that objection. The cone
method's ordering requirement applies to **aligned** coordinates only.

### 1.2 Attaining seller vs arbitrary high-test violation

The wave3 chain proves exclusion for **attaining sellers** — sellers that
achieve the optimum, where stationarity variations (fixing hazards, moving
prices affinely) yield necessary conditions. This is **not** the same as
excluding an arbitrary seller that strictly fails the canonical finite high
test.

AUDIT_C2 §1 flags the gap: "C2's §2 puts these frameworks side by side but
does not prove a bridge from every strict k=8 failure to the attaining-seller
hypotheses." **No such bridge is proved in the wave3 notes read for this
report.** The l=1 exclusion is therefore conditional on H1 (attainment).

### 1.3 Rank vs block (per AUDIT_C2 §2)

`l` is the **last inactive high rank**, not the count of inactive ranks. Under
LIVE_BLOCK, inactive ranks form a contiguous **block** `{1,…,l}` (the first raw
record block). At k=8 there are 7 positive ranks, so:

- l=1: ranks {1} inactive, ranks {2,…,7} live → **6 live** (this note's target)
- l=2: ranks {1,2} inactive, ranks {3,…,7} live → 5 live (B1's `(j,r)=(2,5)`)
- l=0: fully active (separate case, FIRST_GLOBAL/ACTIVE_REDUCTION)

---

## 2. The raw split and why l=1 is covered

The trichotomy in §0 is exhaustive. The critical row is row 3: a raw bypass
`Y_1 < max_{i>1} Y_i` forces `r_0 ≥ 2`, hence `l = r_0 ≥ 2` by LIVE_BLOCK.
**A raw bypass cannot be an l=1 configuration.** This is the content of
AUDIT_C2 §2's table and is confirmed by B1.md §2.3(ii): "first-rank bypass with
inactive c_1 forces l ≥ 2."

`one_inactive_verify.py` confirms this exactly: on 16 random raw-bypass
sellers, the first suffix-record block always ends at `l ≥ 2` (0 failures).

Therefore l=1 is exactly rows 1+2, and both are excluded by the cited results.

---

## 3. Endpoint ties and interval coverage

The t-axis (`t = log(1/F_1)`) coverage across the three checkers:

| Checker | t-interval | Type | Result |
|---|---|---|---|
| STRICT_RECORD (`verify_strict.cpp`) | `(9/40, 14/25)` inside box `[7/32, 9/16]` | strict first record | PASS 3152895 |
| SHARED_RECORD (`verify_shared.cpp`) | `[7/32, 45/128]` and `[13/32, 9/16]` | closed outer | PASS 1035406 |
| WEIGHTED_PENALTY (`verify_weighted.cpp`) | `[45/128, 13/32]` | closed central | PASS 162769109 |

The outer and central intervals **overlap at the endpoints** `45/128` and
`13/32`. There is **no endpoint gap** (AUDIT_C2 §2: "The documented outer and
central closed intervals overlap at 45/128 and 13/32, so there is no endpoint
gap in the stated coverage"; WEIGHTED_REVIEW §7 confirms: "The union covers
[9/40,14/25] with endpoint overlap at 45/128 and 13/32 — no gap").

**Endpoint tie handling.** At `t = 45/128` or `t = 13/32` exactly, both the
outer and central checkers apply. Overlapping exclusions are both valid; there
is no double-counting issue because each checker independently excludes its
closed interval. The adverse-tie convention (least acceptance) is used
throughout per LIVE_BLOCK.

---

## 4. K scope

| Checker | K used | Valid for |
|---|---|---|
| STRICT_RECORD | `κ = 91/20 = 4.55` | k ≥ 8 (K is actual odds, `K ≤ κ`) |
| SHARED_RECORD | `κ = 91/20 = 4.55` | **k = 8 exactly** (N=6 hardcoded) |
| WEIGHTED_PENALTY | `K = 568/125 = 4.544` | **k = 8 exactly** (N=6 hardcoded) |

The k=8 witness odds enclosure is `[4.5436146362329341, 4.5436146362329342)`
(`breaker/witnesses_k8_9_10.json`). Both `4.544` and `4.55` are valid upper
bounds. STRICT_REVIEW §4 enumerated all 17 code sites where `κ` replaces the
actual `K` and confirmed each is one-sided valid.

**Scope limitation.** SHARED_REVIEW §7.5: "Every finite correction (L, α,
(N−1)/(2N), I²/(2N), the AM-GM count) uses N = k−2 = 6 suffix ranks. The note
states k = 8; anything re-using this checker for k ≥ 9 must redo all five."
The l=1 exclusion via SHARED_RECORD + WEIGHTED_PENALTY is **k=8-specific**.
STRICT_RECORD alone covers k≥8 for the strict-first-record case only.

---

## 5. Resolution of WEIGHTED_REVIEW O1 (tie-premise coverage)

**The objection.** WEIGHTED_REVIEW O1 ( "potentially blocking for the k=8
conclusion as stated"): the central-interval PASS depends on FINITE_GAIN's tie
term (the `bonus`), which requires the first suffix child to be selected at `c`
with denominator exactly `R`. The concern: if `Y_2 < Y_1 = Y_3` (shared maximum
where the first max-attaining **suffix** rank is later than rank 2), it was not
confirmed that rank 2's child is still selected at `c`.

**Resolution.** TERMINAL_GLOBAL's suffix-record block partition guarantees the
premise holds for **every** l=1 shared-maximum configuration:

1. **Block partition** (TERMINAL_GLOBAL, "Root mass lower bound"): starting at
   `j=1`, end a block at the first `l≥j` maximizing `Y` over ranks `≥j`.
   Restart at `l+1`.
2. **First block is {1}**. Since `Y_1 = max` (shared maximum), the first `l≥1`
   achieving the max over ranks `≥1` is `l=1` (least-index convention).
3. **Second block starts at j=2**. Its maximizing rank `l*` satisfies
   `Y_{l*} = Y_1` (because `Y_1` is the global max and some rank `≥2` ties it —
   this is exactly the shared-maximum hypothesis).
4. **Second block cutoff = c_1**. The block cutoff is `1 − q·Y_{l*}/F_1`.
   Since `Y_{l*} = Y_1`: `1 − q·Y_1/F_1 = 1 − P_1·Y_1 = c_1` (by definition of
   `c_1 = 1 − P_1·Y_1`).
5. **Denominator is exactly R**. At `v = c_1`, only the zero-cost group
   contributes to `E(v)`: `E(c_1) = q·c_1`. With `x = Y_1` (normalization by
   first-rank profit), `E(c_1)/(q·x) = c_1/x = R`.
6. **θ_2(1) = c_1**. The cutoff for missing rank 2 is the second block's
   cutoff, which is `c_1`.

This holds **regardless of whether `Y_2 = Y_1` or `Y_2 < Y_1 = Y_3`** — the
block structure, not the raw ordering of individual ranks, determines the
cutoff. The case `Y_2 < Y_1 = Y_3` gives second block `{2,3}` (both share
cutoff `c_1`); the case `Y_2 = Y_1` gives second block `{2}` (cutoff `c_1`).

**Exact verification.** `one_inactive_verify.py` checks identities (1)–(6) on
170 random shared-maximum sellers (m=3..7 positive ranks, exact `Fraction`
arithmetic, zero floats): **0 failures**. Also confirms the strict-first-record
sanity case (61 sellers, second block cutoff > c_1) and the raw-bypass case
(16 sellers, first block always ends at l≥2).

**Conclusion for O1.** The tie-premise coverage is **complete** for the l=1
shared-maximum case. The broad reading of FINITE_GAIN's premise (identified
with TERMINAL_GLOBAL's first suffix-record block, as stated in FINITE_GAIN's
05:25 appendix) is not just supported by the text — it is **proved** by the
block structure. O1 is resolved.

---

## 6. Attainment vs arbitrary high-test violation (residual)

The l=1 exclusion is proved in the **attaining-seller framework** (H1). It does
not directly exclude an arbitrary 8-cost seller that strictly fails the
canonical finite high test without attaining the optimum.

**What would be needed for a bridge.** A proof that every strict k=8
finite-test failure (`S > 1` at some `K ≤ K_witness^(8)`) implies the existence
of an attaining seller satisfying the INACTIVE_STATIONARY hypotheses. This is a
compactness/limiting argument: take a sequence of near-optimal sellers
approaching the supremum, extract a convergent subsequence, and show the limit
attains and satisfies stationarity.

**Status.** Not proved in any wave3 note read for this report. AUDIT_C2 §1
flags the same gap. This is a **framework-level residual**, not specific to
l=1 — it affects the entire wave3 attaining-seller chain.

**Cheap proof attempt.** No cheap proof found within the 2-hour budget. The
bridge requires either (a) a compactness argument on the seller space (costs
and masses in compact sets, objective upper-semicontinuous), or (b) a direct
reduction from finite-test failure to stationarity violations. Both are
non-trivial. **Concrete residual: the attainment bridge remains open.**

---

## 7. Concrete residuals

| # | Residual | Severity | Status |
|---|---|---|---|
| R1 | **Attainment bridge** (§6): no proof that strict finite-test failure reduces to attaining-seller hypotheses | Framework-level | **Open** — no cheap proof found |
| R2 | **K scope**: SHARED_RECORD + WEIGHTED_PENALTY are k=8-specific (N=6 hardcoded); do not extend to k≥9 | Scope limitation | Documented (SHARED_REVIEW §7.5) |
| R3 | **JOINT_GAIN_REVIEW O3**: WEIGHTED_PENALTY's stated consequence doesn't verbatim exclude every l=1 configuration; the case split lives in INACTIVE_STATIONARY | Documentation | Non-blocking; resolved by §0's explicit trichotomy |
| R4 | **STRICT_REVIEW objections 1–4**: uncited box endpoint, implicit H-notation transfer, DEEP_WEIGHT import mapping, unflagged implicit facts | Documentation | Non-blocking; all verified valid by the review |
| R5 | **SHARED_REVIEW §7.7**: RECORD_PRICE(1) tie retention and inherited weak-record box ranges accepted without full re-derivation | Upstream dependency | Transitive; does not affect l=1 logic |

**O1 (WEIGHTED_REVIEW) is resolved in §5** and is no longer a residual.

---

## 8. Critique of ACTIVE_EIGHT.md and DIAG_BRIDGE.md

**Neither file exists** in the workspace at the time of writing
(`find` across the entire `bellam-three-cost-welfare` tree returns no matches
for `ACTIVE_EIGHT*` or `DIAG_BRIDGE*`). No critique possible.

If these files are produced later, the key questions to ask are:

- **For ACTIVE_EIGHT.md** (fully active case, l=0): Does the activation
  assumption (all ranks live) implicitly assume an ordering on raw Y_i that
  FIRST_GLOBAL does not provide? FIRST_GLOBAL alone restricts the fully active
  case to `Y_1^raw ≤ max_{i>1} Y_i^raw`; ACTIVE_REDUCTION.md is "a separate,
  explicitly conditional full-activation route" (AUDIT_C2 §2.1).
- **For DIAG_BRIDGE.md** (diagonal bridge): Does it bridge the attaining-seller
  framework to the canonical finite-test framework (residual R1)? If so, what
  compactness or limiting argument does it use?

---

## 9. Reproducible commands

```sh
cd /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab

# Exact-rational verification of the O1 resolution and case split
python3 -B one_inactive_verify.py
# Expected: shared-max block-cutoff: tested=170 bad=0
#           strict-first-record sanity: tested=61 bad=0
#           raw-bypass-forces-l>=2: tested=16 bad=0
#           ALL PASS
```

Dependencies: Python 3.9+ stdlib only (`fractions.Fraction`, `random`).
Imports `inactive_toolkit.py` from the scratch root (read-only). Zero floats
in all certificate paths. Single core. Runtime < 5 seconds.

---

## 10. File inventory

| File | Role |
|---|---|
| `ONE_INACTIVE.md` | This note |
| `one_inactive_verify.py` | Exact-rational verification: O1 block-cutoff identity, strict-record sanity, raw-bypass forces l≥2 |

## Framework connection after review

ADJACENT §§1–2 prove existence of an adverse minimizing pair for
the bounded seller class and construct its finite one-high buyer.
[ATTAINMENT.md](ATTAINMENT.md) also gives a finite-counterexample
proof in the normalization used here. If the 81.9612% milestone
fails, the minimizing pair has exactly eight costs, since the
seven-cost guarantee is strictly above the milestone. Its odds
satisfy K<204903/45097<568/125<91/20. It has canonical high
equality, with a finite maximizing tree and the variation
maximality premise described in ATTAINMENT. These are the
attaining settings of EXPOSURE and TERMINAL_GLOBAL.

Thus the remaining use of this note is to exclude the exactly
one-inactive case **at a minimizing pair** under the cited
wave3 results. A reduction of each individual strict failure to
stationarity is unnecessary. The high test for two or more
inactive ranks is covered directly by MAP_R5 §11.
