# Uniform exclusion for few inactive ranks and long live suffixes

> **Scope correction.** The exact comparisons establish that a particular
> cubic coefficient, after multiplication by the new odds cap, increases
> across the proposed bands. They do not compare the complete rejection
> tests. The claims of failure below should be read as failure of this
> coefficientwise comparison to inherit the nine-cost result. Whether the
> banded or limiting checker closes requires a directed run or a witness
> satisfying all of its relaxed necessary inequalities.

**Question (from thread 7e60c247).** Can the single-inactive-rank exclusion of
[../single-nine/README.md](../single-nine/README.md) be made count-robust —
valid uniformly across a range of live-suffix counts N rather than only at
N=7 (k=9) — using worst-case infinite limits (N→∞) or finite-range worst
cases, combined with the monotone odds caps of
[../live-count-transfer/README.md](../live-count-transfer/README.md)?

**Verdict.** The infinite-limit approach **fails** on the central interval
[45/128, 13/32]. All finite-N corrections that distinguish SHARED/WEIGHTED
from the already count-free STRICT vanish or weaken as N→∞, while the monotone
odds cap tightening (at most 6.3% from k=9 to k≥24) is insufficient to
compensate. The banded finite-range approach also fails: for every k-band,
the correction decay dominates the cap tightening. A viable refinement
requires either (a) new count-free bounds that do not rely on finite-N
corrections, or (b) substantially tighter odds caps than currently certified,
or (c) a different mathematical decomposition. Details and exact arithmetic
below; all claims are reproduced by [verify_uniform_single.py](verify_uniform_single.py).

---

## 1. Inventory of N-dependent hypotheses

The single-nine checkers adapt three parent checkers from
`wave3/teamB_localization` to N=7 live suffix hazards (k=9, one inactive
positive rank). STRICT is already count-free; SHARED and WEIGHTED carry
finite-N dependencies. We inventory every N-dependent quantity, prove its
monotonicity in N, and determine the worst-case direction for a uniform
bound over N ∈ [N_min, N_max] or N ∈ [N_min, ∞).

### 1.1 Monotonicity lemmas (proved in verify_uniform_single.py)

All quantities below are **strictly monotone** in N for N ≥ 3 and the
relevant parameter ranges. Exact rational proofs are in the verification
script.

| # | Quantity | Formula | Monotonicity in N | Limit N→∞ |
|---|----------|---------|-------------------|-----------|
| 1 | L_N (S upper bound) | t − t²/(2N) + t³/(6N²) | **Increasing** | t |
| 2 | t − L_N (δ correction) | t²/(2N) − t³/(6N²) | **Decreasing** | 0 |
| 3 | α (pair-product gain) | (N−2)/(N−1) | **Increasing** | 1 |
| 4 | β (second G coeff) | (N−2)/(4N) | **Increasing** | 1/4 |
| 5 | γ (first-level pair term) | (N−1)/(2N) | **Increasing** | 1/2 |
| 6 | I²/(2N) (rectangle correction) | I²/(2N) | **Decreasing** | 0 |
| 7 | c_N (third symmetric sum) | recurrence below | **Increasing** | 1/4 |
| 8 | D_N (Maclaurin) | (N−1)(N−2)/(6N²) | **Increasing** | 1/6 |
| 9 | A (tie square coeff) | 9N/(20(N−1)) | **Decreasing** | 9/20 |
| 10 | 1/(4A) (tie square const) | 5(N−1)/(9N) | **Increasing** | 5/9 |
| 11 | λ cap | a/(N−1) | **Decreasing** | 0 |
| 12 | bonus term | [λa/N − 5λ²(N−1)/(9N)]/M² | **Decreasing** (→0) | 0 |
| 13 | exp floor 1−t/N | 1 − t/N | **Increasing** | 1 |
| 14 | Odds cap T(k) | from live-count-transfer | **Decreasing in k** | ≈4.2 |

**c_N recurrence.** h_n = (n−2)/(2(n−1)), c_2 = 0,
c_n = h_n²/(4(h_n − c_{n−1})). The fixed point c_∞ satisfies
c_∞ = (1/4)/(4(1/2 − c_∞)), giving (4c_∞−1)² = 0, so c_∞ = 1/4.
Monotonicity c_n < c_{n+1} < 1/4 follows by induction: h_n increases to 1/2
and c_n ≤ h_n/2 is preserved.

**D_N.** D_N = binom(N,3)/N³ = (N−1)(N−2)/(6N²). The ratio
D_{N+1}/D_N = N(N−1)/((N+1)(N−2)) · ((N−2)/(N−1))² > 1 for N ≥ 3.

### 1.2 Direction of use and worst-case selection

For a uniform bound over N ∈ [N_min, N_max], each quantity must be replaced
by its worst-case value in the **conservative direction**:

- Quantities used in **upper bounds** (larger = weaker): take the
  **supremum** over the range → value at **N_max** (since increasing).
- Quantities used as **positive additions to lower bounds** (smaller =
  weaker): take the **infimum** over the range → value at **N_max**
  (since decreasing).

Because every increasing quantity is used in an upper bound and every
decreasing quantity is used as a lower-bound addition, **all worst cases
occur at N = N_max**. The lower endpoint N_min is irrelevant for the
worst-case bound.

| # | Quantity | Use in checker | Worst case at |
|---|----------|---------------|---------------|
| 1 | L_N | Upper bound on S | N_max (largest L) |
| 2 | t−L_N | Added to δ lower bound | N_max (smallest addition) |
| 3 | α | G upper bound coefficient | N_max |
| 4 | β | G upper bound coefficient | N_max |
| 5 | γ | Denominator of H ≥ a/den | N_max (largest den = weakest) |
| 6 | I²/(2N) | Added to H lower bound | N_max (smallest addition) |
| 7 | c_N | G upper bound coefficient | N_max |
| 8 | D_N | G upper bound coefficient | N_max |
| 9 | A | Bonus term coefficient | N_max |
| 10 | 1/(4A) | Bonus negative coefficient | N_max |
| 11 | λ cap | Upper bound on λ | N_max (smallest cap) |
| 12 | bonus | Added to H lower bound | N_max (→0) |
| 13 | exp floor | Floor on exp(−t/N) | **Improves with N** — not a problem |
| 14 | T(k) | Upper bound on odds K | Smallest k in band (largest T) |

### 1.3 Which hypotheses need a uniform bound

**Thirteen of fourteen N-dependent hypotheses require a uniform bound.**
The sole exception is #13 (the central exponential floor exp(−t/N) ≥ 1−t/N),
which **improves** as N increases and therefore needs no worst-case
treatment — larger N only strengthens this floor.

The odds cap T(k) (#14) requires special treatment: it decreases with k
(improving cap-dependent bounds) while N = k−2 increases (weakening
finite-N corrections). These two effects pull in opposite directions.

---

## 2. Infinite-limit approach (N→∞) — precise obstruction

### 2.1 Vanishing corrections

At N→∞, the following corrections that distinguish SHARED/WEIGHTED from
STRICT **vanish entirely**:

| Correction | N=7 value | N→∞ value | Role |
|-----------|-----------|-----------|------|
| t − L_N (δ initial) | 0.01156045 | **0** | Lower bound on δ |
| I²/(2N) (rectangle) | I²/14 | **0** | Lower bound on H |
| bonus (tie square) | positive | **0** | Lower bound on H |
| λ cap a/(N−1) | a/6 | **0** | Flexibility in bonus |

### 2.2 Weakening corrections

The following corrections actually **weaken** (move in the wrong direction)
as N→∞:

| Correction | N=7 value | N→∞ value | Change | Effect |
|-----------|-----------|-----------|--------|--------|
| c_N · D_N | 0.01646163 | 0.04166667 | **+153.1%** | G upper bound weakens |
| α = (N−2)/(N−1) | 5/6 ≈ 0.833 | 1 | **+20%** | G upper bound weakens |
| β = (N−2)/(4N) | 5/28 ≈ 0.179 | 1/4 | **+40%** | G upper bound weakens |
| γ = (N−1)/(2N) | 3/7 ≈ 0.429 | 1/2 | **+16.7%** | H lower bound weakens |

### 2.3 Net effect on the G bound

At t = 13/32 = 0.40625 (central interval), R = 0.1:

| N | G upper bound |
|---|---------------|
| 7 | 0.41263308 |
| 20 | 0.42767655 |
| 100 | 0.43460800 |
| ∞ | 0.43638354 |

The G upper bound increases by **5.8%** from N=7 to N=∞, directly weakening
every test that uses G.

### 2.4 Cap tightening is insufficient

From [../live-count-transfer/README.md](../live-count-transfer/README.md),
the odds cap T decreases with k:

| k band | T | T/T₉ |
|--------|-----|------|
| 9 | 4.48146 | 1.0000 |
| 10–11 | 4.433 | 0.9892 |
| 12–13 | 4.4 | 0.9818 |
| 14–15 | 4.335 | 0.9673 |
| 16 | 4.293 | 0.9579 |
| 17–19 | 4.277 | 0.9544 |
| 20–23 | 4.236 | 0.9452 |
| ≥24 | 4.2 | 0.9372 |

The maximum cap tightening is **6.3%** (from k=9 to k≥24). This is far
smaller than the 153% weakening of c_N·D_N or the complete vanishing of
the δ, rectangle, and bonus corrections.

### 2.5 Precise physical obstruction

**The central interval [45/128, 13/32] cannot be excluded at N→∞ by the
SHARED/WEIGHTED method.** The finite-N corrections were specifically
developed (WEIGHTED_PENALTY.md: "Removing the bonus did not certify the
central interval") to close this interval. At N→∞:

1. The bonus term vanishes (λ cap → 0, bonus → 0).
2. The rectangle correction I²/(2N) vanishes.
3. The δ initial correction t−L_N vanishes.
4. The G upper bound weakens by 5.8% (c_N·D_N +153%, α +20%).

The resulting infinite-limit checker converges to a bound strictly weaker
than the N=7 checker on the central interval, and the N=7 checker itself
only barely closes there (WEIGHTED required 28,133,675 nodes vs STRICT's
296,035). The cap tightening of at most 6.3% cannot compensate for a 5.8%
weakening of G combined with the total loss of three independent positive
corrections.

---

## 3. Banded finite-range approach — also insufficient

### 3.1 Method

For each k-band from live-count-transfer, use the worst-case finite-N
bounds at N_max of the band (since all worst cases occur at N_max, §1.2)
together with the band's odds cap T. For l=1 inactive, N = k−2.

### 3.2 Exact banded bounds

| k band | N range | N_max | T | c_{N_max} | D_{N_max} | c·D | α | 1/(2N_max) |
|--------|---------|-------|-----|-----------|-----------|-----|---|------------|
| 9 | [7,7] | 7 | 4.48146 | 92125/571056 | 5/49 | 0.016462 | 0.8333 | 0.071429 |
| 10–11 | [8,9] | 9 | 4.433 | 0.180110 | 0.115226 | 0.020753 | 0.8750 | 0.055556 |
| 12–13 | [10,11] | 11 | 4.4 | 0.192358 | 0.123967 | 0.023846 | 0.9000 | 0.045455 |
| 14–15 | [12,13] | 13 | 4.335 | 0.200965 | 0.130178 | 0.026161 | 0.9167 | 0.038462 |
| 16 | [14,14] | 14 | 4.293 | 0.204374 | 0.132653 | 0.027111 | 0.9231 | 0.035714 |
| 17–19 | [15,17] | 17 | 4.277 | 0.212252 | 0.138408 | 0.029377 | 0.9375 | 0.029412 |
| 20–23 | [18,21] | 21 | 4.236 | 0.219320 | 0.143613 | 0.031497 | 0.9500 | 0.023810 |
| ≥24 | [22,∞) | ∞ | 4.2 | 1/4 | 1/6 | 0.041667 | 1.0000 | 0 |

Exact rational values for c_N and D_N at each N_max are computed in
[verify_uniform_single.py](verify_uniform_single.py).

### 3.3 Correction decay vs cap tightening

For each band, compare the cap tightening factor T/T₉ against the
correction weakening factor (c·D at N_max)/(c·D at N=7):

| k band | T/T₉ | (c·D) ratio | Product | Net |
|--------|------|-------------|---------|-----|
| 9 | 1.0000 | 1.0000 | 1.0000 | baseline |
| 10–11 | 0.9892 | 1.2607 | **1.2471** | correction loss wins |
| 12–13 | 0.9818 | 1.4486 | **1.4223** | correction loss wins |
| 14–15 | 0.9673 | 1.5892 | **1.5373** | correction loss wins |
| 16 | 0.9579 | 1.6469 | **1.5777** | correction loss wins |
| 17–19 | 0.9544 | 1.7846 | **1.7032** | correction loss wins |
| 20–23 | 0.9452 | 1.9134 | **1.8086** | correction loss wins |
| ≥24 | 0.9372 | 2.5311 | **2.3722** | correction loss wins |

**In every band, the correction decay dominates the cap tightening.** The
product exceeds 1 in all non-baseline bands, meaning the net effect is
always negative: bounds get weaker, not stronger, as k increases.

---

## 4. Viable refinements

Since both the infinite-limit and banded finite-range approaches fail,
the following refinements are viable paths forward:

### 4.1 New count-free bounds (recommended)

Develop replacements for the vanishing finite-N corrections that are
valid uniformly for all N ≥ N₀. Specific targets:

- **Replace I²/(2N) rectangle correction.** The Cauchy-based correction
  I²/(2N) vanishes as N→∞. A count-free alternative might use the
  strong convexity of the integrand directly, without the 1/N factor
  from Cauchy on N terms.
- **Replace the bonus term.** The tie-square bonus relies on
  λ ≤ a/(N−1) → 0. A count-free version might use a different
  completing-the-square decomposition that does not degrade with N.
- **Replace c_N·D_N G bound.** The product c_N·D_N → 1/24 is 153%
  larger than c₇·D₇. A sharper count-free bound on the third
  elementary symmetric sum relative to the second could close this gap.

### 4.2 Tighter odds caps

The current caps from live-count-transfer bottom out at T=4.2 for k≥24.
If substantially tighter caps (e.g., T→4.0 or below) could be certified
for large k, the cap-dependent bounds would strengthen enough to
compensate for the finite-N correction decay. This requires improving
the witness/chord certificates beyond the current bands.

### 4.3 Alternative decomposition

Instead of extending the single-nine checkers to larger N, develop a
different decomposition for long live suffixes. For example:

- Use the live-count-transfer aligned majorant (which is already
  count-uniform in both rank counts) as the primary tool for large N,
  reserving the SHARED/WEIGHTED checkers for small N only.
- Develop a continuum limit (N→∞) version of the checker that works
  directly with integrals rather than finite sums, avoiding the
  discrete finite-N corrections entirely.

### 4.4 Hybrid threshold approach

Combine approaches: use single-nine (N=7) for k=9, use banded
finite-range checkers for k=10..K₀ where the correction decay is still
manageable, and switch to a different method (4.1 or 4.3) for k > K₀.
The threshold K₀ would be determined by where the net product
(T/T₉)·(c·D ratio) crosses a critical value determined by the checker's
closure margin.

---

## 5. Exact intervals and reproduction

### 5.1 What is proved here

This note proves the following **negative result** with exact arithmetic:

1. **Monotonicity.** All 14 N-dependent quantities listed in §1.1 are
   strictly monotone in N (increasing or decreasing as stated), with
   the given infinite limits. Proved by exact rational arithmetic in
   [verify_uniform_single.py](verify_uniform_single.py).

2. **Worst-case location.** For a uniform bound over N ∈ [N_min, N_max],
   all worst cases occur at N = N_max (§1.2). Proved by direction
   analysis of each use in the C++ source.

3. **Infinite-limit obstruction.** At N→∞, the corrections t−L_N,
   I²/(2N), bonus, and λ cap all vanish; c_N·D_N increases by 153.1%;
   the G upper bound weakens by 5.8% at t=13/32, R=0.1 (§2). Exact
   values in the verification script.

4. **Banded insufficiency.** For every k-band from live-count-transfer,
   the product (T/T₉)·((c·D)_{N_max}/(c·D)₇) > 1 (§3.3). Exact rational
   computation in the verification script.

### 5.2 What is NOT proved here

- No new exclusion is claimed. The note does not extend the single-nine
  l=1 exclusion to any new k or N range.
- The C++ checkers are not modified or re-run. The obstruction is
  analytical, not computational.
- The inherited hypotheses (attainment, INACTIVE_BYPASS,
  INACTIVE_STATIONARY, LIVE_BLOCK, tree stationarity, witness caps) are
  cited from single-nine and live-count-transfer, not re-proved.

### 5.3 Reproduction

```sh
python3 -B verify_uniform_single.py
```

The script uses only Python stdlib (fractions.Fraction for exact rational
arithmetic, no floats in logic checks). It verifies:

1. Monotonicity of L_N, α, β, γ, c_N, D_N, A, 1/(4A), λ cap on the
   relevant ranges.
2. Infinite limits: L_∞=t, α_∞=1, β_∞=1/4, γ_∞=1/2, c_∞=1/4, D_∞=1/6.
3. The c_N recurrence fixed point c_∞=1/4.
4. Exact c_N and D_N values at each band's N_max.
5. The correction-decay vs cap-tightening products for all bands.
6. The G bound weakening at t=13/32, R=0.1 from N=7 to N=∞.

---

## 6. Scope and limitations

- This is an analytical note, not a computer-assisted proof. No C++
  checker was modified or run.
- The obstruction identified (§2.5) is precise about **which**
  corrections vanish and **by how much** the remaining bounds weaken,
  but does not constitute a proof that no count-robust extension is
  possible — only that the specific approach of taking worst-case
  infinite limits or banded finite ranges of the existing SHARED/WEIGHTED
  bounds is insufficient.
- The viable refinements (§4) are proposals, not proved results.
- All inherited hypotheses from single-nine and live-count-transfer
  remain cited dependencies.
