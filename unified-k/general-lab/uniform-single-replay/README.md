# Uniform single-inactive replay on the 10–11 cost band

> The unresolved WEIGHTED box is a stopping point of this search at
> cap 4.433. It neither exhibits a feasible profile nor tests other
> caps, stronger inequalities, or finer subdivision.

> **Question (from thread 7e60c247).** The [../uniform-single/README.md](../uniform-single/README.md)
> note proved that the scalar cubic coefficient c_N·D_N worsens from N=7 to
> N=8,9, dominating the cap tightening T₉→T₁₀₋₁₁. It explicitly disclaimed
> that this scalar comparison does **not** establish failure of the whole
> checker. This note reports the **actual directed rerun** of the full joint
> SHARED/WEIGHTED rejection predicates on the 10–11 band.

**Verdict.** STRICT and SHARED **close** on the 10–11 band with the single
N=9 conservative enclosure and cap T=4.433. WEIGHTED **does not close** on the
central interval [45/128, 13/32]: both padded and directed modes hit the same
UNRESOLVED box at 128,466,350 nodes. The scalar-coefficient worsening
identified in uniform-single **does** translate into failure of the full
WEIGHTED checker on this band — but only for the central interval; the outer
intervals (SHARED) still close.

---

## 1. Substitutions and their validity across N=8,9

For l=1 inactive on the 10–11 band, N = k−2 ∈ {8, 9}. The cap is
T = 4433/1000 = 4.433 (from [../live-count-transfer/README.md](../live-count-transfer/README.md)).

### 1.1 Single conservative enclosure at N=9

[verify_substitutions.py](verify_substitutions.py) proves with exact rational
arithmetic that **all** N-dependent quantities achieve their most conservative
(weakest-bound) values at N=9:

| Quantity | Formula | Monotone | Use | Worst at |
|----------|---------|----------|-----|----------|
| L_N | t − t²/(2N) + t³/(6N²) | increasing | S upper bound | N=9 (largest) |
| t−L_N | t²/(2N) − t³/(6N²) | decreasing | δ lower-bound addition | N=9 (smallest) |
| α | (N−2)/(N−1) | increasing | G upper bound coeff | N=9 |
| β | (N−2)/(4N) | increasing | G upper bound coeff | N=9 |
| γ | (N−1)/(2N) | increasing | H lower-bound denominator | N=9 (largest den) |
| I²/(2N) | rectangle correction | decreasing | H lower-bound addition | N=9 (smallest) |
| c_N | recurrence | increasing | G upper bound coeff | N=9 |
| D_N | binom(N,3)/N³ | increasing | G upper bound coeff | N=9 |
| A | 9N/(20(N−1)) | decreasing | tie square coeff | N=9 |
| 1/(4A) | 5(N−1)/(9N) | increasing | bonus negative coeff | N=9 |
| λ cap | a/(N−1) | decreasing | bonus flexibility | N=9 (smallest) |
| bonus | [λa/N − 5λ²(N−1)/(9N)]/M² | decreasing | H lower-bound addition | N=9 (→ smaller) |

Because every increasing quantity is used in an upper bound (or a
denominator of a lower bound) and every decreasing quantity is used as a
positive addition to a lower bound, **a single enclosure at N=9 is valid for
both N=8 and N=9**. No separate per-N controls are necessary.

### 1.2 Exact constants used

| Constant | N=7 (single-nine) | N=9 (this replay) |
|----------|-------------------|-------------------|
| c_N | 92125/571056 | 366424499/2034453824 |
| D_N | 5/49 | 28/243 |
| c_N·D_N | 0.016462 | 0.020753 (+26.1%) |
| α | 5/6 | 7/8 |
| β | 5/28 | 7/36 |
| γ | 3/7 | 4/9 |
| Cap K | 448146/100000 = 4.48146 | 4433/1000 = 4.433 (−1.08%) |

### 1.3 Source changes from single-nine

Only the approved constant substitutions; no logic changes:

| File | Changes |
|------|---------|
| verify_strict.cpp | `I(448146)/100000` → `I(4433)/1000` (cap only; count-free) |
| verify_shared.cpp | cap + `I N=7` → `I N=9` |
| verify_weighted.cpp | cap + `I N=7` → `I N=9` + `coeff`/`triple` → c₉/D₉ |

Byte-exact reconstruction from the single-nine sources is enforced by
`verify_substitutions.py` §6.

### 1.4 Box margins with T=4.433

All coordinate boxes from single-nine remain valid with the tighter cap:

- yy ≤ K·(9/16) = 2.4935625 < 3
- H < K²/(2·(9/40)) = 43.670 < 128
- (9/40)²/(2K) = 0.005710 > 1/200 = 0.005
- uy ≤ (13/50)·K·(14/25) = 0.6454 < 1
- 1/(1+K) = 1000/5433 ≈ 0.1841 > 1/8
- Central exp floor: 1−(13/32)/9 = 275/288 ≈ 0.9549 > 9/10 (N=9);
  1−(13/32)/8 ≈ 0.9492 > 9/10 (N=8)

---

## 2. Executed results

Apple clang, arm64, `-std=c++17 -O3 -ffp-contract=off -fno-fast-math`.
Directed mode adds `-DDIRECTED_REPLAY` (one-ulp outward `nextafter`).

| Checker | t-interval | Padded | Directed |
|---------|-----------|--------|----------|
| STRICT | [7/32, 9/16] | `PASS 146287` | `PASS 146287` |
| SHARED | [7/32,45/128] ∪ [13/32,9/16] | `PASS 430856` | `PASS 430856` |
| WEIGHTED | [45/128, 13/32] | **UNRESOLVED** (128466350 nodes) | **UNRESOLVED** (128466350 nodes) |

Padded and directed modes produce identical node counts and the identical
UNRESOLVED box, matching the single-nine experience.

### 2.1 Comparison with k=9 (single-nine)

| Checker | k=9 nodes (N=7, K=4.48146) | 10–11 nodes (N=9, K=4.433) | Change |
|---------|---------------------------|---------------------------|--------|
| STRICT | 296,035 | 146,287 | −50.6% (cap tightening helps) |
| SHARED | 250,356 | 430,856 | +72.1% (N=9 constants weaken) |
| WEIGHTED | 28,133,675 (PASS) | 128,466,350 (UNRESOLVED) | fails to close |

STRICT benefits from the tighter cap (count-free). SHARED still closes
despite weaker N=9 constants, needing 72% more nodes. WEIGHTED — which at
N=7 barely closed the central interval with 28M nodes — cannot close at N=9
even with the tighter cap.

---

## 3. Unresolved box (WEIGHTED, both modes)

```
UNRESOLVED nodes=128466350 split=3 scaled_width=9.4622373580932617e-07
x0=[0.37420529127120972,0.37420549988746643] hex=[0x1.7f2facp-2,0x1.7f2fbap-2]  (t)
x1=[0.035036925226449966,0.035036982968449593] hex=[0x1.1f05c2p-5,0x1.1f05e1p-5]  (c)
x2=[0.022814925760030746,0.02281498908996582] hex=[0x1.75ccbcp-6,0x1.75cdp-6]  (u)
x3=[1.9512235820293427,1.9512273669242859] hex=[0x1.f383638p+0,0x1.f383a3p+0]  (H)
x4=[1.2870025634765625,1.28704833984375] hex=[0x1.4979p+0,0x1.497cp+0]  (yy)
```

- **t ≈ 0.374205** lies inside the central interval [45/128, 13/32] =
  [0.3515625, 0.40625].
- Split coordinate is **H** (index 3), scaled width 9.46×10⁻⁷ just below the
  1×10⁻⁶ width guard.
- This is a single unresolved box; the recursion stopped at the width guard,
  not by exhausting the box.

---

## 4. Interpretation

1. **The uniform-single scalar prediction is confirmed for WEIGHTED.** The
   c_N·D_N worsening (+26.1% from N=7 to N=9) combined with the vanishing
   finite-N corrections (bonus, rectangle, δ-initial all smaller at N=9)
   overwhelms the 1.08% cap tightening. The full joint WEIGHTED predicate
   fails to close the central interval.

2. **SHARED still closes.** The outer intervals [7/32,45/128] and
   [13/32,9/16] are excluded by SHARED at N=9 with T=4.433, needing 72% more
   nodes than at N=7. The SHARED predicate does not rely on the bonus /
   tie-square corrections that vanish with N.

3. **STRICT closes with fewer nodes.** The count-free STRICT checker benefits
directly from the tighter cap.

4. **Net coverage on the 10–11 band:** STRICT covers [7/32,9/16]
   independently. SHARED covers the two outer sub-intervals. The central
   interval [45/128, 13/32] is **not** excluded by WEIGHTED at N=9. The
   l=1 branch on the 10–11 band therefore remains open on the central
   interval under this single-conservative-enclosure approach.

5. **Single enclosure vs separate controls.** The substitution proof (§1)
   shows a single N=9 enclosure is *valid* (conservative) for both N=8 and
   N=9. Running separate N=8 and N=9 enclosures would give *stronger* bounds
   at N=8 (since N=8 constants are tighter than N=9), but the N=9 run would
   still fail on the central interval. Separate controls therefore cannot
   rescue the central interval for k=11 (N=9); they could only potentially
   help for k=10 (N=8) if the N=8 constants are strong enough — which this
   replay does not test.

---

## 5. Reproduction

```sh
bash replay.sh                  # substitutions check + all 3 x 2 C++ runs
bash replay.sh strict shared    # subset
```

Or manually:

```sh
python3 -B verify_substitutions.py
clang++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math verify_strict.cpp -o build/strict_padded
./build/strict_padded
# ... etc.; add -DDIRECTED_REPLAY for directed mode
```

Logs are in [logs/](logs/). Arithmetic reproduction assumes IEEE binary64,
round-to-nearest, no fast math, no floating contraction. Directed mode
additionally requires gradual underflow (no FTZ/DAZ).

---

## 6. Scope and limitations

- This is a computer-assisted interval-arithmetic replay, not an exact-rational
  or Lean proof. The C++ checkers use outward-rounded interval arithmetic.
- The single N=9 enclosure is proved conservative for both N=8 and N=9
  (§1), but the WEIGHTED failure means the central interval is not excluded
  for **either** N=8 or N=9 under this enclosure. A separate N=8-only run
  (not performed here) might close for k=10 if the tighter N=8 constants
  suffice.
- Inherited hypotheses (attainment, INACTIVE_BYPASS/INACTIVE_STATIONARY,
  LIVE_BLOCK, tree stationarity, witness caps from live-count-transfer) are
  cited dependencies, not re-proved here.
- The l=0 and l≥2 branches remain separate and open, as in single-nine.
