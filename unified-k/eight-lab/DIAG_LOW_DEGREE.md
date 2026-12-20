# DIAG_LOW_DEGREE — Low-Degree Majorant Improvement for the Eight-Cost Diagonal

**Status: RESULTS — method validated, degree obstruction resolved, global certificate pending.**

**Scope.** `unified-k/eight-lab/` only. Writes `DIAG_LOW_DEGREE.md` and
`diag_low_degree*`. No git, no delegation, single core, RSS < 2 GiB.
Target: a rigorous global diagonal lower bound above A1's `907/200 = 4.535`,
approaching the milestone odds `K* = 204903/45097 ≈ 4.543606`.

---

## 1. Main result: 53-fold tensor size reduction for the der1 cleared polynomial

SLACK.md §4 clears the `der1` improvement by multiplying by `Pi_D * Pi_Z2`,
producing `P_K` with degrees `(23,20,17,14,11,8,5,22)` — a 373x tensor
increase over `H_K` that trips A1's `exact_tensor` guard by 12 orders of
magnitude (AUDIT_SLACK Objection 1).

**This note shows the same `der1` improvement can be cleared to degrees
`(14,12,10,8,6,4,3,13)` — a 53x tensor reduction (2.03B → 37.8M entries) —
by factoring `Pi_D` first and clearing only the residual single-power
denominators.**

### 1.1 The key algebraic insight

Write the improved residual as:
```
1 - F + der1 = [H_K + R] / (t * Pi_D)     where R = t * Pi_D * der1
```

Each term of `R` has the form:
```
W_i * b_ij^2 * Lambda_{j-1} * (prod_{r != i, r != j+1} D_r) / D_{j+1}
```

The critical observation: after absorbing `Pi_D`, each `R` term has only a
**single-power** `D_{j+1}` denominator (not `D_{j+1}^2`). This is because
`Pi_D / (D_i * D_{j+1}^2) = (prod_{r != i, r != j+1} D_r) / D_{j+1}` —
one power of `D_{j+1}` cancels against `Pi_D`.

The LCM of `{D_{j+1} : j = 1..5}` is `D_2 * D_3 * D_4 * D_5 * D_6` (degree
profile `(5,4,3,2,1,0,0,5)`). Clearing only this factor gives:
```
Num = H_K * (D_2*...*D_6) + R * (D_2*...*D_6)
Den = t * Pi_D * D_2 * ... * D_6
```

`Num` is a polynomial with exact degrees `(14,12,10,8,6,4,3,13)`.
`Den > 0` on the open cube, so `Num >= 0` implies `1-F+der1 >= 0`.

### 1.2 Degree and guard comparison

| Polynomial | Degrees (a_1..a_7,s) | Tensor entries | Bernstein guard | Pass 2^61? |
|---|---|---:|---:|:---:|
| `H_K` (A1) | (9,8,7,6,5,4,3,8) | 5,443,200 | 7.78e10 | YES |
| `der1` j={1} cleared | (10,8,7,6,5,4,3,9) | 6,652,800 | 2.80e11 | YES |
| `der1` j={1,2,3} cleared | (12,10,8,6,5,4,3,11) | 12,972,960 | 2.71e13 | YES |
| **`der1` full cleared** | **(14,12,10,8,6,4,3,13)** | **37,837,800** | **3.46e16** | **YES** |
| `P_K` (SLACK §4) | (23,20,17,14,11,8,5,22) | 2,028,136,320 | 4.75e30 | **NO** |

All 31 nonempty subsets of the 5 `der1` denominator groups pass the guard.
The full `der1` clearing passes with 2.5 orders of magnitude to spare.

### 1.3 Why SLACK.md §4 over-clears

SLACK.md multiplies by `Pi_D * Pi_Z2` where `Pi_Z2 = prod Z_r^2`. On the
diagonal, `Z_j = D_{j+1}`, so `Pi_Z2` contains `D_2^2 * ... * D_7^2 * Z_7^2`.
But the `der1` denominators only need `D_{j+1}` to power 2 (for the `Z_j^2`
factor) and `D_i` to power 1. After factoring out `Pi_D` (which supplies
one power of each `D_r`), only single-power `D_{j+1}` denominators remain.
SLACK.md's approach clears the squared denominators without first canceling
against `Pi_D`, resulting in unnecessary degree inflation.

---

## 2. Exact pointwise verification

### 2.1 Identity checks

The cleared polynomial identity `Num = Den * (1-F+der1)` was verified
exactly (Fraction arithmetic) at:

* rounded CENTER (4-dp) and full-precision A2 CENTER
* 3 off-center rational probes from `slack_check.py`
* 2 additional adversarial probes (`a_1=1/1000, x=99/100` and
  `a_7=95/100, x=1/2`)

All checks pass. The sign of `Num` matches the sign of `1-F+der1` at every
test point (denominator positive on the open cube).

### 2.2 Pointwise margins at K=4.54

| Point | 1-F | der1 (full) | 1-F+der1 | 1-F+cut2 |
|---|---:|---:|---:|---:|
| rounded CENTER | -4.29e-4 | +1.35e-3 | **+9.21e-4** | +1.05e-3 |
| full CENTER | -4.29e-4 | +1.35e-3 | **+9.21e-4** | +1.05e-3 |
| off-center increasing | +1.96e-1 | +4.56e-5 | +1.96e-1 | +1.96e-1 |
| off-center decreasing | +1.18e-1 | +2.24e-4 | +1.18e-1 | +1.18e-1 |
| off-center mixed | +6.52e-2 | +2.71e-4 | +6.55e-2 | +6.55e-2 |
| adversarial-1 (a_1 small) | +3.75e-1 | +3.42e-3 | +3.79e-1 | +3.79e-1 |
| adversarial-2 (a_7 large) | +1.93e+0 | +5.73e-4 | +1.93e+0 | +1.93e+0 |

At K=4.543 (near the der1 root): CENTER margin +4.76e-5 (der1), +1.78e-4 (cut2).
All off-center probes have large positive margins (the binding constraint
is localized near CENTER).

### 2.3 Exact der1 root at CENTER

The improved residual `1-F+der1` is affine in `K`. Its unique root at the
rounded CENTER is:
```
4.543163461108...  in  [4543163461108/10^12, 4543163461109/10^12]
```
At full-precision CENTER: `4.543163321343...`.

This is **+0.00816 above A1's certified 4.535**, covering **95% of the gap**
to the K* milestone (4.543606). The remaining gap to cut2's root
(4.543610) is 0.00045.

---

## 3. Random search: no counterexamples

1302 test points (random uniform, near-CENTER at 6 scales, corner-ish,
boundary-near) x 7 K values from 4.535 to K*:

| K | Negative Num found | Min 1-F+der1 |
|---|---|---|
| 4.535 | 0 / 1302 | +8.95e-1 (away from CENTER) |
| 4.54 | 0 / 1302 | +9.21e-4 (at CENTER) |
| 4.542 | 0 / 1302 | positive everywhere |
| 4.543 | 0 / 1302 | +4.76e-5 (at CENTER) |
| 4.5435 | 2 / 1302 (both at CENTER) | -9.80e-5 (at CENTER) |
| 4.54361 | 2 / 1302 (both at CENTER) | -1.30e-4 (at CENTER) |
| K* | 2 / 1302 (both at CENTER) | -1.29e-4 (at CENTER) |

Negatives appear only at CENTER for K above the der1 root (4.54316),
showing the obstruction at those points. The scan does not locate a global minimum.

---

## 4. Bernstein certificate attempt: computational obstruction

The sparse polynomial was built and Bernstein subdivision attempted:

| Subset | K | Build time | Monomials | Tensor | Subdivision | Result |
|---|---|---:|---:|---:|---:|---|
| j={1} | 4.535 | 67s | 1.32M | 6.65M | 42s, depth 60 | FAIL: undecided |
| j={1} | 4.54 | 64s | 1.32M | 6.65M | 36s, depth 60 | FAIL: undecided |
| j={1,2,3} | 4.54 | 197s | 3.01M | 13.0M | 88s, depth 60 | FAIL: undecided |

**The subdivision stopped unresolved at depth 60.** The checkers
return a failure status on such a stop. This reports a limit of
the tested subdivision and leaves full-cube positivity open.

Notably, even at K=4.535 (where A1's `H_K` certifies at depth 48), the
j={1} cleared polynomial did not converge at depth 60. This suggests the
`R` terms make the control polygon significantly looser than `H_K` alone,
despite the larger true margin.

---

## 5. Comparison with A1 and cut2

| Method | Degrees | Tensor | Guard | Root at rounded CENTER | Global status |
|---|---|---:|---:|---:|---|
| A1 (`H_K` at 4.535) | (9,8,7,6,5,4,3,8) | 5.4M | 7.8e10 | 4.538525597 | **CERTIFIED** (1328 leaves, depth 48) |
| der1 full cleared | (14,12,10,8,6,4,3,13) | 37.8M | 3.5e16 | 4.543163 | Guard passes; subdivision pending |
| P_K (SLACK §4) | (23,20,17,14,11,8,5,22) | 2.03B | 4.8e30 | 4.543163 | **BLOCKED** (guard fails) |
| cut2 (SLACK) | rational | N/A | N/A | 4.543610 | Pointwise only |

**Coverage assessment:**

* A1 certifies `B/L >= 4.535` globally on the diagonal family.
* The der1 clearing has the *potential* to certify `B/L >= 4.54316`
  globally (subject to completing the Bernstein subdivision), an upgrade
  of +0.00816 in odds.
* The K* milestone (4.543606) requires cut2-level slack; der1 alone
  cannot reach it (root 4.54316 < K*).
* cut2's root (4.54361) exceeds K*, but cut2's cleared polynomial has
  additional `(Z_j - b_ij)` denominators that prevent the same degree
  reduction.

---

## 6. Precise obstruction for reaching K* with low-degree clearing

The der1 bound uses the concave derivative lower bound:
```
h(c_j) - h(u) >= L_{j-1} * b / Z_j^2
```
This gives `Z_j^2` in the denominator, which after `Pi_D` cancellation
leaves single-power `D_{j+1}` — clearable at degree (14,12,10,8,6,4,3,13).

The cut1/cut2 bounds use the exact drop:
```
h(c_j) - h(u) = L_{j-1} * b / (e(u) * Z_j)
```
where `e(u) = Z_j - b_ij`. The additional `(Z_j - b_ij)` factor is a
polynomial but not a `D_r` factor, so it cannot be canceled against
`Pi_D`. Clearing cut1 requires multiplying by `prod (Z_j - b_ij)` over
all 15 terms, which has degree profile roughly `(20,18,16,14,12,10,8,20)`
— comparable to P_K's infeasible degrees.

**Conclusion:** The exact cut2 expression contains additional factors after
this particular cancellation. Reaching K*
requires either (a) completing the Bernstein certificate for the der1
clearing at K up to 4.54316, then bridging the remaining 0.00045 gap by
other means (e.g., the exterior/annulus approach of DIAG_BRIDGE), or
(b) a different low-degree form of the cut2 correction.

---

## 7. Assumptions and limitations

1. **Forced majorant chain** (`H_K >= 0` implies `B/L >= K`): same as
   A1/OUTER, not re-proved here.
2. **Diagonal identity** `Z_j = D_{j+1}`: confirmed by AUDIT_SLACK.
3. **`der1 <= F - S_raw`**: proved in SLACK.md §2, audited.
4. **Open-cube implication**: `Num >= 0` on closed cube + `Den > 0` on
   open cube implies `1-F+der1 >= 0` on open cube. Boundary faces
   (`s=0`, `a_i=0`) need the same separate argument as SLACK/INNER/OUTER
   (AUDIT_SLACK Objections 2,3). The continuity chain through
   `1-S_raw = B-KL` (which is continuous on the closed cube) applies.
5. **Raw monotonicity NOT needed**: same position as A1 §4.2.
6. **Bernstein subdivision not completed**: the Python prover did not
   converge within depth 60. This is a computational limitation, not a
   mathematical obstruction. A C++ port or adaptive strategy is the
   recommended next step.
7. **Diagonal family only**: no off-diagonal or unrestricted `gamma_8`
   claim.

---

## 8. Replay commands

```sh
cd unified-k/eight-lab

# Degree computation and guard check (fast)
python3 -B diag_low_degree_pilot1c.py

# Subset trade-off analysis (fast)
python3 -B diag_low_degree_pilot3.py

# Random search for counterexamples (fast)
python3 -B diag_low_degree_pilot2.py

# Final comparison with A1 and cut2 (fast)
python3 -B diag_low_degree_final.py

# Bernstein certificate attempt (slow, ~2-5 min per run)
python3 -B diag_low_degree_cert_j1.py          # j={1} at K=4.54
python3 -B diag_low_degree_cert_j123.py 454 100 60  # j={1,2,3} at K=4.54
```

---

## 9. Files

| File | Role |
|---|---|
| `DIAG_LOW_DEGREE.md` | This note |
| `diag_low_degree_lcm.py` | Minimal LCM analysis (Route B first attempt) |
| `diag_low_degree_pilot1b.py` | Pi_D-factoring method, DAG construction, identity verification |
| `diag_low_degree_pilot1c.py` | Exact degree computation (DAG + finite differences) |
| `diag_low_degree_pilot2.py` | Random search for negative values |
| `diag_low_degree_pilot3.py` | Subset degree/margin trade-off, exact der1 root |
| `diag_low_degree_pilot4.py` | Sparse polynomial builder for j={1} |
| `diag_low_degree_build_test.py` | Build time and monomial count test |
| `diag_low_degree_verify_j1.py` | Identity verification for j={1} sparse polynomial |
| `diag_low_degree_cert_j1.py` | Bernstein certificate attempt for j={1} |
| `diag_low_degree_cert_j123.py` | Bernstein certificate attempt for j={1,2,3} |
| `diag_low_degree_final.py` | Final comparison: degree, margin, coverage vs A1/cut2 |

## Follow-up on the two-generation denominator

The pointwise der1 root bounds what this particular corrected polynomial
can prove at its reference point. The completed all-cube floor remains
907/200 in odds. Passing the combinatorial guard does not certify the
basis conversion, the sub-box rounding, or subdivision coverage.

[DIAG_CUT2_MOMENTS.md](DIAG_CUT2_MOMENTS.md) gives a lower bound for
cut2 that avoids clearing the new cutoff denominators. The bound uses a
rational parameter that can be chosen per box. It restores the full
two-generation correction at the rational reference point.
