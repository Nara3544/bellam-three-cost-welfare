# AUDIT_C3: Adversarial Review of C3.md and c3_* Scripts

**Reviewer role.** Independent adversarial review sub-agent. Scope: `unified-k/eight-lab/C3.md` and `c3_*` scripts, checked against `seven-cost/SHARP.md`, `seven-cost/LOCAL.md`, `unified-k/eight-lab/B2.md`, and `unified-k/breaker/canonical_k.py`. No git changes, no delegation, single core.

**Replay status.** All four c3_* scripts exit 0 with all assertions passing. Outputs match C3.md claims exactly (margin8 = 2.632996004234962e-03, F@witness = 1.001482029848, jump = 0.030857, battery minimum β = 0.289484, etc.).

---

## 1. Verified claims (no objection)

### 1.1 Margin certificate (row 3, "MAPS RIGOROUSLY") — sound

The logical chain in `c3_margin.py` is correct:

1. γ₇ ≥ γ₇_lo = 82224527686805553773532258562829601032781477292846/10⁵⁰ (proved, seven-cost SHARP.md §1).
2. K_D^(8) ≤ K_w < K_hi (witness upper bound, independently verified).
3. K/(1+K) is strictly increasing in K, so for all K ≤ K_D^(8): K/(1+K) ≤ K_hi/(1+K_hi).
4. Exact rational arithmetic certifies γ₇_lo − K_hi/(1+K_hi) = 2.632996004234962e-03 > 0.

Therefore γ₇ > K/(1+K) for all K ≤ K_D^(8), which is exactly the inequality needed for (i) "all 8 costs present" and (ii) "n_K(c₇) ≤ 1 by top-atom conditioning" in the SHARP.md §3 reduction. The min-cost shift argument is k-independent and maps verbatim. **Row 3 is correctly classified as the one previously-missing link that C3 closes exactly.**

### 1.2 Exact affinity of F in K — correct

The recurrence A'_i = A'_{i−1} + a_i(K − L_{i−1}/Z_i), L_i = (1−a_i)L_{i−1} + a_i K Z_i with L_0 = d (K-independent) induces affine dependence on K for both A'_i and L_i by induction. F = q Σ W_i(K + A'_{i−1} − L_{i−1}/D_i) is a sum of affine functions, hence affine. The script's two-point extraction + third-point verification is a valid exact check. **The affinity claim is proved (structure-independent), not merely sampled.**

### 1.3 Implementation correctness of ForcedMajorant

Verified by code inspection against SHARP.md §4:
- The F formula `q Σ W[i]·(K + Ap[i] − L[i]/D[i])` (0-based) matches `q Σ_{i=1}^7 W_i(K + A'_{i−1} − L_{i−1}/D_i)` (1-based) exactly.
- The h(v) segment selection (`bisect_right` with left-segment convention at cost points) is consistent with continuity of h at cost points, which follows from the recurrence: A'_j − A'_{j−1} = a_j(K − L_{j−1}/Z_j) = (L_j − L_{j−1})/Z_j.
- L_j > 0 for all j (by induction: L_0 = d > 0, and L_i = (1−a_i)L_{i−1} + a_i K Z_i with all terms positive).
- Z_i > 0 (since Y_i ≤ Y_1 < 1 and a_i ∈ (0,1), so Z_i = 1 − Y_i(1−a_i) + Σ_{j<i} W_j > 0).

### 1.4 Pointwise majorant n_K(v) ≤ h(v) — no counterexample found

Dense scans (357+ points across all 7 cost segments, all threshold points θ_i(v) for 6 probe values, and 4 deviated profiles × 21 points per segment) found **zero violations**. The minimum margin h(v) − n_K(v) = 0 occurs exactly at v = s (the activation point, where n_K(s) = K − d/s = h(s)). Everywhere else the margin is strictly positive. This is consistent with the inductive proof being correct (see Objection 3 for the documentation gap).

---

## 2. Objections

### Objection 1: F=1 endpoint — the majorant is structurally never tight, making the "uncovered band" permanent

C3.md §3 reports an "uncovered near-diagonal band" |ΔY| ≲ 10⁻² where F > 1 although J < 1, and §9 item 3 lists closing it as future work. **This is not a sampling artifact — it is structural.**

The majorant gap F − J = q Σ W_i(h(U_i) − n_K(U_i)). At i=1, U_1 = s and h(s) = n_K(s) = K − d/s (tight). But for all i ≥ 2, U_i > s and the majorant is strict: h(U_i) > n_K(U_i) because the recursion replaces n_K(θ_i(v)) with h(c_i) where θ_i(v) < c_i strictly. My scan of 300 random ordered active profiles found F − J ∈ [1.76×10⁻³, 1.95×10⁻³], with the witness gap at 1.48×10⁻³. **The gap never approaches zero.**

Consequence: F ≤ 1 implies J < 1 **strictly** (since J ≤ F − gap < F ≤ 1). The test can exclude profiles but can never certify J = 1 (equality). For the SHARP.md §6 equality/uniqueness analysis — which C3.md row 13 correctly flags as open — the C3 test is **structurally incapable** of contributing. The "EXCLUDED-ALL" verdicts in the battery (3 profiles) all have J already ≤ 0.9983, far from the equality boundary. The test adds no discriminating power near the diagonal where the equality analysis is needed.

**Proof repair:** C3.md should state explicitly that (a) F > J strictly for all profiles with at least two distinct positive costs, (b) the F ≤ 1 test therefore excludes J ≥ 1 (not just J > 1), and (c) the test is orthogonal to the equality/uniqueness problem, not a step toward it.

**Reproducible command:**
```sh
cd /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/scratch_shared_review
$PY -B attack_c3_endpoint_v.py   # scans 300 profiles for F-J gap, dense v-cutoff scan
```

### Objection 2: β > 0 is a per-profile hypothesis, not a proved universal property

C3.md §2 states: "checks β > 0 exactly (battery minimum β = 0.289484). When β > 0 and F(K_top) ≤ 1, the profile is excluded for every K ∈ [d/s, K_top]." The script correctly checks β at each battery profile before issuing EXCLUDED-ALL. **The per-profile logic is sound.**

However, β > 0 is **not proved universally** for all ordered active profiles. My search of 62 diverse profiles (large hazard perturbations, extreme ordered Y ratios, 200 random profiles) found minimum β = 0.211102 with zero negatives — but this is sampling, not proof. The sign of β = q Σ W_i(1 + dA'_{i−1}/dK − (dL_{i−1}/dK)/D_i) depends on the balance between the positive qS term and the negative −(dL/dK)/D terms, which is profile-dependent.

C3.md's language is careful ("battery minimum"), but the EXCLUDED-ALL interval verdict silently depends on an unverified universal-looking condition. A reader could assume β > 0 always holds.

**Proof repair:** Add one sentence: "β > 0 is verified per-profile at each test point; it is not proved as a universal property of all ordered active profiles. The EXCLUDED-ALL verdict is conditional on the per-profile β check."

**Reproducible command:**
```sh
cd /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/scratch_shared_review
$PY -B attack_c3_beta.py   # 62-profile beta sign search
```

### Objection 3: The n_K(v) ≤ h(v) proof sketch in C3.md §2 is incomplete as written

C3.md §2 states the majorant bound with the parenthetical: *"(induction over cost steps; uses only θ_i(v) ≤ c_i, activation, and L_j > 0 — no raw-monotonicity assumption)."* This sketch omits four load-bearing steps:

1. **The algebraic identity h_raw = h.** The induction closes because K + (Σ f_i(u−c_i)h(c_i) − M)/E(u) = K + A'_j − L_j/e(u) on each segment. This identity follows from the recurrence defining A' and L, but it is not mentioned in the sketch. Without it, the induction does not close.
2. **Monotonicity of h.** h(v) = K + A'_j − L_j/e(v) has dh/dv = L_j·e'(v)/e(v)² > 0, requiring both L_j > 0 **and** e'(v) = F(v)/q > 0. The sketch mentions only L_j > 0.
3. **The base case on [s, c_1].** n_K(v) = max(0, K − d/v) and h(v) = K − d/v (since e(v) = v on this segment). Activation Ks ≥ d ensures K − d/v ≥ 0 on [s, c_1], so n_K(v) = h(v) there. The sketch does not mention the base case.
4. **n_K is nondecreasing by definition** (running maximum). The step n_K(θ_i(v)) ≤ n_K(c_i) uses this, plus θ_i(v) < c_i from the threshold formula.

The full proof can be reconstructed and is mathematically correct (confirmed by zero counterexamples in dense scans). But as written, the sketch is insufficient for an independent reader to verify the claim without filling in these gaps themselves.

**Proof repair:** Expand the parenthetical to a proper inductive proof with the four steps above, or add a lemma in `c3_ordered_majorant.py` docstring with the complete argument.

### Objection 4: The adverse tie jump is not universal — it varies by 2× across base points

C3.md §4.6 measures the bypass-side jump as exactly 0.030857 at the k=8 witness. My measurements at other base points:

| Base point | Jump (1 − J_down) | Ordered-side drop |
|---|---:|---:|
| witness | 0.030857 | 6.56×10⁻⁷ |
| hazards +5% | 0.035936 | 7.82×10⁻⁷ |
| hazards −5% | 0.026266 | 5.41×10⁻⁷ |
| hazards ×1.2 | 0.054280 | 1.22×10⁻⁶ |
| x + 0.01 | 0.037888 | 9.10×10⁻⁷ |
| x − 0.01 | 0.025623 | 4.78×10⁻⁷ |

**The jump size varies by more than 2× across base points.** B2.md critique #3 demands an exact tie audit "on both sides of every profit tie" — a universally quantified demand. C3.md establishes the audit at exactly one base point.

C3.md §9 item 8 acknowledges this ("no region-level tie certificate exists at k=8"). **But C3.md §6 B2-1 then asks B2 to "update the critique from 'float probes alone' to 'exact at the witness; open elsewhere'."** This is inappropriate: B2's critique is correctly stated as a universal demand, and C3's single-point audit does not satisfy it. The critique should stand unchanged until a region-level certificate exists.

**Proof repair:** Withdraw the request in B2-1. Replace with: "The exact tie audit exists at the witness base point only. B2's critique #3 stands in full until a region-level certificate is produced."

**Reproducible command:**
```sh
cd /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/scratch_shared_review
$PY -B attack_c3_jump_b2.py   # jump size at 6 different base points
```

### Objection 5: C3.md §6 mischaracterizes B2.md's actual claims and status

**(a) B2.md has not produced results.** B2.md states: *"Results and reproduction: Pending search and exact verification."* The b2_* scripts exist and run (b2_exact.py produces a candidate with high score < 1), but B2.md itself has not been updated. C3.md §6 B2-2 says *"At this base point every tested direction is attack-unfavorable"* and asks B2 to *"state whether B2 will move base points"* — responding to hypothetical results B2 has not reported.

**(b) C3's battery does not execute B2's protocol.** B2.md's attack protocol targets *"off-diagonal/off-family perturbations with several nearly tied high-type profits, avoiding duplication of C1's cost-preserving, mean-preserving, step-drop/hazard-compensation, strict-drop SLSQP, and random coordinated families."* C3's battery:
- Includes **"cost-preserving a3 ± 1/1000"** — exactly the cost-preserving family B2 says to AVOID.
- Uses **fixed witness hazards** for all Y-perturbations — not "off-family" as B2 requires.
- Includes "hazard a3 ± 1/1000 (Y fixed)" — adjacent to the step-drop/hazard-compensation family B2 excludes.

**(c) B2-4 invents a critique that doesn't exist.** C3.md §6 B2-4 is labeled "protocol logistics" and discusses exact primal audit costs (67 cuts / 134 probes). B2.md has no numbered critique about computational logistics; this appears to respond to the "Attack protocol" section, not a critique.

**Proof repair:** Rewrite §6 to respond only to B2.md's six actual numbered critiques. Remove B2-2's premise that B2 has produced results. Remove or relabel B2-4. Acknowledge that C3's battery tests a different perturbation class than B2's protocol targets.

### Objection 6: A2-4 compares incommensurable quantities

C3.md §5 A2-4 states: *"the jump exceeds A2's enclosure width (10⁻⁵⁰) by ~48 orders of magnitude."* This compares:
- A **discontinuity jump size** (0.030857) in the canonical score S when crossing from ordered to bypass — a one-sided limit difference of a piecewise-defined function, versus
- An **enclosure width** (10⁻⁵⁰) for the family ratio F = B/(B+L) on a tiny dyadic box — a certification precision for a smooth function.

These are different functions (S vs F), different domains (off-diagonal crossing vs on-diagonal box), and different types of quantities (jump size vs precision width). The ratio of their magnitudes does not prove or disprove anything about the validity of extending A2's conclusions. The valid core of A2-4 is: "S is not smooth at the diagonal; A2's strong convexity applies to F, not S." The "48 orders of magnitude" rhetoric adds heat without light.

**Proof repair:** Delete the orders-of-magnitude comparison. State only: "The canonical score S has a one-sided jump at the diagonal (quantified exactly at the witness in §4.6). A2's strong-convexity certificate applies to the family ratio F on the diagonal, not to S. Any extension from F to S requires separate justification."

### Objection 7: Coverage — the battery is pointwise at a single base point

C3.md is transparent about this in §9, but the following should be emphasized more strongly:

- **All 18 battery profiles share the witness hazards a_w.** No off-family hazard perturbation is tested (except three single-hazard ±10⁻³ moves). B2.md's protocol explicitly targets off-family perturbations.
- **The near-diagonal band |ΔY| ≲ 10⁻² is structurally uncoverable** by the F-majorant (Objection 1), not just untested.
- **Rows 4–5 (inactive and bypass branches) have zero k=8 coverage.** These are prerequisites for the C3 test to apply at all (the C3 test assumes ordered active profiles, which rows 4–5 are supposed to reduce to).
- **Rows 8–11 (all localization constants) fail to map.** Without (D), (X), (P), and the LOCAL box, there is no region where the C3 test can be applied with confidence that the hypotheses hold.

The logical position stated in C3.md §2 is correct: *"The C3 test is the last link; the uncovered links are precisely rows 4–5 and everything downstream of them (rows 8–13)."* But "last link" overstates the case — the C3 test cannot fire until rows 4–5 are closed, and even then it cannot handle the near-diagonal band (Objection 1) or the equality case (Objection 1).

---

## 3. Response to B2.md's actual claims

B2.md posts six critiques. C3.md §6 responds to four of them (as B2-1 through B2-4). My assessment of whether C3's responses are adequate:

| B2 critique | C3 response | Adequate? |
|---|---|---|
| #1: Witness ≠ infimum | Not directly addressed | N/A — C3 doesn't claim otherwise |
| #2: Failed searches ≠ strict local max | B2-2 claims "every tested direction is attack-unfavorable" | **No** — pointwise evidence at one base point, not a regional obstruction. B2 itself demands this distinction ("pointwise evidence, not a regional obstruction"). |
| #3: Discontinuity needs exact tie audit | B2-1 claims "partially answered" | **No** — exact at one base point only; jump varies 2× across base points (Objection 4). Universality not established. |
| #4: Seven-cost sharpness doesn't generalize | Not directly addressed | N/A — C3's table correctly marks k=7→k=8 mappings as FAILS where appropriate |
| #5: Exact arithmetic on float inputs | B2-3 says "Correct" | **Yes** — C3 concedes the point |
| #6: Numerical survival ≠ obstruction theorem | Not directly addressed | N/A — C3's test is a necessary condition, correctly labeled |

---

## 4. Summary

| Check | Result |
|---|---|
| All four c3_* scripts replay | PASS |
| Margin certificate (row 3) logic | PASS — sound |
| Exact affinity of F in K | PASS — proved, not sampled |
| ForcedMajorant implementation vs SHARP.md §4 | PASS |
| n_K(v) ≤ h(v) dense scan (357+ points) | PASS — zero counterexamples |
| F=1 endpoint: majorant tightness | **FAIL** — F > J strictly everywhere; test structurally cannot handle equality |
| β > 0 universality | **WARN** — per-profile check is sound; not proved universally; C3.md should clarify |
| n_K(v) ≤ h(v) proof sketch completeness | **FAIL** — four load-bearing steps omitted from C3.md §2 |
| Adverse tie jump universality | **FAIL** — varies 0.026–0.054 across base points; B2-1 request to weaken critique is inappropriate |
| B2.md characterization accuracy | **FAIL** — B2 has no results yet; C3's battery doesn't match B2's protocol; B2-4 responds to nonexistent critique |
| A2-4 orders-of-magnitude comparison | **WARN** — incommensurable quantities |
| Coverage honesty (§9) | PASS — uncovered regions explicitly listed |

### What C3.md gets right

1. The margin certificate (row 3) is a genuine, exact, previously-missing link.
2. The forced majorant implementation is correct and faithfully generalizes SHARP.md §4.
3. The exact affinity of F in K is correctly identified as structural.
4. The uncovered-region list (§9) is honest and comprehensive.
5. The script engineering (zero-float exact rationals, assertions enabled, self-tests) meets the repo's standards.

### What C3.md must fix

1. **State that F > J strictly** and the F ≤ 1 test cannot handle the equality case (Objection 1).
2. **Clarify that β > 0 is per-profile**, not universal (Objection 2).
3. **Complete the n_K(v) ≤ h(v) proof sketch** with the four missing steps (Objection 3).
4. **Withdraw the B2-1 request** to weaken critique #3; the jump is not universal (Objection 4).
5. **Rewrite §6** to respond to B2.md's actual claims and status (Objection 5).
6. **Remove the incommensurable comparison** in A2-4 (Objection 6).

---

## 5. Reproducible commands

```sh
cd /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/eight-lab
PY=/Users/narakensei/.local/share/uv/python/cpython-3.12-macos-aarch64-none/bin/python3.12

# Replay C3's own certificates (all pass)
$PY -B c3_ordered_majorant.py
$PY -B c3_margin.py
$PY -B c3_deviations.py
$PY -B c3_adverse_ties.py

# Independent attack scripts (this audit)
cd /Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/scratch_shared_review
$PY -B attack_c3_beta.py         # Objection 2: 62-profile beta sign search
$PY -B attack_c3_endpoint_v.py   # Objections 1,3: F-J gap scan + dense v-cutoff scan
$PY -B attack_c3_jump_b2.py      # Objections 4,5: jump at 6 base points + B2 protocol comparison
```
