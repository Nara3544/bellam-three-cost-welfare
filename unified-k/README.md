# Unified Finite-$k$ Structural Reductions for Bellam Conjecture 8 (`unified-k/`)

This directory records an autonomous multi-agent mathematical investigation (strictly separating **Prover**, **Breaker**, **Analyst**, and **Independent Auditor**) on branch `research/unified-finite-k` of `bellam-three-cost-welfare`. No existing tracked files on `main` were modified.

**Bottom line.**
1. **Unconditional all-$k$ infrastructure (`k >= 2`, zero box subdivision):** We proved exact base-case optimality ($\gamma_2 = \tau_D^{(2)}$, $K_D^{(2)} > 67/10$), benchmark monotonicity & strict activation ($\tau_D^{(k)} < \tau_D^{(k-1)}$), general-$k$ prefix reduction & recursive conditioning caps & `onlytop` exclusion, the closed-form $1 + 2^{k-2}$ diagonal threshold tree & exact telescoping identity $1 - S_{\mathrm{raw}} = B_k - K L_k$ & primal upper bound $\gamma_k \le \tau_D^{(k)}$ (all tie rules), general-$k$ raw monotonicity bounds (unconditional for $k=2,3$, and $k=4$ up to $K \le 8$), the exact finite-$k$ adjoint posting functional $\partial S_{\mathrm{raw}}/\partial Y_j = q a_j J_j^{(k)}$, and exact non-asymptotic primal variations (Motions 1–3, zero $o(1)$ terms).
2. **Exact Impossibility Theorem for Unrestricted Fixed-Hazard Dual Projections:** Using pure-`Fraction` certificates verified independently, we **refuted** all unrestricted fixed-hazard diagonal projections (`H2a`, `H2b`, `H2c`, `H2d`) and continuous fixed-$a$ ascent (`H3c`) strictly inside the inductive band $K \in (K_D^{(k)}, K_D^{(k-1)})$ with $S > 1$, strictly ordered profits, and active first cost — for **both $k = 3$** ($K = 13/2$) and **$k = 4$** ($K = 1127/200, 141/25$). We further **refuted** the finite-$k$ single-crossing condition (`PROJECTION_AND_VARIATION.md` Theorem 4(3)) inside $(K_D^{(k)}, K_D^{(k-1)})$ for **all $k = 3, 4, 5, 6, 7$** via a universal pinch-pair mechanism, while **H4** (the global staircase conjecture $\gamma_k = \tau_D^{(k)}$) **survived** all attacks for $k = 3,\dots,8$. See [NEGATIVE_RESULTS.md](NEGATIVE_RESULTS.md).
3. **New Exact Unconditional Upper Bounds for $k = 8, 9, 10$ (all well-defined buyer tie rules):** Verified independently over every primal reserve cut, open-interval midpoint, and tail in pure stdlib `fractions.Fraction` (zero floats).
4. **External Peer Review:** Not peer-reviewed or formalized in Lean. All computational certificates are standalone Python 3.12 exact-rational scripts with assertions enabled.

---

## 1. Exact Unconditional Upper Bounds for $\gamma_8, \gamma_9, \gamma_{10}$

Combining [DIAGONAL_TELESCOPING.md](prover/DIAGONAL_TELESCOPING.md) Theorem 4 (exact adverse-tie evaluation + downward $\varepsilon$-perturbation for arbitrary profit-maximizing buyer tie rules) with the rational staircase parameters in [witnesses_k8_9_10.json](breaker/witnesses_k8_9_10.json), independently verified in [verify_unified.py](verify_unified.py):

| $k$ | Buyers ($1+2^{k-2}$) | Blind Cuts / Probes | Exact Witness Ratio $\tau_D^{(k)}(a^{(k)}, s^{(k)}) \in [\tau_{\mathrm{lo}}^{(k)}, \tau_{\mathrm{hi}}^{(k)})$ | Witness Odds $K_D^{(k)}(a^{(k)}, s^{(k)}) \in [K_{\mathrm{lo}}^{(k)}, K_{\mathrm{hi}}^{(k)})$ | Unconditional Bound |
| ---: | ---: | ---: | :--- | :--- | :--- |
| **8** | 65 | 67 / 134 | $[0.819612280863820575,\; 0.819612280863820576)$ | $[4.5436146362329341,\; 4.5436146362329342)$ | $\gamma_8 \le \tau_D^{(8)} < 819612280863820576/10^{18}$ |
| **9** | 129 | 131 / 262 | $[0.817566823906909670,\; 0.817566823906909671)$ | $[4.4814591370690666,\; 4.4814591370690667)$ | $\gamma_9 \le \tau_D^{(9)} < 817566823906909671/10^{18}$ |
| **10** | 257 | 259 / 518 | $[0.815933338994149574,\; 0.815933338994149575)$ | $[4.4328143648360944,\; 4.4328143648360945)$ | $\gamma_{10} \le \tau_D^{(10)} < 815933338994149575/10^{18}$ |

> **Important scope note:** $[\tau_{\mathrm{lo}}^{(k)}, \tau_{\mathrm{hi}}^{(k)})$ encloses the single rational **witness** ratio $\tau_D^{(k)}(a^{(k)}, s^{(k)})$, **not** a lower bound on the infimum $\tau_D^{(k)}$. We therefore prove the strict chain $\Gamma < \Gamma_{\mathrm{hi}} < \tau_{\mathrm{lo}}^{(10)} < \tau_{\mathrm{hi}}^{(10)} < \tau_{\mathrm{lo}}^{(9)} < \tau_{\mathrm{hi}}^{(9)} < \tau_{\mathrm{lo}}^{(8)} < \tau_{\mathrm{hi}}^{(8)} < \gamma_{7,\mathrm{lo}} \le \gamma_7 < \cdots < \gamma_2 < 1$ (and qualitative $\gamma_k < \rho_k$ for all $k \ge 4$ by `ALL-K.md`), without claiming $\tau_D^{(9)} < \gamma_8$ or numerical values for Bellam's $\rho_8, \rho_9, \rho_{10}$.

Numerically (non-effective comparison only, NOT a proof), the two-term asymptotic expansion $\Gamma + C/k + C_2/k^2$ gives `0.819813`, `0.817707`, `0.816034` at $k = 8, 9, 10$, with smooth cubic residuals $k^3(\tau - \mathrm{asymp}_2) \approx -0.10265, -0.10183, -0.10111$.

*(Reference benchmark verified by exact pure-`Fraction` bisection in `verify_unified.py`: $K_D^{(2)} \in [6.729031537980930, 6.729031537980931]$ from $(u+1)^2(u^3-u^2+2u-1)=0$, correcting a harmless $+1.65\times 10^{-8}$ display typo in earlier Breaker notes.)*

---

## 2. Five-Link Inductive Map for $\gamma_k = \tau_D^{(k)}$ (All Finite $k \ge 2$)

| Link | Content | Status | Primary Source |
| :--- | :--- | :--- | :--- |
| **Link 1** | $\gamma_2 = \tau_D^{(2)}$ ($K_D^{(2)} > 67/10$); $\gamma_k \le \gamma_k^{\tau_{\mathrm{rule}}} \le \tau_D^{(k)}$; $\tau_D^{(k)} < \tau_D^{(k-1)} = \gamma_{k-1}$ under $\mathrm{IH}(k-1)$; reduction of $\gamma_k < \tau_D^{(k)}$ to $0 = c_0 < \ell_C < c_1 < \dots < c_{k-1} < 1$, $N_K(c_{k-1}) \le 1$, recursive caps, $S > 1$, prefix-initial inactive set, and `onlytop` ($r = k-2$) exclusion. | **`[PROVED]`** (all $k \ge 2$) | [PREFIX_REDUCTION.md](prover/PREFIX_REDUCTION.md), [DIAGONAL_TELESCOPING.md](prover/DIAGONAL_TELESCOPING.md) |
| **Link 2** | Global reduction to an active, ordered, hazard-localized box $\mathcal{B}_k$ with $K s \ge d$ (ruling out $1 \le r \le k-3$ inactive costs, bypasses $Y_i < Y_{i+1}$, and skewed tiny-$a_1$ / pinch-pair hazards). | **`[OPEN]`** for $k \ge 7$ (CAP boxes for $k \le 7$ in main repo; asymptotic for $k \ge k_1$) | [PROOF_INVENTORY.md](audit/PROOF_INVENTORY.md), [NEGATIVE_RESULTS.md](NEGATIVE_RESULTS.md) |
| **Link 3** | Raw monotonicity $n_{\mathrm{raw}}' \ge 0$ a.e. on $[s, U_{k-1}]$ across $\mathcal{B}_k$ (or on $K s \ge d$ at $K = K_D^{(k)}$). | **`[PROVED]`** for $k=2,3$ and $k=4$ ($K \le 8$); **`[OPEN]`** universally for $k \ge 5$ | [DIAGONAL_TELESCOPING.md](prover/DIAGONAL_TELESCOPING.md) Thm. 3, Cors. 3.1–3.2 |
| **Link 4** | Reduction from $\mathcal{B}_k$ to the diagonal $R = 1$ via finite-$k$ single-crossing of $J^{(k)}$ (Theorem 4 — now fixed for sign typo at line 309) or mixed ascent. | **`[CONDITIONAL]`**; Theorem 4(3) fails on skewed in-gap $(K_D^{(k)}, K_D^{(k-1)})$ for **$k=3..7$** | [PROJECTION_AND_VARIATION.md](prover/PROJECTION_AND_VARIATION.md) Thm. 4, [WAVE2_FINDINGS.md](breaker/WAVE2_FINDINGS.md) |
| **Link 5** | Exact diagonal telescoping $1 - S_{\mathrm{raw}}(a, s; K) = B_k(a, s) - K L_k(a, s) \ge 0$ at $K = K_D^{(k)}$. | **`[PROVED]`** (all $k \ge 2$) | [DIAGONAL_TELESCOPING.md](prover/DIAGONAL_TELESCOPING.md) Thm. 2 |

---

## 3. Sharpest Remaining Open Analytic Targets

The unconditional proof of $\gamma_k = \tau_D^{(k)}$ for all finite $k \ge 2$ without $k$-by-$k$ box subdivision reduces to any one of:
1. **Candidate A (Direct non-asymptotic primal rigidity, bypassing fixed-$a$ dual ascent):** Prove discrete contact/no-bypass and rule out strict profit drops $B_{j-1} > B_j$ via exact finite-$k$ Motion 3 ([PROJECTION_AND_VARIATION.md](prover/PROJECTION_AND_VARIATION.md) eq. (15)). Empirical exact checks in [WAVE2_FINDINGS.md](breaker/WAVE2_FINDINGS.md) confirm `LHS < RHS_r < 0` and `LHS < RHS_l < 0` at every $j = 2, \dots, k-1$ for `k3_near_opt` and all exact witnesses $k = 4,\dots,8$ — **with a quantitative warning**: at $j = 2$, $|\mathrm{RHS}_r/\mathrm{LHS}|$ plateaus around **55%** (`0.554, 0.551, 0.553` exact for $k=6,7,8$; float `0.556, 0.560` for $k=9,10$), so discrete terms do NOT vanish as $O(1/k)$ at the first drop.
2. **Candidate B (Hazard-localized dual ascent):** Prove a general-$k$ hazard localization lemma (Link 2) excluding tiny-$a_1$ and pinch-pair hazards together with raw monotonicity (Link 3) and single-crossing of $J^{(k)}$ (Link 4) strictly in a tightened neighborhood of $K_D^{(k)}$ (where Wave 2 Breaker saw $0$ failures across $k=3..7$ at $K = K_D^{(k)}$, $S \ge 0.999$).
3. **Candidate C (Effective threshold $k_1$):** Make the compactness/subsequence arguments in `continuous/rate/CONTACT.md` and `continuous/rate/THEOREM.md` quantitatively explicit using the zero-$o(1)$ finite-$k$ formulas (10)–(15) of [PROJECTION_AND_VARIATION.md](prover/PROJECTION_AND_VARIATION.md).

---

## 4. Directory Map

- [audit/PROOF_INVENTORY.md](audit/PROOF_INVENTORY.md) — Map of existing all-$k$ theorems, $k=4..7$ Stage 4 bottleneck, and non-effectiveness / support-breaking analysis.
- [prover/PREFIX_REDUCTION.md](prover/PREFIX_REDUCTION.md) — Benchmark monotonicity, $\gamma_2 = \tau_D^{(2)}$, recursive prefix caps, inactive prefix structure, `onlytop` exclusion, naive-deletion counterexample.
- [prover/DIAGONAL_TELESCOPING.md](prover/DIAGONAL_TELESCOPING.md) — Closed-form $1+2^{k-2}$ tree, exact telescoping, primal upper bound (all tie rules), raw monotonicity bounds (with audited Cor. 3.2(2) repair).
- [prover/PROJECTION_AND_VARIATION.md](prover/PROJECTION_AND_VARIATION.md) — Contact/bypass projections, exact finite-$k$ adjoint $J^{(k)}$ (Thm. 2), exact non-asymptotic primal variations Motions 1–3 (Thm. 3, annotated for eq. (11) atom & eq. (15) kink), conditional single-crossing theorem (Thm. 4).
- [prover/UNIFIED_STATUS_AND_IMPOSSIBILITY.md](prover/UNIFIED_STATUS_AND_IMPOSSIBILITY.md) — Fixed-Hazard Projection Impossibility Theorem (incl. interior critical-point proof for $k=3, K=13/2$), exact $k=8,9,10$ upper-bound theorem, consolidated table (with Wave 2 update note).
- [breaker/FINDINGS.md](breaker/FINDINGS.md) & [breaker/WAVE2_FINDINGS.md](breaker/WAVE2_FINDINGS.md) — Exact rational counterexamples (16 Wave 1 + 11 Wave 2), critical $K$-bands, Candidate A evaluation, $k=8,9,10$ witnesses.
- [NEGATIVE_RESULTS.md](NEGATIVE_RESULTS.md) — Catalog of all refuted hypotheses & mechanisms, cleanly separated from **H4**.
- [auditor/AUDIT.md](auditor/AUDIT.md) — Line-by-line independent mathematical referee report.
- [verify_unified.py](verify_unified.py) — Completely standalone, zero-float (AST-checked), stdlib-only Python 3.12 verification suite.

---

## 5. Independent Reproduction (Python 3.12, pure stdlib, assertions enabled)

```sh
PY=/Users/narakensei/.local/share/uv/python/cpython-3.12-macos-aarch64-none/bin/python3.12
"$PY" -B unified-k/verify_unified.py
"$PY" -B unified-k/prover/verify_identities.py
"$PY" -B unified-k/prover/verify_synthesis.py
"$PY" -B unified-k/breaker/verify_witnesses_k8_9_10.py
"$PY" -B unified-k/breaker/verify_counterexamples.py
"$PY" -B unified-k/breaker/verify_wave2_counterexamples.py
"$PY" -B unified-k/breaker/verify_wave2_candidateA.py
"$PY" -B verify.py
```
