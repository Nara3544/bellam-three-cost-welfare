# Independent Mathematical Referee & Exact-Verifier Audit

**Scope.** Independent line-by-line audit of `unified-k/audit/PROOF_INVENTORY.md`, `unified-k/prover/{PREFIX_REDUCTION,DIAGONAL_TELESCOPING,PROJECTION_AND_VARIATION,UNIFIED_STATUS_AND_IMPOSSIBILITY}.md`, and `unified-k/breaker/{FINDINGS,WAVE2_FINDINGS}.md`, together with the companion standalone zero-float pure-stdlib verifier [verify_unified.py](../verify_unified.py). No existing tracked file, prover file, breaker file, or audit file was modified; no `git commit` or `git push` was run.

**Summary outcome.** Every **main theorem statement**, every **verified exact counterexample**, and all three **new upper-bound witnesses ($k=8,9,10$)** are **mathematically sound** and independently re-verified in zero-float pure-stdlib `fractions.Fraction` arithmetic. The audit found **two genuine algebraic/quantifier errors in prover proof text** (both statements remain true and carry 1-line exact repairs), **one sign flip in a conditional theorem hypothesis** (`PROJECTION_AND_VARIATION.md` Thm. 4(2)), **one missing guard assertion in breaker's `k >= 4` diagonal branch-and-bound verifiers** (harmless for all 4 published `k=4` instances, verified here), **two exact staircase boundary subtleties** (correctly identified by Wave 2 Breaker), **stale Wave 1 statements in `UNIFIED_STATUS_AND_IMPOSSIBILITY.md`**, and a minor numerical-display error in $K_D^{(2)}$ inside Breaker's summary docs.

---

## 1. Per-Theorem, Counterexample, and Witness Verdicts

### 1.1 `unified-k/prover/PREFIX_REDUCTION.md`

| Result | Verdict | Notes |
| :--- | :--- | :--- |
| §0 Model & tie-rule note (line 15) | **PASS WITH NOTES** | Minor citation imprecision: `DIAGONAL_TELESCOPING.md` Thm. 4(3) proves only $\gamma_k \le \gamma_k^{\tau_{\mathrm{rule}}} \le \tau_D^{(k)}$ (giving equality once $\gamma_k = \tau_D^{(k)}$), not unconditional $\gamma_k^{\tau_{\mathrm{rule}}} = \gamma_k$ (which comes directly from `finite-support/THEOREM.md` inequality (A)). |
| Thm. 1 (attainment, strict activation, $K_D^{(k)} < K_D^{(k-1)}$) | **PASS** | Coordinate dictionary with `FAMILY-INTERIOR.md` / `LAST-SPLIT.md` verified exact ($d_{\mathrm{FI}} = d/(1-s)$, $d_{\mathrm{FI}} < Kr \iff d < Ks$, $T_\kappa = \frac{1+r}{q}(B_k - \kappa L_k)$). |
| Thm. 2 ($\gamma_2 = \tau_D^{(2)}$, $K_D^{(2)} \in [6.7, 6.73)$, $K_D^{(k)} \le K_D^{(3)} < 57/10$) | **PASS** | Exact polynomial identity verified coefficient-by-coefficient; AM-GM equality at $x = 1/(1+a^{3/2})$ exact; adverse-tie boundary $Y_1 = 1 \implies I_1(1) = \{0\} \implies \theta_1(1) = 0$ airtight; rational witnesses re-verified. |
| §1 Remark ($\tau_D^{(k)} < \gamma_{k-1}$ conditional on $\mathrm{IH}(k-1)$) | **PASS** | Correctly refuses to deduce $\tau_D^{(k)} \le \gamma_{k-1}$ from unconditional $\gamma_k < \gamma_{k-1}$ alone. |
| Thm. 3 (translation, recursive caps (3)–(4), $S > 1$, $f_{k-1} < c_{k-1}$, $c_1 > \ell_C$) | **PASS** | Checked edge cases: $c_0 > 0$ with $V = c_0$ and $R < c_0$; $m = 1$ ($\gamma_1 = 1, \lambda_1 = 0, \rho_1 = 0$); $u = c_m$ opt-out under adverse ties; $k = 2, f_1 = c_1$ ($I_1(1) = \{0\}, \theta_1(1) = 0$); unbounded $V$ ($H < c_{k-1}/f_{k-1}$); Step 4 mass-collapse limit as $R_r \uparrow b$ (including $v = b, P(b) = 0$ and $P(v) = (v-b)a$). Remark on line 256 ($c_1 \ge b > \ell_C$) is also valid since the collapse only uses $c_1 < b$. |
| Prop. 4 (structure of $\mathcal{Z}$, item 3 iff condition) | **PASS** | Checked $l = 0$ tie ($Y_0 = 1 = \widetilde Y_i \implies I_i(1) = \{0\} \implies \theta_i(1) = 0$) vs $l \ge 1$ tie ($Y_l = \widetilde Y_i \implies c_l \in I_i(1) \implies \theta_i(1) \ge c_l > 0$). |
| Thm. 5 (positive collapse cases, `onlytop` for $K \le K_D^{(2)} - 1$) | **PASS** | Computer-free reduction to $B_2(g, 1-v)/L_2(g, 1-v) \ge K_D^{(2)}$ verified; $c_{k-1} = 1 - Fv > 1 - v$ ensures $\theta_{k-1}(1) \le 1-v < c_{k-1}$. |
| §3 eq. (6) (partial reduction sufficient condition) | **PASS** | Algebraic equivalence with $\widetilde \psi_K(u) \ge \psi_K^C(u)$ verified exact. |
| Thm. 6 ($k = 3, K = 67/10$ inactive-$c_1$ collapse/deletion obstruction) | **PASS** | Exact rational values `52203203/52060800 > 1 > 111397/112000` and deletion score `0.950521423 < 1` independently re-verified. |
| §4 Degenerate & boundary cases | **PASS** | Zero-mass, coincident atoms, $|\operatorname{supp}|=1$, $c_0 > 0$, $v \le c_{k-1}$, tie endpoints, $\ell_C \ge c_1$ all covered cleanly. |

### 1.2 `unified-k/prover/DIAGONAL_TELESCOPING.md`

| Result | Verdict | Notes |
| :--- | :--- | :--- |
| Thm. 1 (closed-form $\mathcal{T}_k$, $|\mathcal{T}_k|=1+2^{k-2}$, strict distinctness, $L_k, B_k$) | **PASS** | All identities (1)–(8) verified analytically and computationally for $k = 2,\dots,8$ (including $w = (i)$ depth-1 zero term in eq. (3), $r=2$ localization, and pairwise disjoint intervals $[U_j, c_j)$). |
| Thm. 2 (exact telescoping $1 - S_{\mathrm{raw}} = B_k - K L_k$) | **PASS** | Unconditional algebraic identity holds even without $Ks \ge d$ or monotonicity; $K s = d$ boundary and labeled-vertex sum verified exact for $k = 2,\dots,8$. |
| Thm. 3 (general-$k$ a.e. derivative bounds (14)–(15) on ordered cone) | **PASS** | Pairing identity (237)–(239) verified; $t_j(v) \in (U_j, c_j)$ for $v \in (c_{i-1}, c_i)$ verified; $i = k-1$ right endpoint $U_{k-1}$ ($\xi = 0$) including tie $Y_{k-2}=Y_{k-1}$ verified; exactness of upper bound $E n_{\mathrm{raw}}' \le KF - q n_{\mathrm{raw}}$ verified. |
| Cor. 3.1 (diagonal (16) and closed-form (17)) | **PASS** | $1/q \ge e^A \ge 1 + A + A^2/2$ and $\sum_{j<l} a_j a_l \le A^2/2$ verified exact. |
| **Cor. 3.2(2) ($k=4$, $0 < K \le 8$ raw monotonicity)** | **PASS WITH NOTES (proof defect; statement true)** | **Medium-severity proof bug at lines 294–295:** missing $-a_1^2 z$ term when expanding $(a_1 T^2 + s T - a_1 s E_0)/x^2$ (see §2.1 below for exact counterexample to the printed expansion and 1-line exact computer-free repair!). |
| §3 large-$K$ obstruction ($k=4, K = B_4/L_4 \approx 74.32$) | **PASS** | Honestly separated from the open $K \le K_D^{(k)}$ ($k \ge 5$) problem; numerical checks clearly labeled `[NUMERICAL EVIDENCE — NOT PROOF]`. |
| Thm. 4 (primal upper bound $\gamma_k \le \gamma_k^{\tau_{\mathrm{rule}}} \le \tau_D^{(k)}$, all $R \ge 0$, all tie rules) | **PASS** | Pointwise loss identity (19), ties at $R = t_j(v)$ and $R = c_j$ and $R = v_w$, non-tree reserves, tail $R \ge 1$, and downward perturbation $V_\varepsilon = V - \varepsilon$ all airtight. |

### 1.3 `unified-k/prover/PROJECTION_AND_VARIATION.md`

| Result | Verdict | Notes |
| :--- | :--- | :--- |
| **Prop. 1(1) (range condition for $\widetilde Y_i = \max_{r\ge i} Y_r$)** | **PASS WITH NOTES (minor wording/iff bug)** | **Low-severity wording bug at line 19:** states $0 < \widetilde c_1 < \cdots < \widetilde c_m < 1 \iff \max_i Y_i < 1$, contradicting its own next sentence. True iff is $\max_i Y_i < 1/P_1$ (while $\max_i Y_i < 1$ is equivalent to $0 < \widetilde c_1 < \cdots < \widetilde c_m < 1$ **and** $\widetilde \theta_1(1) > 0$, i.e. $c_0$ not bypassed). Items 2–5, Cor. 1.1, Thm. 1.2, and §1.2 are all **PASS**. |
| Thm. 2 (exact finite-$k$ adjoint $J_j^{(k)}$ and eqs. (5)–(9)) | **PASS** | Envelope-theorem derivation verified; one-sided derivative convention at ties $Y_i = Y_{i-1}$ inside $\mathcal{C}_k$ works cleanly since $w_{(i, i-1)} = 0$ and row-$i$ expression is exact on $Y_i \le Y_{i-1}$; independently verified via exact rational dual numbers for $k = 2, 3, 4, 5$ (and mean-preserving squeeze (9)). |
| **Thm. 3 (exact primal eqs. (10)–(15))** | **PASS WITH NOTES (2 staircase boundary caveats)** | Eq. (10) independently verified on a rational $k=3$ Motion-1 perturbation with zero quadrature error. **Two exact caveats to annotate** (caught by Wave 2 Breaker & re-verified here): (a) in eq. (11) (line 249), on a staircase seller with atom $w_{(j+1)} > 0$ at $v = c_j$ ($1 \le j \le m-1$), $\widehat J(c_j-; \beta_j) = \lambda J_j^{(k)}$ while $\widehat J(c_j+; \beta_j) = \lambda J_j^{(k)} - w_{(j+1)}\tau$ (the $P(c_j)$ cancels against $D_P$ jump!); (b) in eq. (15) $t \downarrow 0$ limit (line 276), $t_j(1) = U_j = c_{j-1}$ sits at a kink of $P$ with $P'(c_{j-1}+) - P'(c_{j-1}-) = \lambda f_{j-1} K / E(c_{j-1}) > 0$ (`RHS_l` for exact $B_{j-1} = B_j$, `RHS_r` for $\lim_{B_{j-1}\downarrow B_j}\lim_{t\downarrow 0}$). |
| **Thm. 4 (single-crossing reduction on compact box $\mathcal{B}$)** | **PASS WITH NOTES (sign flip in assumption 2)** | **Medium-severity typo at line 309:** writes "either $S < 1$ or $\sum W_i J_i^{(k)} < 0$ (i.e., $\partial_s S > 0$ cannot occur...)". Since $\partial_s S = -\frac{q}{1-s}\sum W_i J_i^{(k)}$, the statement should require **$\sum W_i J_i^{(k)} \ge 0$** (matching line 320 of its own proof!). Remaining proof (incl. automatic $K > A$ and $\partial_s(Ks - d) > 0$) is airtight. |

### 1.4 `unified-k/prover/UNIFIED_STATUS_AND_IMPOSSIBILITY.md` (parallel with Wave 2 Breaker)

| Result | Verdict | Notes |
| :--- | :--- | :--- |
| Thm. 1 ($k=3, K=13/2$ exact in-gap refutation of `H2a–d`, `H3c`) | **PASS** | Independently re-verified: exact $S = 1732236042970171/1729980000000000 > 1$, $N_{13/2}(c_2) \le 0.798856 < 1$, $\theta_1(1) > \ell_C$, and all $\bar Y \in (0, 1/P_1)$ strictly $< 1$ (`<= 0.999995046914`, 60 splits). Degenerate boundary $\bar Y = 1/P_1$ gives $S = 0$. |
| Cor. 1.1 (adjoint critical-point contradiction, $J_1^{(3)}=J_2^{(3)}=0$) | **PASS** | Global cone raw monotonicity $K^2(1+a_1)a_1^2 < d_{\min}^2$ and all boundary exclusions ($R_1=1$, $Ks=d$, $Y_2=0$, $Y_1 \le 1/2$) verified exact. |
| Cor. 1.2 & Theorem inventory | **PASS WITH NOTES (stale vs Wave 2 Breaker)** | Written in parallel with `WAVE2_FINDINGS.md` (16:56 vs 17:04). **Must be updated** for Wave 2 `k=4` in-gap `H2d/H3c` refutations, Wave 2 `k=3..7` Theorem 4(3) pinch-pair refutations, and Wave 2 Candidate A results (see §2.4). |
| Thm. 2 & Cor. 2.1 ($\gamma_8 < 0.8196123$, $\gamma_9 < 0.8175669$, $\gamma_{10} < 0.8159334$) | **PASS** | Independently re-verified by blind exact primal cut/midpoint/tail enumeration over all $R \ge 0$! Scope disclaimer (encloses witness ratio, **not** $\tau_D^{(k)}$) is accurately stated. |

### 1.5 Breaker Findings & Certificates (`FINDINGS.md`, `WAVE2_FINDINGS.md`, JSONs)

| Item | Verdict | Notes |
| :--- | :--- | :--- |
| `witnesses_k8_9_10.json` ($k=8,9,10$ upper witnesses) | **PASS** | All three re-verified blindly from scratch in zero-float `Fraction` (65/129/257 buyers, 67/131/259 cuts, 134/262/518 probes, exact `best_R = 0`, exact enclosures, strict ordering from $\Gamma_{\mathrm{hi}}$ to $\gamma_{2,\mathrm{hi}}$). |
| `counterexamples.json` (Wave 1, flagship subset checked) | **PASS WITH NOTES** | `H1a_k4_global`, `H1a_k4_Sge1_largeK20`, `H2c_k3_global`, `H2d_H3c_H2abc_k3_EXACT_IN_GAP`, `H3a_k7_j5_Sge1` independently re-verified. **Missing code guard** in `exact_sup_diag_ub` (see §2.3) — verified to hold for all 4 published `k=4` certificates! Also minor display error in $K_D^{(2)}$ (§2.5). |
| `wave2_counterexamples.json` (Wave 2, flagship subset checked) | **PASS WITH NOTES** | `H2d_H3c_H2abc_Thm4_3_k4_EXACT_IN_GAP` ($k=4, K=1127/200$), `Thm4_3_k5_drop_12_and_sum_EXACT_IN_GAP`, and `Thm4_3_k5_drop_23_EXACT_IN_GAP` independently re-verified (including dual-number $J^{(4)}, J^{(5)}$ and independent `k=4` branch-and-bound with explicit `y_eps` tail proof!). Same missing `y_eps` guard in `exact_sup_diag_ub_fast` (§2.3); harmless dead stub `node_ub` in `verify_wave2_counterexamples.py:253`. |
| `WAVE2_FINDINGS.md` §4 (Candidate A boundary subtleties) | **PASS** | Both exact boundary identities (eq. (11) atom jump $w_{(j+1)}\tau$ and eq. (15) kink jump $\lambda f_{j-1} K / E(c_{j-1})$) independently re-derived and verified exact in `verify_unified.py` section `(d)` on `k=3` repo explicit staircase. |

---

## 2. Exact Bugs, Subtle Gaps, and Corrections Needed

### 2.1 `[MEDIUM — proof defect, true statement]` `DIAGONAL_TELESCOPING.md` lines 294–295 (Corollary 3.2(2))
- **Defect:** Expanding $(a_1 T^2 + s T - a_1 s E_0)/x^2$ (with $T/x = z + a_1(1-a_2)$, $E_0/x = z + a_1 + a_2$) yields
  $$z^2 + z a_1(1 + a_1)(1 - 2a_2) + a_1^3(1 - a_2)^2,$$
  **not** $z^2 + z a_1(1 - 2a_2 + 2a_1(1-a_2)) + a_1^3(1-a_2)^2$ (the $-a_1^2 z$ term from $-a_1 z(z + a_1 + a_2)$ was dropped). When $a_2 \in (1/2, 1)$, $a_1^2(1-2a_2) < 0$, so line 295's deduction `> z(z - a_1(2a_2 - 1))` does not follow as written. Concrete mismatch checked in `verify_unified.py` section `(g)` at $(a_1, a_2, z) = (1/2, 3/4, 1/2)$: `lhs = true_exp = 9/128`, printed line 294 = `25/128`.
- **Exact 1-line computer-free repair:** The corollary statement ($k=4, 0 < K \le 8$) **remains true**. Using line 303's already-proved exact identity,
  $$\frac{1}{q_{12}} - 1 - A_{12} = \frac{a_1^2}{(1-a_1)(1-a_2)} + \frac{a_2^2}{1-a_2} + \frac{a_1 a_2}{1-a_2} > \frac{a_1(1 + a_1) a_2}{1-a_2}$$
  (since the difference is $\frac{a_1^2(\frac{1}{1-a_1} - a_2) + a_2^2}{1-a_2} > 0$). Hence $z > \frac{a_1(1+a_1)a_2}{K - (K+1)a_2} \ge a_1(1+a_1)(2a_2 - 1)$ for all $0 < K \le 8$ by the **exact same** quadratic inequality $2(K+1)a_2^2 - 3Ka_2 + K \ge 0$ of line 311!

### 2.2 `[MEDIUM — sign flip in hypothesis]` `PROJECTION_AND_VARIATION.md` line 309 (Theorem 4(2))
- **Defect:** Assumption 2 states "either $S(a, Y; K) < 1$ or $\sum_{i=1}^{k-1} W_i J_i^{(k)} < 0$ (i.e., $\partial_s S > 0$ cannot occur at a maximizer with $s = s_{\max}$ and $S \ge 1$)." Because $\partial_s S = -\frac{q}{1-s}\sum W_i J_i^{(k)}$, $\sum W_i J_i^{(k)} < 0$ *is* $\partial_s S > 0$ (the opposite sign).
- **Correction:** Replace `< 0` with `>= 0` (i.e., $\partial_s S \le 0$ when $s = s_{\max}$ and $S \ge 1$), matching the exact contrapositive used in the proof at line 320.

### 2.3 `[MEDIUM — missing verifier guard]` `verify_counterexamples.py:154–155` and `verify_wave2_counterexamples.py:308–309`
- **Defect:** Both `exact_sup_diag_ub` and `exact_sup_diag_ub_fast` set `y_eps = min(1/1000, upper_target / (2*sum_a*K))` and `max_done_ub = sum_a * K * y_eps`, assuming $n_K(c_{k-2}) \le K$ on $(0, y_\varepsilon]$. For $k = 3$, $n_K(c_1) < K$ holds unconditionally. For $k \ge 4$, $n_K(c_{k-2}) \le K$ is **not** automatic and is **not asserted** in either Breaker verifier (it would be unsound for arbitrary $k \ge 4$ calls without a check).
- **Audit result:** For $k = 4$, a sufficient condition is $a_1 y_\varepsilon K \le d(y_\varepsilon)$ (bounding shading on $[c_1, c_2]$ below $M$). `verify_unified.py` section `(e)(v-aux)` verifies that $a_1 y_\varepsilon K < d(y_\varepsilon)$ holds strictly for **all four** published $k = 4$ `H2d` certificates (`H2d_k4_global_at_Kd`, `H2d_k4_Sge1_largeK12`, `H2d_H3c_H2abc_Thm4_3_k4_EXACT_IN_GAP`, `H2d_H3c_H2abc_k4_K564_EXACT_IN_GAP`), and `prove_k4_all_diag_lt_1` in `verify_unified.py` enforces it with `assert`.
- **Soundness check on `exact_diag_ub_on_interval` & `exact_diag_mono_tree_ub`:** Both interval recursions were audited line-by-line and confirmed **100% sound** (including `cand = K + (w[1]*n_c1_ub - d_L/u_hi)/(1+w[1])` monotonicity in $r$, `e_lo`/`e_hi` sign branching on `num_fixed + alpha*K`, diagonal no-bypass for $u < 1$, and simultaneous interval raw-monotonicity check using $\rho_i \bar F_{i-1} = \bar F_i - \bar F_{i-1}$). Minor cleanup: delete the unused dead stub `node_ub` at `verify_wave2_counterexamples.py:253–256`.

### 2.4 `[HIGH — stale synthesis statements]` `UNIFIED_STATUS_AND_IMPOSSIBILITY.md` vs Wave 2 Breaker
- `UNIFIED_STATUS_AND_IMPOSSIBILITY.md` was written before Wave 2 Breaker completed. Line 138 says "**H2d/H3c** survived all tested scans for $k = 4, \dots, 8$" — this is **false for $k = 4$**: Wave 2 Breaker certified exact pure-`Fraction` refutations of fixed-$a$ `H2d`/`H3c`/`H2abc` strictly inside $(K_D^{(4)}, K_D^{(3)})$ at $K = 1127/200$ and $K = 141/25$.
- It also omits: (i) the exact Wave 2 refutations of unrestricted Prover Theorem 4(3) (single-crossing of $J^{(k)}$) across **all $k = 3, 4, 5, 6, 7$** strictly inside $(K_D^{(k)}, K_D^{(k-1)})$ via the universal pinch-pair mechanism (`wave2_counterexamples.json`); (ii) the Wave 2 Candidate A exact results (`wave2_candidateA.json`), including the $\approx 55\%$ plateau of $|\mathrm{RHS}_r / \mathrm{LHS}|$ at $j=2$ for $k = 6\text{–}10$; and (iii) the two exact staircase boundary subtleties in `PROJECTION_AND_VARIATION.md` eqs. (11) and (15).

### 2.5 `[LOW — minor wording / citation / reference-number discrepancies]`
1. `PROJECTION_AND_VARIATION.md` line 19: Prop. 1(1) iff condition should be $\max_i Y_i < 1/P_1$ (not $< 1$).
2. `PROJECTION_AND_VARIATION.md` lines 249 & 276: annotate eq. (11) atom jump ($\widehat J(c_j-) = \lambda J_j^{(k)}$, $\widehat J(c_j+) = \lambda J_j^{(k)} - w_{(j+1)}\tau$ for $1 \le j \le m-1$) and eq. (15) kink at $t_j(1) = c_{j-1}$ (`RHS_l` vs `RHS_r`).
3. `PREFIX_REDUCTION.md` line 15: cite `finite-support/THEOREM.md` (A) for unconditional equal tie-rule infima across arbitrary $k$ (not only `DIAGONAL_TELESCOPING.md` Thm. 4).
4. `FINDINGS.md` line 8, `WAVE2_FINDINGS.md` line 7, and `counterexamples.json` line 289 list $K_D^{(2)} \approx 6.729031554449$ ($\tau_D^{(2)} \approx 0.870617684382$). The true algebraic value (from $(u+1)^2(u^3 - u^2 + 2u - 1) = 0$, matching `PROOF_INVENTORY.md` line 141) is **$K_D^{(2)} = 6.7290315379809308\dots$** ($\tau_D^{(2)} = 0.8706176841062248\dots$). Discrepancy is $+1.65 \times 10^{-8}$ in $K_D^{(2)}$ (harmless for all gap inequalities).
5. `WAVE2_FINDINGS.md` line 58 correctly flags that `Thm4_3_k7_drop_23_EXACT_IN_GAP` uses $K = 592/125 = 4.736$, which sits strictly below the optimal $K_D^{(6)} \approx 4.7390535$ (though slightly above the repo's preliminary `six-cost/DIAGONAL-LOWER.md` bound $2367/500 = 4.734$). That caveat should be retained whenever citing the $k=7$ Theorem 4(3) witness.

---

## 3. Standalone Zero-Float Verifier (`unified-k/verify_unified.py`)

- **Command:** `/Users/narakensei/.local/share/uv/python/cpython-3.12-macos-aarch64-none/bin/python3.12 -B unified-k/verify_unified.py`
- **AST audit:** `float literals: 0`, `float name refs: 0`, imports = `['__future__', 'bisect', 'fractions', 'heapq', 'json', 'pathlib', 'sys', 'typing']` (zero prover/breaker imports, assertions enforced, refuses `-O`).
- **Exit status:** `0` (duration `1m18s`).

Exact output:
```text
=== (a) Base case k=2 exact polynomial & k=3 rational witnesses ===
  k=2 exact polynomial identity PASS; K_D^(2) in [6.729031537980930, 6.729031537980930]
  k=2 witness u=57/100: K2 = 6.729032904578 < 673/100
  k=3 K3(1/6,1/5,1/10)      = 5.689090909090 < 57/10
  k=3 K3(18/100,23/100,13/100) = 5.651455190830 < 17/3
  k=3 repo K3(1/6,1/4,1/8)  = 38653/6825 (5.663443223443) < 17/3
=== (b) Closed-form tree T_k, strict distinctness, and exact telescoping (k=2..8) ===
  PASS k=2: |T_k|=2 (==1+2^0), distinct=True, telescoping exact (incl. Ks=d), mono(13)=True, K_tree=7.333333333
  PASS k=3: |T_k|=3 (==1+2^1), distinct=True, telescoping exact (incl. Ks=d), mono(13)=True, K_tree=6.093333333
  PASS k=4: |T_k|=5 (==1+2^2), distinct=True, telescoping exact (incl. Ks=d), mono(13)=True, K_tree=5.620046878
  PASS k=5: |T_k|=9 (==1+2^3), distinct=True, telescoping exact (incl. Ks=d), mono(13)=True, K_tree=5.370652879
  PASS k=6: |T_k|=17 (==1+2^4), distinct=True, telescoping exact (incl. Ks=d), mono(13)=True, K_tree=5.216959559
  PASS k=7: |T_k|=33 (==1+2^5), distinct=True, telescoping exact (incl. Ks=d), mono(13)=True, K_tree=5.112849265
  PASS k=8: |T_k|=65 (==1+2^6), distinct=True, telescoping exact (incl. Ks=d), mono(13)=True, K_tree=5.037698669
=== (c) Exact finite-k adjoint J^(k) verified by exact rational Dual numbers (k=2..5) ===
  PASS k=2: dual dS/dY_j == q*a_j*J_j^(k) exact; J=['1.41666']
  PASS k=3: dual dS/dY_j == q*a_j*J_j^(k) exact; J=['-25.07670', '4.35385']
  PASS k=4: dual dS/dY_j == q*a_j*J_j^(k) exact; J=['-14.85033', '3.45968', '4.42785']
  PASS k=5: dual dS/dY_j == q*a_j*J_j^(k) exact; J=['-12.97878', '1.60141', '4.02290', '4.60396']
=== (d) Exact non-asymptotic primal eq. (10) (k=3 Motion 1) + eq. (11)/(15) boundary subtleties ===
  PASS eq. (10) exact zero-quadrature identity: lhs_diff == rhs == 0.003628627573
  PASS eq. (11) atom jump: hat_J(c1-) == lam*J1, jump == w2*tau == 0.686479853318
  PASS eq. (15) kink jump: P'(c1+) - P'(c1-) == lam*f1*K/E(c1) == 0.627638723034
=== (e) Independent exact rational verification of flagship counterexamples ===
  PASS (i) Thm 6 inactive c1: S_orig>=1.002735321 > 1 > 0.994616071 (collapse), 0.950521423 (delete)
  PASS (ii) H1a_k4_global: S_orig>=0.244519186 > 0.239684943>=S_proj (K=553/100)
  PASS (ii) H1a_k4_Sge1_largeK20: S_orig>=1.343801133 > 1.341561910>=S_proj (K=20)
  PASS (iii) H2c_k3_global: S_orig>=0.611175629 > 0.568567465>=S_proj (same M exact)
  PASS (iv) k=3 H2d/H3c/H2abc IN GAP: S_orig=1.001304086157 > 1 > 0.999995046914 (ALL diag (0,1/P1), sp=60), N(c2)<=0.798856160<1
  PASS (v) k=4 H2d/H3c/Thm4(3) IN GAP: S_orig=1.000113276684 > 1 > 0.999999153001 (ALL diag (0,1/P1), sp=277, y_eps=1/1000 proved), J=['0.0391', '-1.3720', '2.6075']
  PASS (v-aux) small-y tail bound a_1*y_eps*K < d(y_eps) holds for all 4 k=4 H2d certificates
  PASS (vi) H3a k=7 squeeze IN GAP: S_orig=1.0005047027 > 1.0004949568=S_proj > 1 (same M exact)
  PASS (vii) Thm4_3_k5_drop_12_and_sum_EXACT_IN_GAP: S=1.0000015735>1, J=['0.4304', '-0.4335', '3.5011', '3.3620'], sumWJ=0.732973, dual=OK
  PASS (vii) Thm4_3_k5_drop_23_EXACT_IN_GAP: S=1.0002681736>1, J=['-19.3237', '0.2189', '-0.2148', '3.8994'], sumWJ=-0.597118, dual=OK
=== (f) Independent blind primal verification of k=8, 9, 10 witnesses ===
  PASS k=8: buyers=65, blind_cuts=67, probes=134, max_R_ratio=0.819612280863820575 in [0.819612280863820575, 0.819612280863820576)
  PASS k=9: buyers=129, blind_cuts=131, probes=262, max_R_ratio=0.817566823906909670 in [0.817566823906909670, 0.817566823906909671)
  PASS k=10: buyers=257, blind_cuts=259, probes=518, max_R_ratio=0.815933338994149574 in [0.815933338994149574, 0.815933338994149575)
  PASS strict ordering: Gamma_hi < tau_10 < tau_9 < tau_8 < g7_lo < ... < g2_hi
    tau_hi^(8)  < 0.8196123 (gap to g7_lo = 0.002632996004)
    tau_hi^(9)  < 0.8175669
    tau_hi^(10) < 0.8159334 (gap above Gamma_hi = 0.014429603859)
=== (g) Audit check: DIAGONAL_TELESCOPING.md Cor 3.2(2) typo & exact repair ===
  PASS typo confirmed at (1/2, 3/4, 1/2): lhs=9/128, doc=25/128, true=9/128; repair identity exact!

ALL STANDALONE ZERO-FLOAT EXACT RATIONAL AUDIT CHECKS PASSED!
```

---

## 4. Specific Items `unified-k/README.md` and `unified-k/NEGATIVE_RESULTS.md` Must State Accurately

1. **Do NOT conflate Wave 1–2 refutations with `H4`:** State prominently that the global staircase conjecture **H4** ($\gamma_k = \tau_D^{(k)}$ for all $k \ge 2$) **remains `[OPEN]`** and survived all adversarial attacks for $k = 3,\dots,8$. None of the counterexamples refutes **H4**.
2. **Wave 2 update on `H2d` / `H3c`:** Fixed-$a$ `H2d` and `H3c` (plus `H2a/b/c`) are **EXACTLY REFUTED** strictly inside $(K_D^{(k)}, K_D^{(k-1)})$ on strictly ordered, strictly active, low-test-satisfying sellers for **both $k = 3$ ($K = 13/2$) and $k = 4$ ($K = 1127/200$ and $K = 141/25$)** — superseding the Wave 1 line in `UNIFIED_STATUS_AND_IMPOSSIBILITY.md` saying $k=4$ survived! (For $k = 5,\dots,8$ in-gap and at $a = a_D^{(k)}$, survival is `[NUMERICAL EVIDENCE — NOT PROOF]` only.)
3. **Wave 2 update on Prover Theorem 4(3) (single-crossing of $J^{(k)}$):** **EXACTLY REFUTED** strictly inside $(K_D^{(k)}, K_D^{(k-1)})$ on active ordered sellers with $n_{\mathrm{raw}} \equiv n_K$ for **all $k = 3, 4, 5, 6, 7$** via the universal pinch-pair mechanism (clause (b) for $k=3..7$, clause (a) for $k=3,4$, clause (c) for $k=4,5$). Explicitly note that every tested failure sits well above $K_D^{(k)}$ ($\ge 11\%$ of the gap for $k=3$; $\sim 46\%\text{–}79\%$ for $k=4..7$, numerical evidence only) and that `k = 7` uses $K = 4.736 < K_D^{(6)} \approx 4.7390535$ (not strictly below the repo's preliminary $4.734$ bound).
4. **Upper-bound scope for $k = 8, 9, 10$:** State unambiguously that $[\tau_{\mathrm{lo}}^{(k)}, \tau_{\mathrm{hi}}^{(k)})$ encloses **the single rational witness ratio** $\tau_D^{(k)}(a^{(k)}, s^{(k)})$ (hence $\gamma_k \le \gamma_k^{\tau_{\mathrm{rule}}} \le \tau_D^{(k)} < \tau_{\mathrm{hi}}^{(k)}$ for all well-defined tie rules), **NOT** the infimum $\tau_D^{(k)}$. Do **not** claim $\tau_{\mathrm{lo}}^{(k)} \le \tau_D^{(k)}$ or $\gamma_k \ge \tau_{\mathrm{lo}}^{(k)}$ for $k \in \{8, 9, 10\}$.
5. **Exact algebraic value of $K_D^{(2)}$:** Use $K_D^{(2)} = 6.7290315379809308\dots$ ($\tau_D^{(2)} = 0.8706176841062248\dots$), not `6.729031554449`.
6. **Candidate A boundary subtleties & $j=2$ plateau:** In `NEGATIVE_RESULTS.md` / roadmap, record both exact staircase boundary formulas (eq. (11) atom jump $w_{(j+1)}\tau$ and eq. (15) kink `RHS_l` vs `RHS_r`), the $k=3$ suboptimal repo witness failing `LHS < RHS_r` by $1.0\%$, and the non-shrinking $\approx 55\%$ plateau of $|\mathrm{RHS}_r/\mathrm{LHS}|$ at $j = 2$ for $k = 6\text{–}10$.
7. **Asymptotic non-effectiveness:** Keep the 2-term expansion $\Gamma + C/k + C_2/k^2$ and cubic residuals strictly labeled `[NUMERICAL EVIDENCE — NOT PROOF]`; no effective $k_1$ or individual sharpness proof for $k \ge 8$ is claimed.
8. **Three minor errata to log/fix in prover docs:** (i) `DIAGONAL_TELESCOPING.md` Cor. 3.2(2) lines 294–295 + 1-line exact repair; (ii) `PROJECTION_AND_VARIATION.md` Thm. 4(2) line 309 sign flip (`< 0` $\to$ `>= 0`); (iii) `PROJECTION_AND_VARIATION.md` Prop. 1(1) line 19 iff condition (`< 1` $\to$ `< 1/P_1`).
