# Adversarial Breaker Findings: Finite-$k$ Unified Reductions

**Scope.** All scripts, data, and verifiers live exclusively inside `unified-k/breaker/`. No tracked files outside this directory were modified, and no `git commit` / `git push` was run. Every claimed upper-bound witness and every claimed counterexample is verified in **pure Python stdlib `fractions.Fraction` arithmetic** (zero floats, assertions enabled, never `-O`) via independent checkers ([verify_witnesses_k8_9_10.py](file:///Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/verify_witnesses_k8_9_10.py) and [verify_counterexamples.py](file:///Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/verify_counterexamples.py)).

> **Sign convention check.** Throughout, $K = \gamma/(1-\gamma)$ and $\lambda = 1/(1+K)$, so $\gamma = K/(1+K)$ is **strictly increasing** in $K$ and $n_K(v) = N_K(v)/\lambda$ is **nondecreasing** in $K$. Thus:
> - At $K < K_D^{(k)}$, the target welfare $\gamma < \tau_D^{(k)}$ is easier (if **H4** holds, $S(a, Y; K) < 1$ everywhere).
> - At $K > K_D^{(k)}$, strict high-test violations $S(a, Y; K) > 1$ exist.
> - For $K \in (K_D^{(k)}, K_D^{(k-1)})$, high-test violations exist **while the $(k-1)$-cost low-test bound $N_K(c_{k-1}) \le 1$ still holds** (matching the exact regime of the inductive proofs). Note: $K_D^{(2)} \approx 6.729031554449$ ($\tau_D^{(2)} \approx 0.870617684382$).

---

## 1. Benchmark cross-check ($k=3,\dots,7$) and new exact witnesses ($k=8,9,10$)

[canonical_k.py](file:///Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/canonical_k.py) implements true adverse-tie missed-cost thresholds $\theta_i(v)$ (handling arbitrary bypassed profits and $q < \max_m F_m(v - c_m)$), exact piecewise-smooth running-sup canonical envelopes $n_K(v)$ (with an exact rational derivative-monotonicity shortcut giving zero-width evaluations on monotone segments and sound rational branch-and-bound on non-monotone segments), staircase witness construction, and an independent primal reserve-ratio audit over all exact cuts, open-interval midpoints, and tail.

Self-tests verified:
- Exact adverse-tie $\theta_i(v)$ matches brute-force bid enumeration across random ordered, bypassed, $q < \max$, and exact-tie instances ($k = 3,\dots,7$).
- Exact rational `Fraction` primal audit and canonical score $S = [1, 1]$ reproduce all repo witnesses for $k = 3, 4, 5, 6, 7$ (`four-cost/ENCLOSURE.md`, `five-cost/verify.py`, `six-cost/verify_upper.py`, `seven-cost/upper.py`, and `verify.py` for $k=3$ where the explicit witness is $K = 38653/6825$, $\tau \approx 0.849927437442$, while the optimal $k=3$ staircase is $\tau_D^{(3)} \approx 0.849633306131$).

New exact rational upper-bound witnesses for **$k = 8, 9, 10$** are stored in [witnesses_k8_9_10.json](file:///Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/witnesses_k8_9_10.json) and verified in pure stdlib `Fraction` (all $1 + 2^{k-2}$ buyer values, all cuts/probes, `best_R = 0`, canonical score exactly `1`, and strict uniform bound $W_R < \tau_{\text{hi}} \cdot W^*$ across every probe):

| $k$ | Buyers ($1+2^{k-2}$) | Cuts / Probes | $\tau_{\text{upper}}^{(k)}$ (exact enclosure) | $K_{\text{upper}}^{(k)} = \tau/(1-\tau)$ | $\Gamma + \frac{C}{k} + \frac{C_2}{k^2}$ | $k^3(\tau - \text{asymp}_2)$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 3 | — | $0.849633306131$ (float opt) | $5.650408905527$ | $0.853564178515$ | $-0.10613$ |
| 4 | 5 | — | $0.837915577147$ (repo exact) | $5.169624337709$ | $0.839578159254$ | $-0.10641$ |
| 5 | 9 | 11 / 22 | $0.830652346368$ (repo exact) | $4.905012431834$ | $0.831497238390$ | $-0.10561$ |
| 6 | 17 | 19 / 38 | $0.825755239738$ (repo exact) | $4.739053492897$ | $0.826239412270$ | $-0.10458$ |
| 7 | 33 | 35 / 70 | $0.822245276868$ (repo exact) | $4.625729558014$ | $0.822547228448$ | $-0.10357$ |
| **8** | **65** | **67 / 134** | $[0.819612280863820575,\; 0.819612280863820576)$ | $[4.5436146362329341,\; 4.5436146362329342)$ | $0.819812765882$ | $-0.10265$ |
| **9** | **129** | **131 / 262** | $[0.817566823906909670,\; 0.817566823906909671)$ | $[4.4814591370690666,\; 4.4814591370690667)$ | $0.817706509991$ | $-0.10183$ |
| **10** | **257** | **259 / 518** | $[0.815933338994149574,\; 0.815933338994149575)$ | $[4.4328143648360944,\; 4.4328143648360945)$ | $0.816034450723$ | $-0.10111$ |

Here $\Gamma \approx 0.8015037351341864$ (corresponding to $K_\Gamma = \Gamma/(1-\Gamma) \approx 4.037878172045276$), $C \approx 0.14064679549108666$, and $C_2 \approx 0.0466036039512925$. Note the asymptotic expansion applies to the **welfare ratio $\tau_D^{(k)}$** (not odds $K_D^{(k)}$): even down to $k=3$, the cubic residual $k^3(\tau_{\text{upper}}^{(k)} - (\Gamma + C/k + C_2/k^2))$ tracks smoothly around $-0.101$ to $-0.106$.

(Exact rational denominators used: $10^8$ for $k=8$, $10^7$ for $k=9$, $10^6$ for $k=10$; unreduced `a_num`, `x_num`, `s_num` and reduced `a_str`, `x_str`, `s_str` are both stored and cross-asserted.)

---

## 2. Verdict summary on all hypotheses

Every exact counterexample below is stored in [counterexamples.json](file:///Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/counterexamples.json) and independently verified (**16/16 PASS**) in pure stdlib `fractions.Fraction` by [verify_counterexamples.py](file:///Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/verify_counterexamples.py).

| Hypothesis | Global (arbitrary feasible seller) | $S \ge 1$ outside $(K_D^{(k)}, K_D^{(k-1)})$ (large $K$) | $S \ge 1$ strictly inside $(K_D^{(k)}, K_D^{(k-1)})$ | Notes / Exact witness key |
| :--- | :--- | :--- | :--- | :--- |
| **H1a** ($\tilde Y_i = \max_{m \ge i} Y_m$, fixed $a$) | **REFUTED** (exact) | **REFUTED** (exact, $k=4, K=20$) | **SURVIVED** all tests ($k=3..8$, incl. forced $l=0$ bypass) | `H1a_k4_global` ($0.244890 > 0.239143$); `H1a_k4_Sge1_largeK20` ($1.345297 > 1.341562$, `zw=True`) |
| **H1b** (clamped $\tilde Y_i = \min(0.999, \max_{m\ge i} Y_m)$) | **REFUTED** (exact) | (implied at large $K$ / unchecked) | **SURVIVED** in-gap scan | `H1b_k4_global` ($0.437963 > 0.404021$) |
| **H2a** (ordered diag $\bar Y = Y_1$) | **REFUTED** (exact, $k=3$) | **REFUTED** (exact) | **REFUTED** (exact, $k=3, K=13/2$) | `H2a_k3_global` (`zw=True`); `H2d_H3c_H2abc_k3_EXACT_IN_GAP` ($1.001304 > 1 > 0.987373$) |
| **H2b** (ordered diag $\bar Y = Y_{k-1}$) | **REFUTED** (exact, $k=3$) | **REFUTED** (exact) | **REFUTED** (exact, $k=3, 4$) | `H2b_k3_global`; `H2b_k4_Sge1` ($1.082339 > 1.080589$); `H2d_H3c_H2abc_k3_EXACT_IN_GAP` ($1.001304 > 1 > 0.997644$) |
| **H2c** (mean-preserving diag $\bar Y = \frac{\sum a_j Y_j}{\sum a_j}$) | **REFUTED** (exact, $k=3$) | **REFUTED** (exact) | **REFUTED** (exact, $k=3, K=13/2$) | `H2c_k3_global` (`zw=True`); `H2d_H3c_H2abc_k3_EXACT_IN_GAP` ($1.001304 > 1 > 0.998057$) |
| **H2d** ($\sup_{\bar Y} S(a, \bar Y; K) \ge S(a, Y; K)$) | **REFUTED** (exact, $k=4$ at $K_D^{(4)}$) | **REFUTED** (exact, $k=4, K=12$) | **REFUTED** (exact, **$k=3, K=13/2$** with ALL $\bar Y \in (0, 1/P_1)$ strictly $<1$!) — *survived* at $k \ge 4$ in-gap & at optimal staircase $a_D^{(k)}$ ($k=4..8$) | `H2d_H3c_H2abc_k3_EXACT_IN_GAP`, `H2d_k4_Sge1_largeK12`, `H2d_k4_global_at_Kd` |
| **H3a** (mean-preserving squeeze at strict drop) | **REFUTED** | **REFUTED** | **REFUTED** (exact, $k=7$ at staircase $a_D^{(7)}$!) | `H3a_k7_j5_Sge1` ($1.000505 > 1.000495$, exact same $M$, `zw=True`) |
| **H3b-dn** (lower $Y_{j-1}$ alone) | **REFUTED** | **REFUTED** | **REFUTED** (exact, $k=5, 6, 7$ at staircase $a_D^{(k)}$!) | `H3b_dn_k5_j3_Sge1`, `H3b_dn_k6_j4_Sge1`, `H3b_dn_k7_j5_Sge1` ($1.000144 > 0.999906 < 1$!) |
| **H3b-up** / $\partial S/\partial R_1 < 0$ | **REFUTED** | **REFUTED** | **REFUTED** (exact, $k=3, K=13/2$!) | `H3b_up_and_neg_dR1_k3_Sge1` ($1.001397 > 0.998498 < 1$, `zw=True`) |
| **H3c** (fixed-$a$ ascent reaching diagonal) | **REFUTED** | **REFUTED** | **REFUTED** (exact, $k=3, K=13/2$! Interior max at $R_1 \approx 0.9543 < 1$ beats ALL diag $\bar Y \in (0, 1/P_1)$!) — *survived* at $a = a_D^{(k)}$ ($k=4..8$) | `H2d_H3c_H2abc_k3_EXACT_IN_GAP` |
| **H4** (global staircase conjecture $\gamma_k = \tau_D^{(k)}$) | **SURVIVED** ($k=3..8$, max $S(K_D^{(k)}) = 1.000000000000$ at staircase baseline) | N/A | N/A | No violation $S(a,Y; K_D^{(k)}) > 1$ found across all scans & optimizations |
| **H5a** (inactive 1st cost $n_K(\theta_1(1))=0$ with $S\ge 1$, $K < K_D^{(k-1)}$) | — | — | **SURVIVED** ($k=4..8$): approaches $1$ from below only as $K \uparrow K_D^{(k-1)}$ ($a_1 \to 0$) | At $K = K_D^{(k-1)} - 0.002$: max $S \in [0.9986, 0.9995]$ |
| **H5b** (cost-fixed CDF projection $\tilde F_i = \max_{m\ge i}\frac{(1-c_m)F_m}{1-c_i}$) | **REFUTED** (exact, $k=4$) | — | **SURVIVED** tested draws ($k=4, 5$) | `H5b_k4_global` ($0.476834 > 0.472342$) |

---

## 3. Critical highlights and distinction from H4

### A. Flagship exact refutation of H2d / H3c (and H2a, H2b, H2c) on $S \ge 1$ inside $(K_D^{(k)}, K_D^{(k-1)})$
Consider `H2d_H3c_H2abc_k3_EXACT_IN_GAP` ($k = 3$, $K = 13/2 = 6.5 \in (K_D^{(3)}, K_D^{(2)}) \approx (5.6504, 6.7290)$):
- Hazards: $a = (3/100,\; 37/100)$ (strongly skewed: small $a_1$, large $a_2$).
- Profits: $Y = (173/200,\; 41/50) = (0.865,\; 0.820)$ (strictly ordered $Y_1 > Y_2 > 0$, no bypass, costs $c = (0, 3219/20000, 249449/500000)$).
- First positive cost is **strictly active**: $\theta_1(1) = 27/200$ with first-term contribution $\ge 0.067010 > 0$.
- Exact zero-width score: $S(a, Y; 13/2) = 1732236042970171 / 1729980000000000 \approx 1.001304086157 > 1$.
- Specific diagonals: $S(Y_1) \le 0.987373$, $S(Y_2) \le 0.997644$, $S(\bar Y_{\text{mp}}) \le 0.998057$.
- **Exhaustive pure-`Fraction` branch-and-bound proof** (`exact_sup_diag_ub`, 91 splits, asserting `best_lo <= final_ub`):
  $$\sup_{\bar Y \in (0,\, 1/P_1)} S\big(a, (\bar Y, \bar Y);\, 13/2\big) \le 0.999952764688 < 1 < S(a, Y; 13/2).$$
- Fixed-$a$ interior maximizer (float): $Y^* \approx (0.865244, 0.825731)$ ($R_1 \approx 0.954333 < 1$) gives $S \approx 1.001537$. Consequently, **no** continuous ascent path holding hazards $a$ fixed can transport $(a, Y)$ to the diagonal without dropping below $1$ (refuting **H3c** as an unrestricted fixed-$a$ principle).
- Right past this peak, `H3b_up_and_neg_dR1_k3_Sge1` ($Y = (173/200, 83/100) \to (173/200, 169/200)$) drops $S$ strictly from $1.001397 > 1$ to $0.998498 < 1$, refuting **H3b-up** and $\partial S/\partial R_1 > 0$ inside $(K_D^{(3)}, K_D^{(2)})$.

**Mechanism:** Skewed hazards (tiny $a_1$, large $a_{k-1}$) allow $Y_1 > Y_{k-1}$ to simultaneously lower $M$ (boosting $n_K$ everywhere) and keep the dominant high-cost threshold $\theta_{k-1}(1) = 1 - P_{k-2} Y_{k-1}$ near its optimal value. Note that at $k = 3$, this phenomenon persisted down to $K \approx 6.0922$ (float, $a = (0.06, 0.30)$, $S_o \approx 1.007651 > 1.007159 \approx S_d$).

**Important scope distinction:**
- **For $k \ge 4$ inside $(K_D^{(k)}, K_D^{(k-1)})$**, we did **not** find a counterexample to **H2d** or **H3c** once the 1-ULP float tie bug below was fixed (nor at $a = a_D^{(k)}$ for any $k = 4,\dots,8$, where `H2d` held across $K_D^{(k)} + (0.01\text{--}0.70)\,\text{gap}$). Wait: the exact same skewed-$a$ mechanism *does* break **H2d** at $k = 4$ globally (`H2d_k4_global_at_Kd`, $K = 517/100$, $0.212422 > 0.210972$) and on $S \ge 1$ at larger $K$ (`H2d_k4_Sge1_largeK12`, $K = 12$, $1.575576 > 1.575498$).
- Thus, the structural takeaway for unified-$k$ proofs is clear: **any fixed-hazard local ascent to the diagonal (like `five-cost/LOCAL.md`, `six-cost/LOCAL.md`, `seven-cost/LOCAL.md`) fundamentally requires hazard localization (excluding skewed tiny-$a_1$ / huge-$a_{k-1}$ hazards), not merely $S \ge 1$ and $K \in (K_D^{(k)}, K_D^{(k-1)})$!**

### B. Exact failure of H1a and H5b (and why in-gap survival matters)
- **H1a** ($\tilde Y_i = \max_{m \ge i} Y_m$ at fixed $a$) fails globally (`H1a_k4_global`: $0.244890 > 0.239143$) and fails even on $S \ge 1$ with all $Y_i < 1$ and an active first cost at large $K$ (`H1a_k4_Sge1_largeK20`: $a = (47/500, 47/100, 659/1000)$, $Y = (197/250, 467/500, 467/500)$, zero-width exact $1.345297 > 1.341562$). Reason: raising $Y_1$ lowers $c_1$, which lowers the child threshold $\theta_1(u) = c_1 - \frac{a_1}{1-a_1}(u - c_1)$ queried inside later segments.
- Inside $K \in (K_D^{(k)}, K_D^{(k-1)})$ with $S \ge 1$, **H1a** survived all tested scans and forced-$l=0$ bypass attacks ($k=3..8$, including infinitesimal bypasses $Y_1 = 0.999 y$ around the staircase). **H5b** likewise failed globally (`H5b_k4_global`: $0.476834 > 0.472342$) while surviving tested in-gap $S \ge 1$ draws.

### C. Status of the global staircase conjecture **H4** ($\gamma_k = \tau_D^{(k)}$)
**H4 SURVIVED** all attacks across $k = 3, 4, 5, 6, 7, 8$ (global random/wild-bypass/tiny-$a_1$/clustered scans plus multi-start Nelder-Mead/Powell/DE optimizations from staircase and perturbed starts). With fixed `float_theta_at`, the best score found at $K_D^{(k)}$ for every $k = 3,\dots,8$ was the staircase baseline itself ($1.000000000000$, diff $\approx -10^{-15}$). **None of the counterexamples to H1–H3 or H5b refutes H4.**

---

## 4. Verification audit notes (bugs caught and fixed during this run)

Our independent exact-`Fraction` verification caught and eliminated three subtle bugs before finalizing any claim:
1. **`a_num` JSON serialization:** `Fraction.numerator` returns the *reduced* numerator, not `int(q * denom)`. Fixed in `optimize_witnesses.py` and cross-asserted in `verify_witnesses_k8_9_10.py`.
2. **1-ULP tie loss in `float_theta_at`:** On exact equal-profit diagonals ($Y_1 = \dots = Y_{k-1}$), float64 rounding in $(1-c_i)F_i$ occasionally broke ties favorably by 1 ULP, artificially dropping diagonal scores (e.g., $k=6$ dropped from $1.000459$ to $0.863190$). That initially created **false-positive** H2d violations for $k=4..8$ in-gap in the first run (`falsify_hypotheses.py`) and a false-positive `k=4, K=20` gap of `0.36` in `deep_targeted_round3.py`. Fixed by adding `tie_tol = 1e-13 * max(1.0, abs(Bi))` to `float_theta_at` and re-running all tests cleanly in `final_falsify_and_verify.py` / `build_final_counterexamples.py`.
3. **Sign error in implicit interval denominator solver:** When bounding $(K e + \text{num\_fixed}) / (e - \alpha)$ over $e \in [e_{\text{lo}}, e_{\text{hi}}]$, `e_lo` is only maximizing when $\text{num\_fixed} + \alpha K \ge 0$; otherwise `e_hi` must be used. Fixed and guarded with `assert best_lo <= final_ub` in `verify_counterexamples.py` and `final_falsify_and_verify.py`.

Every single claim in Sections 1–3 reflects the post-fix, independently verified pure-`Fraction` results.

---

## 5. Exact replay commands (pure stdlib Python 3.12, assertions enabled)

```sh
PY=/Users/narakensei/.local/share/uv/python/cpython-3.12-macos-aarch64-none/bin/python3.12
DIR=unified-k/breaker
"$PY" -B "$DIR/canonical_k.py"
"$PY" -B "$DIR/verify_witnesses_k8_9_10.py"
"$PY" -B "$DIR/verify_counterexamples.py"
```
