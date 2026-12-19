# Negative Results & Refuted Hypotheses (`unified-k/`)

All counterexamples below are verified in **pure Python 3.12 stdlib `fractions.Fraction` arithmetic** (zero floats, assertions enabled) by the standalone auditor [verify_unified.py](verify_unified.py) and/or the breaker checkers ([verify_counterexamples.py](breaker/verify_counterexamples.py), [verify_wave2_counterexamples.py](breaker/verify_wave2_counterexamples.py)).

> **Crucial separation from H4 ($\gamma_k = \tau_D^{(k)}$).** Every negative result below refutes a *specific proof lemma or projection strategy*, **NOT** the global staircase conjecture **H4**. Across all Wave 1 and Wave 2 scans and multi-start adversarial optimizations ($k = 3,\dots,8$, including skewed $a_1$ down to $10^{-5}$, bypasses, and off-diagonal perturbations), **H4 survived with zero violations** (max score at $K_D^{(k)}$ equaled the staircase baseline $1.000000000000$; numerical evidence only, not a proof).

> **Sign convention.** $K = \gamma/(1-\gamma)$, $\lambda = 1/(1+K)$, so $\gamma = K/(1+K)$ increases with $K$ and $n_K(v)$ is nondecreasing in $K$. Violations $S(a, Y; K) > 1$ occur at $K > K_D^{(k)}$; the inductive band where the $(k-1)$-cost low-prefix test $N_K(c_{k-1}) \le 1$ still holds is $K \in (K_D^{(k)}, K_D^{(k-1)})$. Note: exact bisection gives $K_D^{(2)} \in [6.729031537980930, 6.729031537980931]$ (correcting a $+1.65\times 10^{-8}$ display typo in earlier Breaker notes).

---

## 1. Summary Table of Refuted Hypotheses

| Hypothesis / Strategy | Status | Strongest Exact `Fraction` Witness | Parameters / Regime | Exact Result (`zw` = zero width) |
| :--- | :--- | :--- | :--- | :--- |
| **H2d / H3c** (and **H2a/b/c**): fixed-$a$ diagonal domination / continuous ascent reaching $R=1$ | **REFUTED** in-gap ($k=3$ **and** $k=4$), globally, and at large $K$ | `H2d_H3c_H2abc_k3_EXACT_IN_GAP` | $k=3$, $K = 13/2 \in (K_D^{(3)}, K_D^{(2)})$, $a=(3/100, 37/100)$, $Y=(173/200, 41/50)$ | $S_{\mathrm{orig}} \approx 1.001304 > 1 > 0.999953 \ge \sup_{\bar Y \in (0, 1/P_1)} S_{\mathrm{diag}}$ (`zw`; $N_{13/2}(c_2) \le 0.799 < 1$); interior critical point $J_1^{(3)}=J_2^{(3)}=0$ proved analytically on $\mathcal{C}_0$ |
| **H2d / H3c** (and **H2a/b/c**) at **$k=4$** in-gap | **REFUTED** in-gap ($k=4$) | `H2d_H3c_H2abc_Thm4_3_k4_EXACT_IN_GAP` (+ `k4_K564`) | $k=4$, $K = 1127/200 \in (K_D^{(4)}, K_D^{(3)})$, $a=(2349, 24717, 12957)/10^5$, $Y=(44271/50000, 87539/100000, 17507/20000)$ | $S_{\mathrm{orig}} \approx 1.000113 > 1 > 0.99999915 \ge \sup_{\bar Y \in (0, 1/P_1)} S_{\mathrm{diag}}$ (`zw`, explicit `y_eps = 1/1000` tail bound verified!) |
| **Prover Thm. 4(3)** (single-crossing of $J^{(k)}$ with $J_{k-1}^{(k)} > 0$) | **REFUTED** in-gap for **all $k=3,4,5,6,7$** | `wave2_counterexamples.json` (11/11 PASS) | Skewed pinch-pair $(a_r \ll a_{r+1})$ inside $(K_D^{(k)}, K_D^{(k-1)})$ (note: $k=7$ uses $K = 592/125 = 4.736 \in (4.734, K_D^{(6)})$) | $k=3$: `[+8.43, -0.57]`; $k=4$: `[+1.07, -1.30, +3.40]`; $k=5$: `[+0.43, -0.43, +3.50, +3.36]`; $k=6$: `[-15.07, +0.60, -0.60, +3.56, +3.54]`; $k=7$: `[-14.99, +0.34, -0.33, +3.37, +3.94, +3.89]` |
| **H3a** (mean-preserving two-node squeeze $a_{j-1}\dot Y_{j-1}+a_j\dot Y_j=0$) | **REFUTED** in-gap at staircase $a_D^{(7)}$ | `H3a_k7_j5_Sge1` | $k=7$, $K = 23157/5000 \in (K_D^{(7)}, K_D^{(6)})$, pair $(5, 6)$ | $S_{\mathrm{orig}} \approx 1.000505 > 1.000495 = S_{\mathrm{proj}}$ (exact same $M$, `zw`) |
| **H3b-dn** (lower $Y_{j-1}$ alone) | **REFUTED** in-gap ($k=5,6,7$) | `H3b_dn_k7_j5_Sge1` (also `k5_j3`, `k6_j4`) | $k=7$, staircase $a_D^{(7)}$, in-gap | $S_{\mathrm{orig}} \approx 1.000144 > 0.999906 = S_{\mathrm{proj}} < 1$ (`zw`) |
| **H3b-up** / $\partial S/\partial R_1 > 0$ | **REFUTED** in-gap ($k=3$) | `H3b_up_and_neg_dR1_k3_Sge1` | $k=3$, $K=13/2$, $Y_2: 83/100 \to 169/200$ | $S_{\mathrm{orig}} \approx 1.001397 > 0.998498 = S_{\mathrm{proj}} < 1$ (`zw`) |
| **H1a / H1b** (fixed-hazard bypass projection $\tilde Y_i = \max_{m \ge i} Y_m$) | **REFUTED** globally & on $S > 1$ at large $K$ | `H1a_k4_global`, `H1b_k4_global`, `H1a_k4_Sge1_largeK20`, Thm. 1.2 | $k=4$, $K=20$ (with all $Y_i < 1$, active $c_1$); $K=517/100$ (inactive $c_1, c_2$) | $K=20$: $1.345297 > 1.341562$ (`zw`); $K=517/100$: $\ge 0.425495 > 0.419835 \ge S_{\mathrm{proj}}$ |
| **H5b** (cost-fixed CDF projection) | **REFUTED** globally | `H5b_k4_global` | $k=4$, $K=267/50$ | $S_{\mathrm{orig}} \ge 0.476834 > 0.472342 \ge S_{\mathrm{proj}}$ |
| **Naive inactive-$c_1$ collapse / deletion** under $\tau < \gamma_{k-1}$ | **REFUTED** | [PREFIX_REDUCTION.md](prover/PREFIX_REDUCTION.md) Thm. 6 | $k=3$, $K=67/10$, $c=(0, 2/25, 43/100)$, $f=(595, 80, 325)/1000$ | $S_{\mathrm{orig}} \ge 1.002735 > 1 > 0.994616$ (collapse), $0.950521$ (delete/renorm) |
| **Universal diagonal raw monotonicity** $n_{\mathrm{raw}}' \ge 0$ on $K s \ge d$ | **REFUTED** at large $K$ | [DIAGONAL_TELESCOPING.md](prover/DIAGONAL_TELESCOPING.md) §3 | $k=4$, $a=(4/5, 4/5, 1/10)$, $s=7/20$, $K = B_4/L_4 \approx 74.32$ | $K s - d \approx +0.3380 > 0$, yet $n_{\mathrm{raw}}'(c_2-) < 0$ |
| **$E(c_j)^2 J_j^{(k)}$ monotonicity** (numerical, NOT exact) | **REFUTED** numerically at $k=6$ | [PROJECTION_AND_VARIATION.md](prover/PROJECTION_AND_VARIATION.md) §2 | $60/2377$ active random samples in `six-cost/LOCAL.md` box | Fails when $J_1, J_2 < 0$ and $a_2 \gg a_1$ (while $E(U_j)^2 J_j^{(6)}$ had $0/2377$ failures, though $E(U_j)^2 J_j^{(5)}$ had $1/2955$) |

---

## 2. Mechanisms Behind the Failures

1. **Why fixed-$a$ diagonal projections (`H2a–d`, `H3c`) and single-crossing (`Thm. 4(3)`) fail inside $(K_D^{(k)}, K_D^{(k-1)})$:**
   - Raising $K$ near $K_D^{(k-1)}$ and skewing hazards (tiny $a_r$, larger $a_{r+1}$ — the **pinch-pair mechanism**) lets $Y_r > Y_{r+1}$ simultaneously reduce the seller mean $M$ (boosting $n_K$ everywhere) and keep the dominant higher-cost threshold $\theta_{r+1}(1)$ near optimal.
   - By exact adjoint calculus ([PROJECTION_AND_VARIATION.md](prover/PROJECTION_AND_VARIATION.md) Thm. 2 eq. (7)), any interior fixed-$a$ maximizer with $R_r^* < 1$ forces $\sum_{i=1}^{k-1} W_i J_i^{(k)} = \sum_{i=r+1}^{k-1} W_i J_i^{(k)} = 0$ (hence $J_1^{(3)} = J_2^{(3)} = 0$ at $k=3$), directly incompatible with single-crossing.
   - **Architectural consequence:** fixed-$a$ ascent proofs (`five-cost/LOCAL.md`, `six-cost/LOCAL.md`, `seven-cost/LOCAL.md`) **cannot** bypass hazard localization and $K$-tightening near $K_D^{(k)}$.
2. **Why fixed-$a$ bypass projection (`H1a`) fails:**
   - Lowering a bypassed cost $\tilde c_i < c_i$ reduces seller mean $M$ (helpful), **but also lowers the child threshold** $\tilde t_i(u) = t_i(u) - (c_i - \tilde c_i)/(1 - a_i)$ queried inside higher segments (harmful). When the bypassed cost is inactive at $H=1$ (or at large $K$ where the child shift dominates), $S$ strictly drops.
3. **Why naive inactive-cost deletion fails under $\tau < \gamma_{k-1}$:**
   - Even when $\theta_1(1) \le \ell_C$ (so cost $c_1$ contributes $0$ directly to $S$), $c_1$ still sits inside $(0, \theta_{k-1}(1))$ and generates **positive shading terms** inside later segments of $n_K$. Deleting or collapsing $c_1$ destroys those terms while changing $M$ and $F_i$.
4. **Why continuous level projection (`continuous/global/BRIDGE.md`) cannot preserve finite support:**
   - Solving $(\log \bar Y)' = -1/P$ backwards across any discrete constant-$P$ hole replaces a jump with an exponential density $\bar x(z) = \bar x(a) e^{-(z-a)/p_a}$, turning $|\operatorname{supp}| \le k$ into infinite support.
5. **Quantitative warning on Candidate A (uniform-$k_1$ crossover via Motion 3 eq. (15)):**
   - At $j = 2$, $P'(c_1+)$ grows nearly linearly with $k$ while $a_2 \sim 1/k$, so $|\mathrm{RHS}_r/\mathrm{LHS}|$ plateaus near **55%** (`0.554, 0.551, 0.553` exact for $k=6,7,8$; float `0.556, 0.560` for $k=9,10$) instead of decaying as $O(1/k)$. Thus a naive uniform-$k_1$ argument must handle this non-vanishing discrete correction term explicitly.

---

## 3. Hypotheses That Survived Testing (Numerical Evidence Only — NOT Proofs)

- **H4** (global staircase conjecture $\gamma_k = \tau_D^{(k)}$): survived all attacks across $k = 3,\dots,8$.
- **H1a / H1b / H5b** strictly inside $K \in (K_D^{(k)}, K_D^{(k-1)})$ with $S \ge 1$: survived tested scans ($k=3..8$ for H1a; $k=4,5$ for H5b).
- **H5a** (inactive first cost $n_K(\theta_1(1)) = 0$ with $S \ge 1$ inside $(K_D^{(k)}, K_D^{(k-1)})$): survived tested scans ($k=4..8$; approaches $1$ from below only as $K \uparrow K_D^{(k-1)}$ with $a_1 \to 0$).
- **Theorem 4(3) single-crossing at $K = K_D^{(k)}$** ($S \ge 0.999$): `0` failures and `0` non-monotone $n_{\mathrm{raw}}$ points across $k=3..7$ in Wave 2 scans.
- **Candidate A (`LHS < RHS_r < 0` and `LHS < RHS_l < 0` in Motion 3 eq. (15))**: holds at every $j = 2,\dots,k-1$ on `k3_near_opt` and all exact witnesses $k=4,\dots,8$ (verified in pure `Fraction`).
