# Wave 2 Adversarial Breaker Findings: Skewed Hazards, Single-Crossing of $J^{(k)}$, and Candidate A

**Scope.** All Wave 2 scripts, data, and verifiers live exclusively inside `unified-k/breaker/`. No tracked files outside this directory (and no Wave 1 files) were modified; no `git commit` / `git push` was run. Every claimed counterexample and every Candidate A evaluation for $k = 3,\dots,8$ is verified in **pure Python stdlib `fractions.Fraction` arithmetic** (zero floats in assertions, assertions enabled, never `-O`) via standalone verifiers:
- [verify_wave2_counterexamples.py](file:///Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/verify_wave2_counterexamples.py) (**11/11 PASS** on [wave2_counterexamples.json](file:///Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/wave2_counterexamples.json)),
- [verify_wave2_candidateA.py](file:///Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/verify_wave2_candidateA.py) (exact `Fraction` Candidate A audit for $k = 3,\dots,8$, saved to [wave2_candidateA.json](file:///Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/wave2_candidateA.json)).

*(Reference thresholds used throughout: $K_D^{(2)} \approx 6.729032$ [$\ge 6.7$ proved], $K_D^{(3)} \approx 5.650409$, $K_D^{(4)} \approx 5.169624$, $K_D^{(5)} \approx 4.905012$, $K_D^{(6)} \approx 4.739053$, $K_D^{(7)} \approx 4.625730$, $K_{\text{upper}}^{(8)} \approx 4.543615$.)*

---

## 1. Exact Refutation of Fixed-$a$ `H2d` / `H3c` at $k = 4$ Strictly Inside $(K_D^{(4)}, K_D^{(3)})$

Using the 1-ULP-fixed `float_theta_at` (`tie_tol = 1e-13 * max(1.0, abs(Bi))`), the skewed-$a_1 \ll a_2$ mechanism **does break fixed-$a$ `H2d` (and `H3c`, `H2a`, `H2b`, `H2c`) at $k = 4$ strictly inside $(K_D^{(4)}, K_D^{(3)})$** with $S(a, Y; K) > 1 > \sup_{\bar Y \in (0, 1/P_1)} S(a, (\bar Y,\bar Y,\bar Y); K)$, strictly ordered $Y_1 > Y_2 > Y_3 > 0$, strictly active first cost ($\theta_1(1) > d/K$), and exact $n_{\mathrm{raw}} \equiv n_K$.

### Flagship pure-`Fraction` certificates (`wave2_counterexamples.json`, verified 100% rational)

1. **`H2d_H3c_H2abc_Thm4_3_k4_EXACT_IN_GAP`** ($k = 4$, $K = 1127/200 = 5.635 \in (K_D^{(4)}, K_D^{(3)})$):
   - $a = (2349/100000,\; 24717/100000,\; 12957/100000)$ (tiny $a_1$, large $a_2$, smaller $a_3$),
   - $Y = (44271/50000,\; 87539/100000,\; 17507/20000) = (0.88542,\; 0.87539,\; 0.87535)$ (strictly ordered, active first cost),
   - Exact zero-width score: $S(a, Y; 1127/200) \approx 1.0001132767 > 1$ (with $n_{\mathrm{raw}} = n_K$ certified zero-width exact),
   - Individual diagonals: $S(Y_1) \le 0.999134$, $S(Y_3) \le 0.999878$, $S(\bar Y_{\mathrm{mp}}) \le 0.999890$,
   - **Exhaustive pure-`Fraction` branch-and-bound proof** (hybrid interval bound using `verify_counterexamples.exact_diag_ub_on_interval` plus an exact rational interval recursion on the 5-node diagonal tree $\mathcal{T}_4$ guarded by a simultaneous interval raw-monotonicity certificate, asserting `best_lo <= final_ub`):
     $$\sup_{\bar Y \in (0, 1)} S(a, \bar Y; 1127/200) \le 0.99999818 < 1, \qquad \sup_{\bar Y \in (0, 1/P_1)} S(a, \bar Y; 1127/200) \le 0.99999915 < 1.$$
   - **Simultaneously breaks Prover Theorem 4(3):** exact dual-number `Fraction` gradient gives $J^{(4)} \approx (+0.0392,\; -1.3720,\; +2.6075)$, failing `no_drop (1, 2)`!

2. **`H2d_H3c_H2abc_k4_K564_EXACT_IN_GAP`** ($k = 4$, $K = 141/25 = 5.64 \in (K_D^{(4)}, K_D^{(3)})$):
   - $a = (0.02425,\; 0.24977,\; 0.12704)$, $Y = (0.88561,\; 0.87468,\; 0.87460)$ (exact rationals in JSON),
   - Exact zero-width $S \approx 1.0001002207 > 1$, $S(Y_1) \le 0.998989$, $S(Y_3) \le 0.999857$, $S(\bar Y_{\mathrm{mp}}) \le 0.999872$,
   - Pure-`Fraction` branch-and-bound: $\sup_{\bar Y \in (0,1)} S \le 0.99999908 < 1$ (263 splits), $\sup_{\bar Y \in (0,1/P_1)} S \le 0.99999895 < 1$ (266 splits).

**Numerical note at $k = 4$ and $k = 5$ (NOT pure-`Fraction`):**
- At $k = 4$, float continuation pushed the `H2d` break down to **$K = 5.580$** (`S_o = 1.0000287 > 1 > S_d = 0.9999713`, ~85% of the gap above $K_D^{(4)}$); at $K \le 5.560$ in that search, `H2d` survived (`min_margin = -1.23e-5`).
- At $k = 5$, fixed-$a$ `H2d` **survived** all targeted Wave 2 attacks inside $(K_D^{(5)}, K_D^{(4)})$, coming within `1.44e-5` at $K = 5.168$ (`S_o = 1.0001021, S_d = 1.0001165, a = [0.0693, 0.1416, 0.2453, 0.0558]`) and `3.48e-5` at $K = 5.168$ (`a = [0.00303, 0.10715, 0.17519, 0.1836]`).

---

## 2. Exact Refutation of Prover Theorem 4(3) (Single-Crossing of $J^{(k)}$) for ALL $k = 3, 4, 5, 6, 7$ Strictly Inside $(K_D^{(k)}, K_D^{(k-1)})$

**Universal pinch-pair mechanism:** Near ANY adjacent pair $(r, r+1)$ straddling the zero-crossing of $J^{(k)}$ (e.g., $(1, 2)$ for $k = 3, 4, 5$ or $(2, 3)$ for $k = 4, 5, 6, 7$), pinching hazard $a_r$ small while bumping $a_{r+1}$ slightly upward forces $J_r^{(k)} > 0 > J_{r+1}^{(k)}$ on active ordered sellers $\{S \ge 1, n_{\mathrm{raw}} \equiv n_K\}$ strictly inside $(K_D^{(k)}, K_D^{(k-1)})$. All three clauses of Theorem 4(3) are refuted:
- Clause (a) $J_{k-1}^{(k)} > 0$: refuted at $k = 3, 4$.
- Clause (b) no $i_1 < i_2$ with $J_{i_1}^{(k)} > 0 \ge J_{i_2}^{(k)}$: refuted at **$k = 3, 4, 5, 6, 7$**.
- Clause (c) ($\sum W_i J_i^{(k)} \ge 0$ and some $J_r^{(k)} \le 0$ for $r \ge 2 \implies J_1^{(k)} < 0$): refuted at $k = 4, 5$.

### Pure-`Fraction` certified counterexamples (`verify_wave2_counterexamples.py`, all $S_{\mathrm{zw}} > 1$ exact zero-width, $n_{\mathrm{raw}} \equiv n_K$ exact, active first cost)

| Witness key | $k$ | $K$ (inside $(K_D^{(k)}, K_D^{(k-1)})$) | Exact $S_{\mathrm{zw}}$ | $J^{(k)}$ (exact; dual-checked $k\le 5$) | $\sum W_i J_i$ | Theorem 4(3) clauses failed |
| :--- | ---: | :--- | ---: | :--- | ---: | :--- |
| `Thm4_3_k3_lowK_EXACT_IN_GAP` | 3 | `289/50` ($5.78$) | `1.0000011099` | `[-8.5226, -0.0709]` | `-0.9312` | `last` ($J_2 < 0$) |
| `Thm4_3_k3_drop_12_EXACT_IN_GAP` | 3 | `657/100` ($6.57$) | `1.0136533652` | `[+8.4258, -0.5677]` | `-0.0285` | `last`, `no_drop (1,2)` |
| `Thm4_3_k4_drop_23_last_neg_EXACT_IN_GAP` | 4 | `279/50` ($5.58$) | `1.0004087552` | `[-25.8307, +0.3905, -0.1133]` | `-1.2845` | `last`, `no_drop (2,3)` |
| `Thm4_3_k4_drop_12_and_sum_EXACT_IN_GAP` | 4 | `5613/1000` ($5.613$) | `1.0002972335` | `[+1.0736, -1.3026, +3.3959]` | **`+0.2735`** | `no_drop (1,2)`, **`sum`** |
| `H2d_H3c_H2abc_Thm4_3_k4_EXACT_IN_GAP` | 4 | `1127/200` ($5.635$) | `1.0001132767` | `[+0.0392, -1.3720, +2.6075]` | `-0.0003` | `no_drop (1,2)` (+ breaks `H2d`/`H3c`!) |
| `Thm4_3_k5_drop_12_and_sum_EXACT_IN_GAP` | 5 | `10339/2000` ($5.1695$) | `1.0000015735` | `[+0.4304, -0.4336, +3.5012, +3.3620]` | **`+0.7330`** | `no_drop (1,2)`, **`sum`** |
| `Thm4_3_k5_drop_23_EXACT_IN_GAP` | 5 | `646/125` ($5.168$) | `1.0002681737` | `[-19.3237, +0.2190, -0.2149, +3.8994]` | `-0.5971` | `no_drop (2,3)` |
| `Thm4_3_k6_drop_23_EXACT_IN_GAP` | 6 | `4901/1000` ($4.901$) | `1.0002650861` | `[-15.0707, +0.5997, -0.5978, +3.5555, +3.5416]` | `-0.1597` | `no_drop (2,3)` |
| `Thm4_3_k7_drop_23_EXACT_IN_GAP` | 7 | `592/125` ($4.736$) | `1.0002807112` | `[-14.9949, +0.3362, -0.3324, +3.3702, +3.9379, +3.8891]` | `+0.0764` | `no_drop (2,3)` |

*(Note: for `k = 5, 6, 7`, `dual_J` is verified for $k \le 5$ and `eq. (5)` matches `float` FD to $1.2 \times 10^{-9}$ for $k \le 6$. Note the repo's proved preliminary lower bound for $K_D^{(6)}$ is $4.734$ while the optimal staircase value is $K_D^{(6)} \approx 4.7390535$, so $4.736 < K_D^{(6)}$ strictly.)*

### Wave 1 $k = 3$ interior fixed-$a$ peak check (pure-`Fraction` exact!)
At `H2d_H3c_H2abc_k3_EXACT_IN_GAP` ($k = 3, K = 13/2, a = (3/100, 37/100)$):
- At $Y = (173/200, 41/50)$: $S_{\mathrm{zw}} = 1.001304086157164$, $J^{(3)} \approx (-0.575017,\; +0.355812)$, $\partial_s S \approx -0.06572$, $\partial_{R_1} S \approx +0.06959$.
- At the 10-digit rationalized interior peak $Y^* \approx (0.8652444266,\; 0.8257310425)$ ($R_1^* \approx 0.9543326915$): $S_{\mathrm{zw}} = 1.001536576339929$, exact dual-number **`J^(3)(Y*) = [+7.326e-9, -1.934e-9]`**, `dS/ds = +2.830e-10`, `dS/dR1 = -3.783e-10` — confirming Prover Theorem 2 eq. (7) ($J_1^{(3)} = J_2^{(3)} = 0$ at the interior peak)!
- On a $45 \times 45$ float grid over $Y_1 \in [0.84, 0.895], R_1 \in [0.88, 1]$ at $(a=(0.03, 0.37), K=6.5)$: **184/379** active points with $S \ge 1$ violate Theorem 4(3) ($J_2^{(3)} \le 0$).

### Critical $K$-band map across $(K_D^{(k)}, K_D^{(k-1)})$ (`[NUMERICAL EVIDENCE — NOT PROOF]`)

| $k$ | $(K_D^{(k)},\; K_D^{(k-1)})$ | Gap | Approx. `Thm 4(3)` onset $K$ (frac of gap) | Approx. `H2d` onset $K$ (frac of gap) | Safe at $K_D^{(k)}$ ($S \ge 0.999$) | `nonraw` / non-mono observed? |
| ---: | :--- | ---: | :--- | :--- | :--- | :--- |
| 3 | $(5.6504,\; 6.7290)$ | $1.0786$ | $\approx 5.77$ ($\sim 11\%$) | $\approx 5.87$ ($\sim 20\%$) | `0/11` (loc `0`) | `0` |
| 4 | $(5.1696,\; 5.6504)$ | $0.4808$ | $\approx 5.39$ ($\sim 46\%$) | $\approx 5.57$ ($\sim 83\%$) | `0/7` (loc `0`) | `0` |
| 5 | $(4.9050,\; 5.1696)$ | $0.2646$ | $\approx 5.11$ ($\sim 77\%$) | none found (closest `-1.44e-5` at `5.168`) | `0/21` | `0` |
| 6 | $(4.7391,\; 4.9050)$ | $0.1660$ | $\approx 4.86$ ($\sim 73\%$) | none found (closest `-3.89e-4` at `4.839`) | `0/12` | `0` |
| 7 | $(4.6257,\; 4.7391)$ | $0.1133$ | $\approx 4.715$ ($\sim 79\%$) | untested at $K=4.736$ | `0/9` | `0` |

*(Implication: both `H2d`/`H3c` AND unrestricted Theorem 4(3) fail strictly inside $(K_D^{(k)}, K_D^{(k-1)})$ on $\{S \ge 1, n_{\mathrm{raw}} \equiv n_K\}$ for $k = 3..7$ via pinched-hazard pairs, though every tested failure sits well above $K_D^{(k)}$ — at least $11\%$ of the gap for $k=3$ and $46\%$–$79\%$ for $k=4..7$. Thus any general-$k$ proof via Theorem 4(3) **must** localize hazards away from pinched pairs, not merely assume $S \ge 1$, $K \in (K_D^{(k)}, K_D^{(k-1)})$, and raw monotonicity.)*

---

## 3. Status of Global Conjecture `H4` ($\gamma_k = \tau_D^{(k)}$)

**`H4` SURVIVED** every skewed-$a_1$ (down to $10^{-5}$), off-diagonal, and unrestricted bypass optimization across $k = 3,\dots,8$ at $K = K_{\text{upper}}^{(k)}$ (float $K_D^{(3)}$ for $k=3$). Best scores found (all `< 1`, baseline `= 1.000000000000`):
- $k=3$: `0.999999821732`, $k=4$: `0.999999404804`, $k=5$: `0.999996273276`, $k=6$: `0.999709571705`, $k=7$: `0.971391487775`, $k=8$: `0.946133848546`.

**Crucial distinction:** None of the exact counterexamples to `H2d`, `H3c`, or Theorem 4(3) refutes `H4`.

---

## 4. Exact Pure-`Fraction` Evaluation of Prover's Candidate A (Motion 3 eq. (15) & eq. (11))

[verify_wave2_candidateA.py](file:///Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/verify_wave2_candidateA.py) evaluates $J_j^{(k)}$, $E(c_j)^2 J_j^{(k)}$, $E(U_j)^2 J_j^{(k)}$, $\widehat J(c_j; \beta_j)$ (eq. (11)), and Motion 3 $K_P(c_j)$ vs. RHS (eq. (15)) in **exact stdlib `fractions.Fraction`** (with exact antiderivative evaluation of $K_P(c_j)$, independently verified against 24-node composite Gauss-Legendre quadrature to $\le 6.4 \times 10^{-16}$ for $k=3,4,5$, and exact `Fraction` dual-number verification of eq. (10) & eq. (15) signs!).

### Two exact boundary subtleties caught on the staircase
1. **Atom at $v = c_j$ in eq. (11):** On the staircase, the depth-1 buyer node $(j+1)$ sits **exactly at** $v = c_j$ with mass $w_{(j+1)} > 0$ for $1 \le j \le m - 1$ (no atom at $c_m$). Hence, using the row-$j$ right derivative $P'(c_{j-1}+)$:
   - $\widehat J(c_j-; \beta_j) = \lambda J_j^{(k)}$ identically (closed $v \ge c_j$, relevant to Motion 2 and $\partial_{Y_j} S$),
   - $\widehat J(c_j+; \beta_j) = \lambda J_j^{(k)} - w_{(j+1)} \tau$ (open $v > c_j$, relevant to Motion 1).
   Both identities pass identically in exact `Fraction` across all $j$ and all $k = 3..8$.
2. **Kink of $P$ at $t_j(1) = U_j = c_{j-1}$ in eq. (15) Term 3:** All deeper tree nodes are $C^\infty$-smooth (`unsmooth_deeper = []` for all $k=3..8$), while every depth-1 node $(2),\dots,(m)$ sits at a cost kink $c_{j-1}$ where $P'(c_{j-1}+) - P'(c_{j-1}-) = \lambda f_{j-1} K / E(c_{j-1}) > 0$.
   - `RHS_l` (using $P'(c_{j-1}-)$) is the literal $t \downarrow 0$ limit at exact $B_{j-1} = B_j$ (since $\widetilde t_j(1) < c_{j-1}$).
   - `RHS_r` (using $P'(c_{j-1}+)$) is the $\lim_{B_{j-1} \downarrow B_j} \lim_{t \downarrow 0}$ limit for a strict drop $B_{j-1} > B_j$ (since $\widetilde t_j(1) > c_{j-1}$ for $t \ll (B_{j-1}-B_j)/B_{j-1}$).
   Both signs were verified against exact `Fraction` dual-number differentiation of eq. (10).

### Exact `Fraction` results for $k = 3..8$ (`canon == raw` exact, `S_raw == 1` exact, `E(c_j)^2 J_j` and `E(U_j)^2 J_j` strictly increasing on all tested staircases!)

| Seller | $j$ | $K_P(c_j)$ (LHS) | `RHS_r` ($c_{j-1}+$) | `LHS < RHS_r`? | $\|\text{RHS}_r/\text{LHS}\|$ | `RHS_l` ($c_{j-1}-$) | `LHS < RHS_l`? | $\|\text{RHS}_l/\text{LHS}\|$ |
| :--- | ---: | ---: | ---: | :---: | ---: | ---: | :---: | ---: |
| $k=3$ repo explicit (`K=38653/6825`) | 2 | `-0.140524` | `-0.141976` | **False** | **1.010** | `-0.079407` | True | 0.565 |
| $k=3$ near-opt (`K≈5.6504`) | 2 | `-0.158118` | `-0.125882` | True | 0.796 | `-0.066903` | True | 0.423 |
| $k=4$ repo exact | 2 | `-0.193079` | `-0.120711` | True | 0.625 | `-0.086130` | True | 0.446 |
| $k=4$ repo exact | 3 | `-0.122227` | `-0.078579` | True | 0.643 | `-0.047332` | True | 0.387 |
| $k=5$ repo exact | 2 | `-0.218834` | `-0.124867` | True | 0.571 | `-0.102095` | True | 0.467 |
| $k=5$ repo exact | 3 | `-0.159218` | `-0.075433` | True | 0.474 | `-0.054065` | True | 0.340 |
| $k=5$ repo exact | 4 | `-0.098655` | `-0.054259` | True | 0.550 | `-0.035300` | True | 0.358 |
| $k=6$ repo exact | 2 | `-0.233622` | `-0.129452` | True | 0.554 | `-0.113410` | True | 0.485 |
| $k=6$ repo exact | 3 | `-0.187539` | `-0.076647` | True | 0.409 | `-0.061070` | True | 0.326 |
| $k=6$ repo exact | 4 | `-0.134994` | `-0.052855` | True | 0.392 | `-0.038784` | True | 0.287 |
| $k=6$ repo exact | 5 | `-0.082309` | `-0.040240` | True | 0.489 | `-0.027626` | True | 0.336 |
| $k=7$ repo exact | 2 | `-0.240611` | `-0.132540` | True | 0.551 | `-0.120681` | True | 0.502 |
| $k=7$ repo exact | 3..5 | `-0.2071.. -0.1169` | `-0.0792.. -0.0397` | True | `0.327–0.382` | `-0.0674.. -0.0299` | True | `0.256–0.325` |
| $k=7$ repo exact | 6 | `-0.070422` | `-0.031400` | True | 0.446 | `-0.022444` | True | 0.319 |
| $k=8$ Wave 1 exact | 2 | `-0.242503` | `-0.133986` | True | **0.553** | `-0.124888` | True | **0.515** |
| $k=8$ Wave 1 exact | 3..6 | `-0.2200.. -0.1030` | `-0.0818.. -0.0313` | True | `0.278–0.372` | `-0.0725.. -0.0241` | True | `0.223–0.330` |
| $k=8$ Wave 1 exact | 7 | `-0.061437` | `-0.025435` | True | 0.414 | `-0.018765` | True | 0.305 |

**Key quantitative warning for Candidate A:**
- At all optimal/near-optimal staircases $k = 3,\dots,8$, `LHS < RHS_r < 0` and `LHS < RHS_l < 0` **do hold** at every $j = 2,\dots,k-1$, contradicting a tiny drop via Motion 3 eq. (15) (though at the slightly suboptimal $k=3$ repo explicit witness `a=(1/6,1/4), x=7/8`, `LHS > RHS_r` fails by `1.0%`!).
- **However, the discrete correction at $j = 2$ does NOT shrink rapidly for $k \le 10$!** Even though $a_2 \sim 1/k$, $P'(c_1+)$ grows almost linearly with $k$ (`1.07` at $k=3$ to `2.91` at $k=8$, `3.68` at $k=10$ float), so $|\text{RHS}_r/\text{LHS}|$ at $j = 2$ plateaus around **$55\%$** (`0.554` at $k=6$, `0.551` at $k=7$, `0.553` at $k=8$, and float `0.556` at $k=9$, `0.560` at $k=10$), while $|\text{RHS}_l/\text{LHS}|$ actually *rises* from `0.423` ($k=3$) to `0.515` ($k=8$). (Over $98\%$ of `RHS_r` at $j=2$ comes from the root buyer $v=1$ alone in `term2` and `term3`.) Thus any uniform-$k_1$ crossover using eq. (15) will need tight non-asymptotic bounds at the bottom cost $j = 2$ rather than crude $\max \beta_i \cdot \|P'\|_\infty$ estimates!

*(Exact $J^{(k)}$, $E(c_j)^2 J_j^{(k)}$, $E(U_j)^2 J_j^{(k)}$ vectors for all $k=3..8$ are stored in [wave2_candidateA.json](file:///Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/breaker/wave2_candidateA.json). Note `J_5 < J_4` at $k=6$, `J_6 < J_5` at $k=7$, and `J_7 < J_6` at $k=8$, while $E(c_j)^2 J_j$ and $E(U_j)^2 J_j$ are strictly increasing on every staircase $k=3..8$.)*

---

## 5. Exact Replay Commands (pure stdlib Python 3.12, assertions enabled)

```sh
PY=/Users/narakensei/.local/share/uv/python/cpython-3.12-macos-aarch64-none/bin/python3.12
DIR=unified-k/breaker
"$PY" -B "$DIR/verify_wave2_counterexamples.py"
"$PY" -B "$DIR/verify_wave2_candidateA.py"
```
