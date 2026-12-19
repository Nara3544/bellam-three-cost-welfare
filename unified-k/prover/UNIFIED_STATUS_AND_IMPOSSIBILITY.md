# Unified Finite-$k$ Status, Impossibility of Unrestricted Fixed-Hazard Projections, and Explicit Upper Bounds ($k = 8, 9, 10$)

**Scope and provenance.** This Wave 2 synthesis consolidates the exact algebraic framework of [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md), [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md), and [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) with the independently replayed pure-stdlib `fractions.Fraction` certificates of [FINDINGS.md](../breaker/FINDINGS.md), [counterexamples.json](../breaker/counterexamples.json), and [witnesses_k8_9_10.json](../breaker/witnesses_k8_9_10.json), plus the standalone exact verification script [verify_synthesis.py](verify_synthesis.py). Every claim is explicitly tagged as `[PROVED]` (distinguishing computer-free from computer-assisted pure-`Fraction` proof), `[CONDITIONAL]`, `[PARTIAL REDUCTION]`, `[OBSTRUCTION / COUNTEREXAMPLE]`, `[NUMERICAL EVIDENCE — NOT PROOF]`, or `[OPEN]`. No floating-point computation enters any proof assertion.

**Model and conventions (shared across all theorems).**
- Independent seller cost $C \ge 0$ and buyer value $V \ge 0$ with $\mathbb{E}[V] < \infty$, $|\operatorname{supp}(C)| \le k$ ($k \ge 2$), and $W^* := \mathbb{E}[\max(C, V)] > 0$.
- Given deterministic reserve $R \ge 0$ and value $v \ge 0$, the buyer either opts out (profit $0$, acceptance $0$) or bids $p \ge R$ maximizing $(v - p) F(p)$ where $F(p) = \Pr(C \le p)$ (seller accepts $C \le p$).
- **Adverse-welfare tie rule:** among profit-maximizing actions, the buyer picks the one with smallest acceptance probability (opting out whenever maximum profit is $0$, including at $R = v$). Let $\gamma_k := \inf_{|\operatorname{supp}(C)| \le k,\, V} \sup_{R \ge 0} W_R / W^*$, and for any well-defined profit-maximizing tie rule $\tau_{\mathrm{rule}}$ let $\gamma_k^{\tau_{\mathrm{rule}}}$ be the corresponding infimum.
- For a normalized $k$-cost seller $0 = c_0 < c_1 < \cdots < c_m < 1$ ($m := k - 1$) with masses $f_i > 0$ summing to $1$, CDF $F_i = \sum_{l=0}^i f_l$, mean $M = \sum_{i=1}^m f_i c_i$, hazards $a_i := f_i / F_i \in (0, 1)$, $P_0 := 1$, $P_i := \prod_{j=1}^i (1 - a_j)$, $q := P_m = f_0$, and rescaled profits $Y_i := (1 - c_i) / P_i > 0$ ($Y_0 := 1$): we have $c_i = 1 - P_i Y_i$, $F_i = q / P_i$, $f_i = q a_i / P_i$, $(1 - c_i) F_i = q Y_i$, $M = q d$ with $d := \frac{1}{q} - 1 - \sum_{i=1}^m a_i Y_i$, and $E(v) := \sum_{i=0}^m f_i (v - c_i)^+$.
- Target welfare ratio $\tau \in (0, 1)$, loss $\lambda := 1 - \tau = 1/(1 + K)$, odds $K := \tau/(1 - \tau) \in (0, \infty)$ (strictly increasing in $\tau$).
- Normalized canonical envelope $n_K := N_K / \lambda$ (with $n_K(t) := 0$ for $t \le 0$), activation threshold $\ell_C := M / (f_0 K)$, high-buyer score $S(a, Y; K) := \sum_{i=1}^m f_i(1 - c_i) n_K(\theta_i(1)) = q \sum_{i=1}^m a_i Y_i n_K(\theta_i(1))$, and diagonal benchmark $K_D^{(k)} := \inf_{(a, s) \in (0, 1)^k} B_k(a, s) / L_k(a, s)$, $\tau_D^{(k)} := K_D^{(k)} / (1 + K_D^{(k)})$ (all defined in [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) §0 and [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) §§0–1).

---

## 1. Theorem 1 — Impossibility of Unrestricted Fixed-Hazard Dual Projections

### Theorem 1 (`[PROVED]`, computer-assisted via pure-`Fraction` certificates)

Take $k = 3$ ($m = 2$) and target odds $K = 13/2$ (i.e., $\tau = 13/15$, $\lambda = 2/15$). Then:

1. **(Strictly inside the inductive gap):** $K_D^{(3)} < 57/10 < 13/2 < 67/10 < K_D^{(2)}$, so $K \in (K_D^{(3)}, K_D^{(2)})$ strictly (equivalently $\tau \in (\tau_D^{(3)}, \gamma_2)$ strictly, since $\gamma_2 = \tau_D^{(2)}$).
2. **(Strictly ordered, strictly active, low-test-satisfying violating seller):** Set
   $$
   a := \Big(\frac{3}{100},\; \frac{37}{100}\Big), \qquad
   Y := \Big(\frac{173}{200},\; \frac{41}{50}\Big) = (0.865,\; 0.820).
   $$
   This defines a genuine $3$-cost seller with
   $$
   c = \Big(0,\; \frac{3219}{20000},\; \frac{249449}{500000}\Big), \qquad
   f = \Big(\frac{6111}{10000},\; \frac{189}{10000},\; \frac{37}{100}\Big),
   $$
   $P_1 = 97/100$, $q = P_2 = 6111/10000$, $A = a_1 + a_2 = 2/5$, $M = 37526843/200000000$, $d = 37526843/122220000$, and $\ell_C = 37526843/794430000 \approx 0.047237444$, satisfying:
   - *(Strict high-profit ordering, no bypass):* $1 > Y_1 > Y_2 > 0$, with $R_1 := Y_2 / Y_1 = 164/173 \in (0, 1)$, and hence $0 = c_0 < c_1 < c_2 < 1$ and $q = (1 - c_0) F_0 > q Y_1 = (1 - c_1) F_1 > q Y_2 = (1 - c_2) F_2$.
   - *(Strict activation of all positive costs at $H = 1$):* $\theta_1(1) = s = 1 - Y_1 = 27/200 = 0.135$, $\theta_2(1) = U_2 = 1 - P_1 Y_2 = 1023/5000 = 0.2046$, obeying $0 < \ell_C < \theta_1(1) < c_1 < \theta_2(1) < c_2 < 1$, with first-cost contribution
     $$
     f_1(1 - c_1) n_{13/2}(\theta_1(1)) = \frac{12061768811}{180000000000} \approx 0.067009826728 > 0.
     $$
   - *(Low-prefix test strictly satisfied):* $N_{13/2}(c_2) < 1$ strictly (both via $\gamma_2 = \tau_D^{(2)} > 13/15$ and [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Theorem 3(2), **and** independently by direct exact rational bound $N_{13/2}(c_2) \le 0.798499718703 < 1$).
   - *(Strict high-test violation):*
     $$
     S(a, Y; 13/2) = \frac{1732236042970171}{1729980000000000} \approx 1.001304086157164 > 1.
     $$
3. **(Strict failure of every fixed-hazard diagonal point):** For **every** $\bar Y \in (0, 1/P_1) = (0, 100/97)$ (the entire domain yielding a $3$-cost seller $0 < c_1 < c_2 < 1$ with hazard vector $a$),
   $$
   S\big(a, (\bar Y, \bar Y);\, 13/2\big) < 1 < S(a, Y; 13/2).
   $$
   Specifically, the three canonical diagonal projections evaluate to:
   - **H2a** ($\bar Y = Y_1 = 173/200$): $S \approx 0.987373222996169 < 1$;
   - **H2b** ($\bar Y = Y_2 = 41/50$): $S \approx 0.997644195941349 < 1$;
   - **H2c** (mean-preserving $\bar Y_{\mathrm{mp}} = \frac{a_1 Y_1 + a_2 Y_2}{a_1 + a_2} = \frac{6587}{8000}$): $S \approx 0.998056863026236 < 1$;
   - **All $\bar Y \in (0, 1/P_1)$ (H2d):** $\sup_{\bar Y \in (0, 1/P_1)} S(a, (\bar Y, \bar Y); 13/2) \le 0.999952764688047 < 1$ (91 splits in [verify_counterexamples.py](../breaker/verify_counterexamples.py)); independently, the elementary closed-form $k = 3$ bound in [verify_synthesis.py](verify_synthesis.py) yields $\le 0.999995046914 < 1$ (60 splits).
   *(At the degenerate boundary $\bar Y = 1/P_1 = 100/97$, $c_1 = 0$ collapses to a $2$-cost seller $(0, a_2)$ with masses $(F_1, f_2) = (1 - a_2, a_2)$, where $(1 - c_2) F_2 = 1 - a_2 = (1 - 0) F_1$; under adverse ties $\theta_2(1) = 0$ and $S = 0 < 1$. Values $\bar Y > 1/P_1$ yield $c_1 < 0$.)*
4. **(Logical consequence — no fixed-hazard projection or ascent path):** Across the full inductive regime $K \in (K_D^{(k)}, K_D^{(k-1)})$, even when restricted to strictly ordered, strictly active $k$-cost sellers ($1 > Y_1 > \cdots > Y_{k-1} > 0$, $\theta_1(1) > \ell_C$, $N_K(c_{k-1}) < 1$, $S(a, Y; K) > 1$):
   - **No** fixed-hazard dual map $(a, Y) \mapsto (a, (\bar Y, \dots, \bar Y))$ with $\bar Y \in (0, 1/P_1)$ preserves $S \ge 1$ (refuting **H2a, H2b, H2c, H2d**);
   - **No** continuous fixed-$a$ path $\gamma : [0, 1] \to \{(Y_1, \dots, Y_{k-1}) : 0 < c_1 < \cdots < c_{k-1} < 1\}$ starting at $Y$ and ending on the diagonal $\{Y_1 = \cdots = Y_{k-1}\}$ can maintain $S(a, \gamma(t); K) \ge 1$ for all $t \in [0, 1]$ (refuting **H3c** as an unrestricted fixed-$a$ principle).

*Proof.*
- **Part 1:** By [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Theorem 2 (re-checked in [verify_synthesis.py](verify_synthesis.py)): for $K_D^{(2)} = \min_{a \in (0,1)} \frac{1 + 2a^{3/2} + a^2}{a(1-a)}$, putting $u = \sqrt{a} \in (0,1)$ and $t = u - 4/7 > -4/7$ gives the exact polynomial identity
  $$
  10(1 + 2u^3 + u^4) - 67 u^2(1 - u^2) = (u + 1)\Big[t^2(77t + 75) + \frac{2}{7} t + \frac{2}{49}\Big] > 0,
  $$
  since $77t + 75 > 31$ and $(2/7)^2 - 4 \cdot 31 \cdot (2/49) = -244/49 < 0$; hence $K_D^{(2)} > 67/10$. For $k = 3$, the diagonal witness $(a_1, a_2, s) = (1/6, 1/5, 1/10)$ gives $K_D^{(3)} \le 3129/550 \approx 5.689091 < 57/10$. Therefore $K_D^{(3)} < 57/10 < 13/2 < 67/10 < K_D^{(2)}$ (and $\gamma_2 = \tau_D^{(2)} > 67/77 > 13/15 = \tau$).
- **Part 2:** All identities for $c, f, M, d, \ell_C, R_1, \theta_1(1), \theta_2(1)$ are checked directly in `Fraction` arithmetic in [verify_synthesis.py](verify_synthesis.py). Since $K s > d$ and $k = 3, i = 2$ obeys the raw monotonicity condition (13) of [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) at $v = U_2$ ($d - K D(U_2) a_1^2 (Y_1 - Y_2)/s \ge 0$, where $D(U_2) = 1 - Y_2 + a_1 Y_1$), Theorem 3 and Theorem 2 of [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) give $n_{13/2} = n_{\mathrm{raw}}$ on $[s, U_2]$. Specifically, with $v_{21} := c_1 - \frac{a_1}{1-a_1}(U_2 - c_1) \in (s, c_1)$, we have $n_{13/2}(s) = K - d/s$, $n_{13/2}(v_{21}) = K - d/v_{21}$, and $n_{13/2}(U_2) = K + [f_1(U_2 - c_1) n_{13/2}(v_{21}) - M]/E(U_2)$, yielding the exact rational values $\text{term}_1 = 12061768811/180000000000$, $\text{term}_2 = 10775402552851/11533200000000$, and $S(a, Y; 13/2) = 1732236042970171/1729980000000000 > 1$. (Cross-checked independently with zero width by `ExactCanonicalEnv` in [verify_counterexamples.py](../breaker/verify_counterexamples.py).)

  For $N_{13/2}(c_2) < 1$: first, if $N_{13/2}(c_2) \ge 1$ held, conditioning away $c_2$ would yield a $2$-cost seller violating $\gamma_2 > 13/15$ (equivalently, the contrapositive of [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Theorem 3(2) applies to *every* $3$-cost seller at any $\tau < \gamma_2$, since its Step 2 only uses $N_K(c_2) \le N_2(c_2) \le 1$ from $\gamma_2 > \tau$). Second, [verify_synthesis.py](verify_synthesis.py) proves directly in `Fraction` that $n_{13/2}(c_2) < 15/2$ by partitioning $[c_1, c_2]$ into $64$ equal rational subintervals $[L, R]$ and bounding $\psi_{13/2}(u) \le K + \frac{f_1(R - c_1) \max(0, K - d/t_{\mathrm{hi}}(L)) - M}{E_{\mathrm{use}}}$, where $t_{\mathrm{hi}}(L) = c_1 - \frac{a_1}{1-a_1}(L - c_1)$ (strictly decreasing in $u$) and $E_{\mathrm{use}} = E(L)$ if the numerator is $\ge 0$ and $E(R)$ otherwise; this gives $n_{13/2}(c_2) \le 5.988747890272 < 7.5$, i.e. $N_{13/2}(c_2) \le 0.798499718703 < 1$.
- **Part 3 (completely elementary closed-form proof for $k = 3$):** For any $\bar Y \in (0, 1/P_1)$, the diagonal $3$-cost seller has $c_1 = 1 - P_1 \bar Y \in (0, 1)$, $c_2 = 1 - q \bar Y \in (c_1, 1)$, and $d(\bar Y) = \frac{1}{q} - 1 - A \bar Y > 0$. On $(0, c_1]$, $n_K(u) = (K - d(\bar Y)/u)^+$ identically. Under adverse ties at $H = 1$, $\theta_2(1) = c_1$, while $\theta_1(1) = 1 - \bar Y \in (0, c_1)$ for $\bar Y \in (0, 1)$ and $\theta_1(1) = 0$ for $\bar Y \in [1, 1/P_1)$ (since $q \bar Y \ge q$). Hence:
  $$
  S\big(a, (\bar Y, \bar Y);\, K\big) = q \bar Y \left[a_1 \mathbf{1}_{\{\bar Y < 1\}} \Big(K - \frac{d(\bar Y)}{1 - \bar Y}\Big)^+ + a_2 \Big(K - \frac{d(\bar Y)}{1 - P_1 \bar Y}\Big)^+\right].
  $$
  On any interval $[L, R] \subseteq (0, 1]$ (or $[L, R] \subseteq [1, 1/P_1]$), since $d(\bar Y) \ge d(R)$, $1 - \bar Y \le 1 - L$, $1 - P_1 \bar Y \le 1 - P_1 L$, and $\bar Y \le R$, the right-hand side is bounded above by replacing $\bar Y \mapsto R$, $d(\bar Y) \mapsto d(R)$, and denominators by their values at $L$ (setting a term to $0$ if its denominator is $\le 0$). Adaptive midpoint branch-and-bound in [verify_synthesis.py](verify_synthesis.py) starting from $\{(0, 1/2), (1/2, 1), (1, 1/P_1)\}$ certifies $S(a, (\bar Y, \bar Y); 13/2) \le 0.999995046914 < 1$ after $60$ splits. Independently, the general recursive `Fraction` branch-and-bound verifier [verify_counterexamples.py](../breaker/verify_counterexamples.py) (`exact_sup_diag_ub`, using $y_\varepsilon = 1/1000$ where $n_K(c_1) < K$ on $(0, y_\varepsilon]$ since both $\theta_1(1), \theta_2(1) \le c_1$) certifies $\le 0.999952764688047 < 1$ after $91$ splits (with $S(a, (\bar Y, \bar Y); 13/2) \ge 0.992390668571$ attained at a sampled diagonal point). Exact evaluations at $Y_1, Y_2, \bar Y_{\mathrm{mp}}$ give the three displayed values $< 1$.
- **Part 4:** Immediate from Parts 2 and 3, since any fixed-$a$ diagonal map sends $Y$ to some $(a, (\bar Y, \bar Y))$ with $\bar Y \in (0, 1/P_1)$ and $S < 1$, and any continuous fixed-$a$ path ending on the diagonal terminates at a point with $S < 1$. $\square$

*(Audit note on `exact_sup_diag_ub` for $k = 4$ in [verify_counterexamples.py](../breaker/verify_counterexamples.py): for both `H2d_k4_global_at_Kd` and `H2d_k4_Sge1_largeK12`, $y_\varepsilon = 1/1000$, and [verify_synthesis.py](verify_synthesis.py) explicitly verifies $a_1 y_\varepsilon K < d(y_\varepsilon)$, which implies the maximum shading $f_1(c_2 - c_1) K < f_1 P_1 y_\varepsilon K = q a_1 y_\varepsilon K < M$ on $[c_1, c_2]$ and hence $n_K(c_2) \le K$ on all of $(0, y_\varepsilon]$, validating `max_done_ub = (sum a) * K * y_eps`.)*

---

### Corollary 1.1 — Adjoint Critical-Point Obstruction to Single-Crossing (`[PROVED]`)

Fix $k \ge 3$, $a \in (0, 1)^{k-1}$, and $K > 0$. Work on the ordered active cone $\mathcal{C}_k = \{(s, R) \in (0, 1) \times (0, 1]^{k-2} : K s \ge d(a, Y)\}$ where $Y_1 = 1 - s$, $Y_{i+1} = R_i Y_i$, and $W_i = a_i Y_i > 0$.

1. **(General-$k$ obstruction):** Suppose $(s^*, R^*) \in \mathcal{C}_k$ is a local maximizer of $S(a, Y; K)$ in $\mathcal{C}_k$ such that (i) $K s^* > d(a, Y^*)$ strictly, (ii) $n_{\mathrm{raw}}$ is nondecreasing on $[s, U_{k-1}]$ in a neighborhood of $(s^*, R^*)$ (e.g., inequality (13) of [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) holds strictly at $(s^*, R^*)$), and (iii) $R_r^* < 1$ for some $r \in \{1, \dots, k - 2\}$. Then by [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) Theorem 2 eq. (7),
   $$
   \sum_{i=1}^{k-1} W_i J_i^{(k)}(a, Y^*; K) = 0, \qquad
   \sum_{i=r+1}^{k-1} W_i J_i^{(k)}(a, Y^*; K) = 0, \qquad
   \sum_{i=1}^{r} W_i J_i^{(k)}(a, Y^*; K) = 0.
   \tag{1}
   $$
   Whenever $S(a, Y^*; K) \ge 1$, equation (1) **directly contradicts** the single-crossing premise [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) Theorem 4(3).
2. **(Specialization to $k = 3$):** For $k = 3$ ($r = 1$ is unique, $W_1, W_2 > 0$), equation (1) forces
   $$
   J_1^{(3)}(a, Y^*; K) = J_2^{(3)}(a, Y^*; K) = 0 \qquad \text{identically},
   $$
   directly violating $J_{k-1}^{(k)} > 0$ in Theorem 4(3).
3. **(Unconditional realization in Theorem 1, computer-assisted pure-`Fraction`):** For $(k, K, a) = (3, 13/2, (3/100, 37/100))$, the global maximizer $(s^*, R_1^*)$ of $S(a, Y; 13/2)$ over the compact closed cone $C_0 := \{(Y_1, Y_2) : 1 \ge Y_1 \ge Y_2 \ge 0,\, K(1 - Y_1) \ge d\}$ **unconditionally exists**, satisfies $S(a, Y^*; 13/2) \ge 1.001304 > 1$, lies in the strict interior $1 > Y_1^* > Y_2^* > 0$ (i.e., $0 < R_1^* < 1$) with $K s^* > d$, satisfies strict raw monotonicity (13) everywhere on $C_0$, and therefore obeys $J_1^{(3)}(a, Y^*; 13/2) = J_2^{(3)}(a, Y^*; 13/2) = 0$ identically. *(At the Theorem 1 point $Y = (173/200, 41/50)$ itself, exact dual-number-checked evaluation in [verify_synthesis.py](verify_synthesis.py) gives $J_1^{(3)} \approx -0.575017$, $J_2^{(3)} \approx 0.355812$, $\partial_{R_1} S_{\mathrm{raw}} \approx 0.069591$, $\partial_s S_{\mathrm{raw}} \approx -0.065725$, and $\mathcal{D}_1^{(9/16)} S_{\mathrm{raw}} \approx 0.033991$; floating-point optimization in [counterexamples.json](../breaker/counterexamples.json) locates the peak near $Y^* \approx (0.865244, 0.825731)$, $R_1^* \approx 0.954333$, $S^* \approx 1.001537$.)*

*Proof.*
For (1), by (i)–(ii) and [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) Theorem 2(2), $S = S_{\mathrm{raw}}$ is smooth in a neighborhood of $(s^*, R^*)$ (including smoothly across any tied pair $R_j^* = 1$ with $j \ne r$, since the boundary weights $w_{(j+1, j)}$ vanish smoothly at ties). Because $s^* \in (0, 1)$ and $K s^* > d(a, Y^*)$ are strict, varying $s$ in $(s^* - \varepsilon, s^* + \varepsilon)$ preserves all $R_j^*$ and stays in $\mathcal{C}_k$, forcing $\partial_s S_{\mathrm{raw}} = 0$. Because $0 < R_r^* < 1$ is strict, varying $R_r$ in $(R_r^* - \varepsilon, R_r^* + \varepsilon)$ preserves $R_j^*$ for all $j \ne r$ (creating/breaking no ties) and stays in $\mathcal{C}_k$, forcing $\partial_{R_r} S_{\mathrm{raw}} = 0$. By [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) Theorem 2 eq. (7), these give the first two identities in (1); subtracting yields the third. Under Theorem 4(3) with $S \ge 1$ and $\sum_{i=1}^{k-1} W_i J_i^{(k)} = 0 \ge 0$: if $J_{r+1}^{(k)} > 0$, single-crossing gives $J_i^{(k)} > 0$ for all $i \ge r + 1$, contradicting $\sum_{i=r+1}^{k-1} W_i J_i^{(k)} = 0$; if $J_{r+1}^{(k)} \le 0$, single-crossing gives $J_i^{(k)} \le 0$ for all $i \le r$ and $J_1^{(k)} < 0$, contradicting $\sum_{i=1}^r W_i J_i^{(k)} = 0$.

For (2), take $k = 3$ and $r = 1$: $W_2 J_2^{(3)} = 0$ and $W_1 J_1^{(3)} = 0$ force $J_1^{(3)} = J_2^{(3)} = 0$ since $W_1, W_2 > 0$.

For (3), let $d_{\min} := \frac{1}{q} - 1 - A = 3889/6111 - 2/5 > 0.23639$. Everywhere on $C_0$, $d \ge d_{\min} > 0$, so $s = 1 - Y_1 \ge d_{\min} / K > 0$ (excluding $Y_1 = 1$), $c_1 = 1 - P_1 Y_1 \ge s > 0$, $U_2 = 1 - P_1 Y_2 \ge c_1 > 0$, and $S$ is continuous on the compact set $C_0$. Condition (13) at $i = 2, v = U_2$ satisfies
$$
K D(U_2) \frac{a_1^2(Y_1 - Y_2)}{s} \le \frac{K^2 (1 + a_1) a_1^2}{d_{\min}} < d_{\min} \le d,
$$
since $K^2(1 + a_1) a_1^2 = 156663/4000000 = 0.03916575 < 0.05588183 < d_{\min}^2$ (verified exactly in [verify_synthesis.py](verify_synthesis.py)). Hence $S = S_{\mathrm{raw}}$ is $C^\infty$ everywhere on $C_0$. Checking every boundary component of $C_0$ in pure `Fraction` arithmetic ([verify_synthesis.py](verify_synthesis.py)):
- Diagonal $Y_1 = Y_2$ ($R_1 = 1$): $S < 1$ by Theorem 1(3).
- Activation boundary $K s = d$: term $1$ vanishes and branch-and-bound on $[s_{\min}, s_{\max}]$ certifies $S \le 0.992957430377 < 1$ ($7$ splits).
- Boundary $Y_2 = 0$: term $2$ vanishes and $S = q a_1 Y_1 (K - d/(1 - Y_1))^+ < q a_1 K = 238329/2000000 < 1$.
- Small-$Y_1$ cap $Y_1 \le 1/2$: $a_1 K Y_1 \le a_1 K / 2 = 0.0975 < d_{\min} \le d$, so shading on $[c_1, U_2]$ is $< M$, giving $n_K(U_2) \le K$ and $S \le q(a_1 + a_2) K / 2 = 0.794430 < 1$.

Since $S(a, (173/200, 41/50); 13/2) > 1$ by Theorem 1(2), the global maximizer on $C_0$ must lie strictly in the interior $1 > Y_1^* > Y_2^* > 0$, $K s^* > d$, so part (2) applies. $\square$

### Corollary 1.2 — Architectural Consequence for Unified-$k$ Proofs (`[PROVED]`)

Any valid fixed-hazard local ascent proof reducing the ordered active cone to the diagonal (of the type executed by `five-cost/LOCAL.md`, `six-cost/LOCAL.md`, and `seven-cost/LOCAL.md`) **mathematically requires** an additional hypothesis beyond $K \in (K_D^{(k)}, K_D^{(k-1)})$, strict ordering $1 > Y_1 > \cdots > Y_{k-1} > 0$, strict activation $\theta_1(1) > \ell_C$, $N_K(c_{k-1}) < 1$, and $S(a, Y; K) \ge 1$. Specifically, it must either (a) localize hazards away from skewed $a_1 \ll a_{k-1}$ vectors and/or tighten $K$ close to $K_D^{(k)}$, or (b) abandon fixed-$a$ ascent in favor of hazard-varying or primal rigidity arguments (Candidate A / Candidate C in §3).

### Summary of exact `Fraction` projection and monotonicity counterexamples (distinct from **H4**)

Every row below is verified independently in pure `Fraction` arithmetic (zero floats, assertions enabled) via [verify_counterexamples.py](../breaker/verify_counterexamples.py) (16/16 PASS) or [verify_identities.py](verify_identities.py), and recorded in [counterexamples.json](../breaker/counterexamples.json). **None of these counterexamples refutes the global staircase conjecture H4 ($\gamma_k = \tau_D^{(k)}$).**

| Mechanism / Hypothesis | Exact Witness Key / Ref | $k$, $K$ | Regime | Exact `Fraction` Result (`zw` = zero width) |
|---|---|---|---|---|
| **H2a/H2b/H2c/H2d/H3c** (all fixed-$a$ diagonals) | `H2d_H3c_H2abc_k3_EXACT_IN_GAP` | $3$, $13/2$ | $S > 1$, strictly in $(K_D^{(3)}, K_D^{(2)})$, active, ordered | $S_{\mathrm{orig}} = 1.001304 > 1 > 0.999953 \ge \sup_{\bar Y \in (0, 1/P_1)} S_{\mathrm{diag}}$ (`zw`, 91 splits) |
| **H2d** (at $K$ just above $K_D^{(4)}$, $S < 1$) | `H2d_k4_global_at_Kd` | $4$, $517/100$ | Global ($S < 1$), in $(K_D^{(4)}, K_D^{(3)})$, ordered | $S_{\mathrm{orig}} = 0.212422 > 0.210972 \ge \sup_{\bar Y \in (0, 1)} S_{\mathrm{diag}}$ (`zw`, 5 splits) |
| **H2d** (large $K$, $S > 1$) | `H2d_k4_Sge1_largeK12` | $4$, $12$ | $S > 1$, outside gap ($K > K_D^{(2)}$), ordered | $S_{\mathrm{orig}} = 1.575576 > 1.575498 \ge \sup_{\bar Y \in (0, 1)} S_{\mathrm{diag}}$ (`zw`, 32 splits) |
| **H2b** ($\bar Y = Y_{k-1}$) | `H2b_k4_Sge1` | $4$, $28/5$ | $S > 1$, in $(K_D^{(4)}, K_D^{(3)})$, ordered | $S_{\mathrm{orig}} = 1.082339 > 1.080589 = S_{\mathrm{proj}}$ (`zw`) |
| **H3a** (mean-preserving squeeze, $\sum a_i Y_i$ fixed) | `H3a_k7_j5_Sge1` | $7$, $23157/5000$ | $S > 1$, in $(K_D^{(7)}, K_D^{(6)})$, staircase $a$, pair $(5, 6)$ | $S_{\mathrm{orig}} = 1.000505 > 1.000495 = S_{\mathrm{proj}}$, exact same $M$ (`zw`) |
| **H3b-dn** (lower $Y_{j-1}$ alone) | `H3b_dn_k5_j3_Sge1`, `k6_j4`, `k7_j5` | $5,6,7$ in gap | $S > 1$, in $(K_D^{(k)}, K_D^{(k-1)})$, staircase $a$ | $k=7$: $1.000144 > 0.999906 < 1$ (`zw`); $k=5,6$ also strictly drop (`zw`) |
| **H3b-up** / $\partial_{R_1} S < 0$ (raise $Y_2$ alone) | `H3b_up_and_neg_dR1_k3_Sge1` | $3$, $13/2$ | $S > 1$, in $(K_D^{(3)}, K_D^{(2)})$, $Y_2: \frac{83}{100} \to \frac{169}{200}$ | $S_{\mathrm{orig}} = 1.001397 > 0.998498 = S_{\mathrm{proj}} < 1$ (`zw`) |
| **H1a** (bypass projection $\tilde Y_i = \max_{m \ge i} Y_m$, fixed $a$) | `H1a_k4_Sge1_largeK20` | $4$, $20$ | $S > 1$, outside gap ($K > K_D^{(2)}$), bypass $Y_1 < Y_2 = Y_3 < 1$ | $S_{\mathrm{orig}} = 1.345297 > 1.341562 = S_{\mathrm{proj}}$ (`zw`) |
| **H1a** (global at $K \approx 5.53$) | `H1a_k4_global` | $4$, $553/100$ | Global ($S < 1$) | $S_{\mathrm{orig}} \ge 0.244890 > 0.239143 \ge S_{\mathrm{proj}}$ |
| **H1a** (inactive $c_1, c_2$ at $K = 517/100$) | [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) Thm. 1.2 | $4$, $517/100$ | Global ($S < 1$), in $(K_D^{(4)}, K_D^{(3)})$ | $S_{\mathrm{orig}} \ge 0.425495 > 0.419835 \ge S_{\mathrm{proj}}$ |
| **H5b** (cost-fixed CDF projection) | `H5b_k4_global` | $4$, $267/50$ | Global ($S < 1$) | $S_{\mathrm{orig}} \ge 0.476834 > 0.472342 \ge S_{\mathrm{proj}}$ |
| Naive inactive-$c_1$ collapse/deletion | [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Thm. 6 | $3$, $67/10$ | $S > 1$, $\tau < \gamma_2$, $\ell_C < c_1 < \theta_2(1)$ | $S_{\mathrm{orig}} \ge 1.002735 > 1 > 0.994616 = S_{\mathrm{collapse}},\, 0.950521 = S_{\mathrm{cond}}$ |
| Diagonal raw monotonicity ($n_{\mathrm{raw}}' \ge 0$) | [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) §3 | $4$, $B_4/L_4 \approx 74.32$ | Active diagonal $K s > d$, large $K$ | $n_{\mathrm{raw}}'(c_2-) < 0$ (exact `Fraction`) |
| **H4** (global conjecture $\gamma_k = \tau_D^{(k)}$) | [FINDINGS.md](../breaker/FINDINGS.md) §3C | $k = 3,\dots,8$ | Global at $K = K_D^{(k)}$ | **`[OPEN]`** — survived all numerical attacks (no violation found; numerical evidence only, NOT proof) |

*(Wave 2 update — see [WAVE2_FINDINGS.md](../breaker/WAVE2_FINDINGS.md) and [AUDIT.md](../auditor/AUDIT.md): after this draft was written in parallel with Wave 2 Breaker, exact pure-`Fraction` certificates **also** refuted **H2d/H3c** (and **H2a/b/c**) for **$k = 4$** strictly inside $(K_D^{(4)}, K_D^{(3)})$ (`H2d_H3c_H2abc_Thm4_3_k4_EXACT_IN_GAP` at $K = 1127/200$, and `H2d_H3c_H2abc_k4_K564_EXACT_IN_GAP` at $K = 141/25$), and refuted Prover's **Theorem 4(3)** single-crossing condition for **all $k = 3, 4, 5, 6, 7$** strictly inside $(K_D^{(k)}, K_D^{(k-1)})$ via the universal pinch-pair mechanism (`11/11` exact `Fraction` checks). **H1a** survived tested in-gap scans for $k = 3,\dots,8$, **H2d/H3c** survived tested in-gap scans for $k = 5,\dots,8$ and at $a = a_D^{(k)}$, and **H4** survived all tested scans for $k = 3,\dots,8$; all survivals are numerical evidence only, not theorems.)*

---

## 2. Theorem 2 — Exact Explicit Unconditional Upper Bounds on $\gamma_8, \gamma_9, \gamma_{10}$

### Theorem 2 (`[PROVED]`, computer-assisted via pure-`Fraction` primal verification)

For each $k \in \{8, 9, 10\}$, let $(a^{(k)}, x^{(k)}, s^{(k)}) \in (0, 1)^{k-1} \times (0, 1)^2$ ($s^{(k)} = 1 - x^{(k)}$) be the exact rational parameter vector in [witnesses_k8_9_10.json](../breaker/witnesses_k8_9_10.json) with common denominator $D_k$ ($D_8 = 10^8$, $D_9 = 10^7$, $D_{10} = 10^6$):

- **$k = 8$ ($D_8 = 10^8$):** $D_8 a^{(8)} = (4760681,\; 5984306,\; 6920037,\; 7606151,\; 8134557,\; 8576518,\; 8980633)$, $D_8 x^{(8)} = 91667995$, $D_8 s^{(8)} = 8332005$.
- **$k = 9$ ($D_9 = 10^7$):** $D_9 a^{(9)} = (411804,\; 511682,\; 591394,\; 651537,\; 697865,\; 735623,\; 768516,\; 799193)$, $D_9 x^{(9)} = 9192121$, $D_9 s^{(9)} = 807879$.
- **$k = 10$ ($D_{10} = 10^6$):** $D_{10} a^{(10)} = (36252,\; 44539,\; 51385,\; 56700,\; 60838,\; 64180,\; 67020,\; 69564,\; 71969)$, $D_{10} x^{(10)} = 921186$, $D_{10} s^{(10)} = 78814$.

For each $k \in \{8, 9, 10\}$ and **every** well-defined profit-maximizing buyer tie rule $\tau_{\mathrm{rule}}$ (including adverse ties and welfare-maximizing ties), the $k$-cost diagonal seller and its $1 + 2^{k-2}$-point canonical threshold-tree buyer from [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) Theorem 4 yield the exact unconditional bounds
$$
\gamma_k \le \gamma_k^{\tau_{\mathrm{rule}}} \le \tau_D^{(k)} \le \tau_D^{(k)}\big(a^{(k)}, s^{(k)}\big) < \tau_{\mathrm{hi}}^{(k)},
\qquad
K_D^{(k)} \le K_D^{(k)}\big(a^{(k)}, s^{(k)}\big) < K_{\mathrm{hi}}^{(k)},
$$
where the exact rational witness values $\tau_D^{(k)}(a^{(k)}, s^{(k)})$ and $K_D^{(k)}(a^{(k)}, s^{(k)})$ satisfy the verified enclosures:

| $k$ | Buyer support ($1 + 2^{k-2}$) | Primal cuts / probes | Exact witness enclosure $[\tau_{\mathrm{lo}}^{(k)}, \tau_{\mathrm{hi}}^{(k)})$ | Exact witness odds enclosure $[K_{\mathrm{lo}}^{(k)}, K_{\mathrm{hi}}^{(k)})$ |
| ---: | ---: | ---: | :--- | :--- |
| **8** | $65$ | $67 / 134$ | $\big[\frac{819612280863820575}{10^{18}},\; \frac{819612280863820576}{10^{18}}\big)$ | $\big[\frac{45436146362329341}{10^{16}},\; \frac{45436146362329342}{10^{16}}\big)$ |
| **9** | $129$ | $131 / 262$ | $\big[\frac{817566823906909670}{10^{18}},\; \frac{817566823906909671}{10^{18}}\big)$ | $\big[\frac{44814591370690666}{10^{16}},\; \frac{44814591370690667}{10^{16}}\big)$ |
| **10** | $257$ | $259 / 518$ | $\big[\frac{815933338994149574}{10^{18}},\; \frac{815933338994149575}{10^{18}}\big)$ | $\big[\frac{44328143648360944}{10^{16}},\; \frac{44328143648360945}{10^{16}}\big)$ |

*(Important scope clarification: $[\tau_{\mathrm{lo}}^{(k)}, \tau_{\mathrm{hi}}^{(k)})$ encloses the **single rational witness ratio** $\tau_D^{(k)}(a^{(k)}, s^{(k)})$, **not** the infimum $\tau_D^{(k)}$! No lower bound $\tau_D^{(k)} \ge \tau_{\mathrm{lo}}^{(k)}$ or $\gamma_k \ge \tau_{\mathrm{lo}}^{(k)}$ is claimed for $k \in \{8, 9, 10\}$.)*

In particular, rounding upward conservatively:
$$
\gamma_8 < 0.8196123, \qquad \gamma_9 < 0.8175669, \qquad \gamma_{10} < 0.8159334.
$$

*Proof.*
By [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) Theorem 1(3) and Theorem 4(1)–(2), for each $(a^{(k)}, s^{(k)}) \in (0, 1)^k$, the $1 + 2^{k-2}$ buyer values $\{v_w : w \in \mathcal{T}_k\}$ are strictly distinct, the adverse-tie loss is minimized at $R = 0$ over **all** $R \in [0, \infty)$ (no non-tree reserve beats $R = 0$), and $\sup_{R \ge 0} W_R / W^* = B_k / (B_k + L_k) = \tau_D^{(k)}(a^{(k)}, s^{(k)})$. Independently, [verify_witnesses_k8_9_10.py](../breaker/verify_witnesses_k8_9_10.py) constructs each seller and tree in pure `fractions.Fraction` arithmetic (zero floats, assertions enabled), calls `audit_primal_exact` over all $3 + 2^{k-2}$ exact cuts (all costs $c_i$, all buyer values $v_w$, and all pairwise indifference crossings $v - (v - c_i) F_i / F_j \in [c_j, c_{j+1}]$), all open-interval midpoints, and the tail `max_cut + 1` (covering every constant-action regime on $[0, \infty)$ under adverse ties), confirms `best_R = 0`, exact canonical score $[1, 1]$, `ratio == tau_q`, `odds == K_q`, $\tau_{\mathrm{lo}}^{(k)} \le \tau_q < \tau_{\mathrm{hi}}^{(k)}$, $K_{\mathrm{lo}}^{(k)} \le K_q < K_{\mathrm{hi}}^{(k)}$, and strict uniform inequality $W_R < \tau_{\mathrm{hi}}^{(k)} W^*$ at every probe. Finally, [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) Theorem 4(3) (downward buyer perturbation $V_\varepsilon = V - \varepsilon$ as $\varepsilon \downarrow 0$) extends $\gamma_k \le \gamma_k^{\tau_{\mathrm{rule}}} \le \tau_D^{(k)}(a^{(k)}, s^{(k)}) < \tau_{\mathrm{hi}}^{(k)}$ to **every** buyer tie rule $\tau_{\mathrm{rule}}$ with well-defined expected payoffs. $\square$

### Corollary 2.1 — Verified Strict Orderings, Separation from $\Gamma$, and $\rho_k$ Relation

1. **Exact proved strict ordering of guarantees and upper bounds (`[PROVED]`):** Combining Theorem 2 with [continuous/FINITE-STRICT.md](../../continuous/FINITE-STRICT.md) ($\Gamma < \gamma_k$ for all finite $k$), [continuous/ADJACENT.md](../../continuous/ADJACENT.md) ($\gamma_{k+1} < \gamma_k$ for all $k \ge 1$), [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Theorem 1 ($\tau_D^{(k+1)} < \tau_D^{(k)}$ for all $k \ge 2$), the verified 50-decimal bracket for $\Gamma$ ([continuous/global/FAMILY.md](../../continuous/global/FAMILY.md)), and the proved exact values for $k = 2,\dots,7$ ([PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Thm. 2, [PROOF.md](../../PROOF.md), [four-cost/ENCLOSURE.md](../../four-cost/ENCLOSURE.md), [five-cost/README.md](../../five-cost/README.md), [six-cost/README.md](../../six-cost/README.md), [seven-cost/SHARP.md](../../seven-cost/SHARP.md)), [verify_synthesis.py](verify_synthesis.py) checks in pure `Fraction` arithmetic:
   - *(Witness-ratio chain, all strict):*
     $$
     \Gamma < \Gamma_{\mathrm{hi}} < \tau_{\mathrm{lo}}^{(10)} < \tau_{\mathrm{hi}}^{(10)} < \tau_{\mathrm{lo}}^{(9)} < \tau_{\mathrm{hi}}^{(9)} < \tau_{\mathrm{lo}}^{(8)} < \tau_{\mathrm{hi}}^{(8)} < \gamma_{7,\mathrm{lo}} \le \gamma_7 < \gamma_6 < \gamma_5 < \gamma_4 < \gamma_3 < \gamma_2 < 1.
     $$
   - *(True guarantees & diagonal infima):* $\Gamma < \gamma_{10} < \gamma_9 < \gamma_8 < \gamma_7 = \tau_D^{(7)}$, $\tau_D^{(10)} < \tau_D^{(9)} < \tau_D^{(8)} < \tau_D^{(7)} = \gamma_7$, and $\gamma_k \le \tau_D^{(k)} < \tau_{\mathrm{hi}}^{(k)}$ for $k = 8, 9, 10$ (so in particular $\tau_{\mathrm{hi}}^{(8)} < \gamma_7 = \tau_D^{(7)}$, gap $\ge 0.002632996004$, and $\tau_{\mathrm{hi}}^{(10)} - \Gamma_{\mathrm{hi}} \ge 0.014429603860$).
   - *(What is **not** claimed):* we do **not** claim $\tau_{\mathrm{lo}}^{(k)} \le \tau_D^{(k)}$ for $k \in \{8, 9, 10\}$, and therefore do **not** deduce $\tau_D^{(9)} < \gamma_8$ or $\tau_D^{(10)} < \gamma_9$ (those require $\gamma_8 = \tau_D^{(8)}$ and $\gamma_9 = \tau_D^{(9)}$).
2. **Comparison with Bellam's $\rho_k$ (`[PROVED]`, qualitative only):** By [ALL-K.md](../../ALL-K.md), the restricted equalizing family infimum $\rho_k$ is attained and strictly decreasing for all $k \ge 2$, and satisfies $\gamma_k < \rho_k$ unconditionally for every finite $k \ge 4$ (under every tie rule with well-defined welfare). No numerical enclosures of $\rho_8, \rho_9, \rho_{10}$ are asserted here.
3. **Comparison with the 2-term asymptotic expansion (`[NUMERICAL EVIDENCE — NOT PROOF]`):** Using the proved non-effective constants $\Gamma \approx 0.8015037351341863$, $C \in (0.14064679549108666, 0.14064679549108667)$, and $C_2 \in (0.0466036039512924, 0.0466036039512926)$ ([continuous/rate/README.md](../../continuous/rate/README.md), [SECOND-COEFFICIENT.md](../../continuous/rate/SECOND-COEFFICIENT.md)), the values from [witnesses_k8_9_10.json](../breaker/witnesses_k8_9_10.json) compare numerically as:

   | $k$ | $\tau_{\mathrm{hi}}^{(k)}$ (proved upper bound on $\gamma_k$) | $\Gamma + \frac{C}{k} + \frac{C_2}{k^2}$ (non-effective) | $\tau_{\mathrm{hi}}^{(k)} - \text{asymp}_2$ | $k^3(\tau_{\mathrm{hi}}^{(k)} - \text{asymp}_2)$ |
   | ---: | ---: | ---: | ---: | ---: |
   | 8 | $0.819612280863820576$ | $0.819812765882$ | $-0.000200485$ | $-0.10265$ |
   | 9 | $0.817566823906909671$ | $0.817706509991$ | $-0.000139686$ | $-0.10183$ |
   | 10 | $0.815933338994149575$ | $0.816034450723$ | $-0.000101112$ | $-0.10111$ |

   Because the $O(k^{-3})$ remainder in [continuous/rate/CUBIC-REMAINDER.md](../../continuous/rate/CUBIC-REMAINDER.md) is non-effective (no explicit constant or starting $k_0$), this table does **not** prove $\gamma_k = \tau_D^{(k)}$ or a two-sided bound on $\gamma_k$ for $k \in \{8, 9, 10\}$.

---

## 3. Consolidated Proof Map and Minimal Open Bottlenecks

### 3.1 Complete theorem inventory across `unified-k/prover/`

| Source & Result | Statement (compressed) | Scope | Status |
|---|---|---|---|
| [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Thm. 1 | Interior attainment, compactness, $d < K_D^{(k)} s$, $K_D^{(k)} < K_D^{(k-1)}$, $\tau_D^{(k)} < \tau_D^{(k-1)}$ (reuses [FAMILY-INTERIOR.md](../../continuous/rate/FAMILY-INTERIOR.md), [LAST-SPLIT.md](../../continuous/rate/LAST-SPLIT.md)) | All $k \ge 3$ ($k \ge 2$ attain.) | `[PROVED]` |
| [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Thm. 2 | $\gamma_2 = \tau_D^{(2)}$, $K_D^{(2)} \in [6.7, 6.73)$, and $K_D^{(k)} \le K_D^{(3)} < 57/10 \le K_D^{(2)} - 1$ | $k = 2$; all $k \ge 3$ | `[PROVED]` (comp.-free / rational witness) |
| [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Rem. §1 | $\tau_D^{(k)} < \gamma_{k-1}$ (does **not** follow from $\gamma_k < \gamma_{k-1}$ alone) | All $k \ge 3$ | `[CONDITIONAL]` on $\mathrm{IH}(k-1): \gamma_{k-1} = \tau_D^{(k-1)}$ |
| [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Thm. 3 | $\gamma_k < \tau < \gamma_{k-1} \implies$ shifted $|\operatorname{supp}|=k$, $c_1 > \ell_C$, recursive cap (3), $N_K(c_{k-1}) < 1$, $S(a, Y; K) > 1$ at $H = 1$, $f_{k-1} < c_{k-1}$, $f_0 + M < \tau$ | All $k \ge 2$, $\tau < \gamma_{k-1}$ | `[PROVED]` |
| [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Prop. 4 & Thm. 5 | $\mathcal{Z} = \{1,\dots,r\}$ ($r \le k-2$); $\theta_{k-1}(1) \le c_1$ impossible; `onlytop` ($r = k-2$) impossible for all $K \le K_D^{(2)} - 1$ | All $k \ge 3$, $\tau < \gamma_{k-1}$ | `[PROVED]` |
| [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) (6) | Sufficient prefix inequality for collapsing $c_1,\dots,c_r \to 0$ when $\theta_r(1) \le \ell_C < c_1 < \theta_{k-1}(1)$ | All $k \ge 3$ | `[PARTIAL REDUCTION]` |
| [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Thm. 6 | Naive collapse/deletion of inactive $c_1$ drops $S$ from $> 1$ to $< 1$ at $K = 67/10 < K_D^{(2)}$ | $k = 3$, $\tau < \gamma_2$ | `[OBSTRUCTION / COUNTEREXAMPLE]` |
| [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) §4 | Degenerate/coincident/zero-mass/$c_0>0$/$v\le c_{k-1}$/tie-endpoint/$\ell_C \ge c_1$ cases | All $k \ge 2$ | `[PROVED]` |
| [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) Thm. 1 | Closed-form $h_w, v_w, b_w, g_{u,j}, w_w, L_k, B_k$; $|\mathcal{T}_k| = 1 + 2^{k-2}$; strict distinctness (multiplicity $1$) | All $k \ge 2$, $(a,s)\in(0,1)^k$ | `[PROVED]` |
| [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) Thm. 2 | Exact telescoping $1 - S_{\mathrm{raw}} = B_k - K L_k$ (and $S = S_{\mathrm{raw}}$ under $K s \ge d$ & monotonicity; one-sided without monotonicity) | All $k \ge 2$ | `[PROVED]` |
| [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) Thm. 3, Cor. 3.1 | General-$k$ a.e. bounds $0 \le n_{\mathrm{raw}}' \le K F / E$; sufficient conditions (13), (16), and closed-form (17) | All $k \ge 2$, ordered cone / diag | `[PROVED]` |
| [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) Cor. 3.2 | Unconditional raw monotonicity on $K s \ge d$ for $k = 2, 3$ (all $K > 0$) and $k = 4$ ($0 < K \le 8$) | $k = 2, 3, 4$ | `[PROVED]` (comp.-free) |
| [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) §3 | Diagonal raw monotonicity fails at $k = 4$, $K = B_4/L_4 \approx 74.32$ | $k = 4$, large $K$ | `[OBSTRUCTION / COUNTEREXAMPLE]` |
| [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) Thm. 4 | Exact adverse-tie loss identity (18), optimality of $R = 0$ over all $R \ge 0$, $\gamma_k \le \gamma_k^{\tau_{\mathrm{rule}}} \le \tau_D^{(k)}$ | All $k \ge 2$, all tie rules | `[PROVED]` |
| [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) Prop. 1, Cor. 1.1 | Exact bypass-projection identities (1)–(3); $k = 3$ unconditional $S(\widetilde Y) \ge S(Y)$ when $\max Y_i < 1$ | All $k \ge 2$; $k = 3$ | `[PROVED]` |
| [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) Thm. 1.2 | $S(a, \widetilde Y; K) < S(a, Y; K)$ at $k = 4$, $K = 517/100$ (inactive $c_1, c_2$) | $k = 4$, $K = 517/100$ | `[OBSTRUCTION / COUNTEREXAMPLE]` |
| [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) §1.2 | Capped $\widehat Y_i$, unique mean-preserving $\widetilde a_1$, $\beta$-scaling, level-space comparison | All $k \ge 2$ | `[PROVED]` (geometry) |
| [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) Thm. 2 | Exact finite-$k$ adjoint posting functional $J_j^{(k)}$ and $\partial_Y, \partial_R, \partial_s, \mathcal{D}_r^{(\alpha)}$, squeeze formulas (5)–(9) | All $k \ge 2$, monotone $\mathcal{C}_k$ | `[PROVED]` |
| [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) Thm. 3 | Exact non-asymptotic primal inequality (10), cancellation (11), Motions 1–3 (12)–(15) | All $k \ge 2$ | `[PROVED]` |
| [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) Thm. 4 | Single-crossing of $J^{(k)}$ + upper-$s$ exclusion + raw monotonicity $\implies$ no $S > 1$ at $K_D^{(k)}$ | All $k \ge 3$ | `[CONDITIONAL]` |
| **This file**, Thm. 1 & Cors. 1.1–1.2 | Exact in-gap refutation of **H2a–d, H3c** ($k = 3, K = 13/2$, active, ordered, $N_K(c_2) < 1$); exact adjoint critical-point contradiction $J_1^{(3)} = J_2^{(3)} = 0$ | $k = 3$, $K = 13/2$ (Cor. 1.1(1) all $k \ge 3$) | `[PROVED]` (comp.-assisted pure-`Fraction`) |
| **This file**, Thm. 2 & Cor. 2.1 | Exact upper bounds $\gamma_8 < 0.8196123$, $\gamma_9 < 0.8175669$, $\gamma_{10} < 0.8159334$ (all tie rules) and exact strict ordering $\Gamma < \cdots < \gamma_2 < 1$ | $k = 8, 9, 10$ | `[PROVED]` (comp.-assisted pure-`Fraction`) |

*(Individual sharp values $\gamma_k = \tau_D^{(k)}$ are already proved separately in the repo for $k = 2$ (computer-free), $k = 3$ ([PROOF.md](../../PROOF.md)), $k = 4$ ([four-cost/SHARP.md](../../four-cost/SHARP.md)), $k = 5$ ([five-cost/README.md](../../five-cost/README.md)), $k = 6$ ([six-cost/README.md](../../six-cost/README.md)), and $k = 7$ ([seven-cost/SHARP.md](../../seven-cost/SHARP.md)); and non-effectively for all $k \ge k_1$ in [continuous/rate/THEOREM.md](../../continuous/rate/THEOREM.md).)*

### 3.2 The three minimal open analytic problems to close $\gamma_k = \tau_D^{(k)}$ for all $k \ge 2$

In the 5-link inductive architecture of [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) §4, **Links 1 and 5 are completely `[PROVED]` for all $k \ge 2$** (zero computer search). Closing $\gamma_k = \tau_D^{(k)}$ unconditionally for all $k \ge 2$ without $k$-by-$k$ box subdivision reduces to solving **exactly three minimal open analytic problems** (Links 2, 3, and 4) — or replacing Links 3–4 by Candidate A, or replacing Links 2–4 for $k \ge k_1$ by Candidate C:

1. **Open Problem 1 (Link 2 — Global reduction to an active, ordered, localized cone, $k \ge 7$):**
   Under $K = K_D^{(k)}$ and $\mathrm{IH}(k-1)$ (giving $0 = c_0 < \ell_C < c_1 < \cdots < c_{k-1} < 1$, $N_K(c_{k-1}) < 1$, recursive cap (3), $S > 1$, and $r \ne k - 2$):
   - (a) exclude $1 \le r \le k - 3$ inactive initial costs (recall [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Theorem 6 blocks naive deletion at $K = 67/10 < K_D^{(2)}$);
   - (b) exclude bypasses $Y_i < Y_{i+1}$ and $Y_i \ge 1$ (recall [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) Theorem 1.2 and `H1a_k4_Sge1_largeK20` block unrestricted fixed-$a$ bypass projection; the case $\theta_1(1) > \ell_C$ and $\max_i Y_i < 1$ inside $(K_D^{(k)}, K_D^{(k-1)})$ remains `[OPEN]`);
   - (c) establish hazard localization excluding skewed $a_1 \ll a_{k-1}$ vectors and confining $(a, s, R)$ to a region $\mathcal{B}_k$ with $K s \ge d$ (proved **mathematically mandatory** for any fixed-$a$ ascent proof by Theorem 1 and Corollary 1.2 above).

2. **Open Problem 2 (Link 3 — Universal raw monotonicity at $K_D^{(k)}$, $k \ge 5$):**
   Prove that $n_{\mathrm{raw}}'(v) \ge 0$ a.e. on $[s, U_{k-1}]$ throughout the localized active ordered cone $\mathcal{B}_k$ (or globally on $\{K s \ge d, S \ge 1\}$ at $K = K_D^{(k)}$). Already `[PROVED]` for $k = 2, 3, 4$ and under condition (13) or closed-form (17) of [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) (which holds automatically once $\alpha = \max_{j \le k-2} a_j = O(1/k)$ with $s$ bounded away from $0$).

3. **Open Problem 3 (Link 4 — Localized single-crossing / ascent to the diagonal, $k \ge 8$):**
   Prove the hypotheses of [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) Theorem 4(2)–(3) (upper-$s$ exclusion and finite-$k$ single-crossing of $J_j^{(k)}$ — or its mixed-ascent analogue via (8), or monotonicity of $E(U_j)^2 J_j^{(k)}$) on the **localized** box $\mathcal{B}_k$ from Open Problem 1. *(By Theorem 1 and Corollary 1.1, this cannot hold globally on $\mathcal{C}_k$ for all $a \in (0, 1)^{k-1}$ and $K \in (K_D^{(k)}, K_D^{(k-1)})$.)*

**Two alternative complete-closure strategies bypassing $k$-by-$k$ local certificates:**
- **Candidate A (Direct primal rigidity, bypassing Link 4):** Working from an attaining $k$-cost seller $(C, M_1)$ (after solving the non-asymptotic contact/hole part of Link 2), use the exact finite-$k$ node-motion functional $\widehat J(c_j; \beta_j)$ and exact Motions 1–3 ([PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md) Theorem 3 eqs. (11)–(15)) to forbid every strict profit drop $B_{j-1} > B_j$ directly, forcing the exact staircase without any dual projection.
- **Candidate C (Effective $k_1$ crossover):** Make the non-effective threshold $k_1$ of [continuous/rate/CONTACT.md](../../continuous/rate/CONTACT.md) and [continuous/rate/THEOREM.md](../../continuous/rate/THEOREM.md) explicit via quantitative versions of their $L^1$/$\operatorname*{ess\,sup}$ estimates and the exact non-asymptotic remainders (10)–(15) of [PROJECTION_AND_VARIATION.md](PROJECTION_AND_VARIATION.md), then cover the finite gap $8 \le k < k_1$ (already closed for $2 \le k \le 7$).

---

## 4. Exact Replay Commands (Pure Python 3.12 Stdlib, Assertions Enabled)

```sh
PY=/Users/narakensei/.local/share/uv/python/cpython-3.12-macos-aarch64-none/bin/python3.12
"$PY" -B unified-k/prover/verify_identities.py
"$PY" -B unified-k/prover/verify_synthesis.py
"$PY" -B unified-k/breaker/verify_witnesses_k8_9_10.py
"$PY" -B unified-k/breaker/verify_counterexamples.py
```

Recorded runs on this workspace (2026-12-19):
- `unified-k/breaker/verify_witnesses_k8_9_10.py`: exit `0`, PASS `k = 8, 9, 10` (65/129/257 buyers, 67/131/259 cuts, 134/262/518 probes, `best_R = 0`, canonical `[1, 1]`).
- `unified-k/breaker/verify_counterexamples.py`: exit `0`, `ALL 16/16 COUNTEREXAMPLES INDEPENDENTLY VERIFIED IN PURE EXACT FRACTIONS!`.
- `unified-k/prover/verify_synthesis.py`: exit `0`, all Theorem 1, Corollary 1.1(3), Theorem 2 ordering, and $k = 4$ `y_eps` audit assertions PASS.
