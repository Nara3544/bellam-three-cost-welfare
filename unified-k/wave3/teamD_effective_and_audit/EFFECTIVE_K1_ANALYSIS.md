# Effective-$k_1$ Quantification Feasibility Study (Candidate C)

**Author / Phase:** Team D — Phase D1 (Effective-$k_1$ Analyst & Independent Mathematical Auditor).  
**Scope & status labels:** Every claim, bound, and estimate below is explicitly tagged as:
- **`[PROVED]`** — exact analytic identity/inequality verified directly from the cited proofs (or exact integer replay of existing certificates);
- **`[CONDITIONAL]`** — valid subject to explicitly named unproved quantitative lemmas or finite-$k$ upper bounds;
- **`[HEURISTIC ESTIMATE — NOT PROOF]`** — floating-point numerical computation via [check_effective_k1.py](check_effective_k1.py) or order-of-magnitude budget (never a proof or CAP enclosure);
- **`[OBSTRUCTION]`** — structural barrier, missing quantitative theorem, or asymptotic counter-behavior preventing naive quantification.

**Units convention:** Unless explicitly marked **`H = 1` units** (used in [RATE.md](../../../continuous/RATE.md), [PROJECTION_AND_VARIATION.md](../../prover/PROJECTION_AND_VARIATION.md), and [WAVE2_FINDINGS.md](../../breaker/WAVE2_FINDINGS.md)) or **`BRIDGE` units ($m = A$)** (used in [BRIDGE.md](../../../continuous/global/BRIDGE.md), [LEVEL.md](../../../continuous/global/LEVEL.md), [PROJECTED.md](../../../continuous/global/PROJECTED.md), and [S54.md](../../../continuous/global/S54.md)), all quantities use **`T = 1` units** (continuous limiting top seller cost $T = 1$, high buyer value $H \approx 2.119836$, switch $a \approx 0.134734$, unnormalized buyer $M = \delta_H + Q$), matching [LIMIT.md](../../../continuous/rate/LIMIT.md), [CONTACT.md](../../../continuous/rate/CONTACT.md), and [THEOREM.md](../../../continuous/rate/THEOREM.md). Conversion factor: multiply lengths/costs by $1/H$, derivatives $N'$ by $H$, and potentials $K$ by $1/H$ to go from $T = 1$ to $H = 1$; multiply lengths/costs by $A/m \approx 14.273106$ to go from $T = 1$ to $m = A$.

---

## Executive Verdict

> **Bottom line (`[HEURISTIC ESTIMATE — NOT PROOF]` / `[OBSTRUCTION]`):**  
> Making the existing asymptotic chain [LIMIT.md](../../../continuous/rate/LIMIT.md) $\to$ [CONTACT.md](../../../continuous/rate/CONTACT.md) $\to$ [THEOREM.md](../../../continuous/rate/THEOREM.md) effective **without changing the proof strategy** does **NOT** yield a realistically closeable threshold ($k_1 \le 50$). Even under optimistic sharpened quantitative stability lemmas (which are themselves **not yet proved**), the route delivers:
> - **Literal-proof-effective $k_{\mathrm{contact}}$ (reusing [RATE.md](../../../continuous/RATE.md) §1 constants $b_k \le 120$, $G_k(0) \ge 1/11$, $R_0 = 10H/11$):** $\gtrsim \mathbf{10^{11}\text{–}10^{13}}$ (or worse via `W_1`-to-CDF interpolation, $\gtrsim 10^{16}$).
> - **Best-case sharpened $k_{\mathrm{contact}}$ (using [BRIDGE.md](../../../continuous/global/BRIDGE.md) + newly proved nonlinear [POSTING.md](../../../continuous/POSTING.md) & $Q_k$-CDF stability + tightened $T_k \le 1.05$):** $\approx \mathbf{10^{6}\text{–}10^{8}}$ (at $R_0 = 10H/11$: $\approx 10^8\text{–}10^9$!).
> - **Full non-circular $k_{\mathrm{nodrop}}$ (via [THEOREM.md](../../../continuous/rate/THEOREM.md) Motions 1–3, which requires $k \ge k_{\mathrm{contact}}$ first):** dominated by $k_{\mathrm{contact}}$ ($\mathbf{10^6\text{–}10^9}$ sharpened; $\mathbf{10^{11}+}$ literal); *separately*, the Motion 3 inequality at $y_* \approx 0.3568$ alone — **if** $c_j \to y_*$ and $\alpha_k = O(1/k)$ were already known — clears at $n \gtrsim 5$ (tight eq. (15)), $n \gtrsim 33$ (literal `THEOREM.md` §3 with $b \approx 2.654$), or $n \gtrsim 5{,}280$ (with `RATE.md` $b_k \le 120$).
> - **Major bonus finding on the `j = 2` ~55% plateau ([WAVE2_FINDINGS.md](../../breaker/WAVE2_FINDINGS.md) §4):** At $k = 6\text{–}10$, `j = 2` is **not** yet in the asymptotic $c_2 \to a$ regime ($c_2 \approx 0.1792$ at $k=8$ sits right at the minimum $y_*/H \approx 0.1683$ of $K$, while $P'(c_1+) \approx 2.91$ is only $\sim 25\%$ of $N'(a+) = 11.624$ in $H=1$ units). As $k \to \infty$ along an equal-load staircase ($\Delta_1 = \Delta_2$), $|{\rm RHS}_r / {\rm LHS}|$ at $j = 2$ does **not** decay to $0$ — it **rises** from the $\sim 55\%$ dip toward $\approx \mathbf{87.6\%}$ (specifically $f(a) Z_2(a) N'(a+) / |F(a) J(a)| = 0.87614$, root-only $0.79799$, up to an $O(1/k)$ shift in $K_{P_k}(a_k)$). Worse, for any non-equal-load competitor with $\Delta_1 / \Delta_2 < 0.7523$, that limiting ratio **exceeds $1$** (approaching $1.7523$ as $\Delta_1/\Delta_2 \to 0$). Thus Candidate A's direct eq. (15) at $j = 2$ cannot bypass Motion 1 without separate mesh-ratio control near $a$.
> - **Strategic recommendation:** Candidate C is **neither** feasible as a $k_1 \le 50$ closure **nor** immediately ready as a finite-CAP finisher (closing $k = 7,\dots,10^6$ by CAP is intractable). Its real value is **(b)** supplying concrete quantitative lemmas — specifically the finite-$k$ `BRIDGE.md` inequality (B4'), the $L^1$ loss-tightness bound $\|D_k - \lambda_k B_k\|_{L^1} = O(1/k)$, and exact finite-$k$ eqs. (10)–(15) — to feed direct primal/localization arguments (Candidates A and B) and, longer term, to target a radically redesigned $k_1$ proof that bypasses $O(k^{-1/2})$ Picard amplification.

---

## 1. Complete Dependency & Non-Effectiveness Ledger (`LIMIT.md` $\to$ `CONTACT.md` $\to$ `THEOREM.md`)

### 1.1 Exact Continuous Bellam Limiting Constants

Computed in [check_effective_k1.py](check_effective_k1.py) by RK4 integration of the dimensionless system in [NUMERIC.md](../../../continuous/rate/NUMERIC.md) §1 from the certified parameters in [FAMILY.md](../../../continuous/global/FAMILY.md) (lines 8–18). Cross-check: $C_{\mathrm{ER}} = 0.140646796145$ vs. certified $0.140646795491\dots$ (agreement $6.5 \times 10^{-10}$); $K(a) = 0$ and $K(1) = 0$ to $< 10^{-5}$. All numbers in this table are **`[HEURISTIC ESTIMATE — NOT PROOF]`** (except the first 3 rows, which cite certified enclosures in `FAMILY.md` / `NUMERIC.md`).

| Quantity | Value ($T = 1$ units) | Value ($H = 1$ units) | Role in `LIMIT` / `CONTACT` / `THEOREM` |
|---|---:|---:|---|
| $g = \Gamma$, $\lambda = 1 - \Gamma$ | $0.8015037351$, $0.1984962649$ | same | Certified in `FAMILY.md` (`[PROVED]`, width $10^{-50}$) |
| $H$, $a$ | $2.1198357387$, $0.1347338390$ | $1$, $0.0635586175$ | Certified in `FAMILY.md` (`[PROVED]`, width $10^{-21}$) |
| $C_{\mathrm{ER}}$ | $0.1406467955$ | same | Certified in `NUMERIC.md` (`[PROVED]`, width $10^{-17}$) |
| $p = F(0)$, $m = \mathbf{E}C$ | $0.5641200277$, $0.2829011575$ | $0.5641200277$, $0.1334542802$ | Contraction $1 - p = 0.4359$ (`LIMIT` §2, `CONTACT` §2) |
| $\ell$, $a - \ell$ | $0.1241966822$, $0.0105371568$ | $0.0585878831$, $0.0049707344$ | **Narrow!** $a - \ell$ is only $0.01054$ (`LIMIT` §4, `CONTACT` §3) |
| $R_0 = 10H/11$ | $1.9271233988$ | $0.9090909091$ | Universal top-cost horizon (`RATE.md` §1) |
| $b = Q([a, 1])$, $B$ | $2.6544208279$, $3.5817356020$ | $2.6544208279$, $1.6896288409$ | vs. `RATE.md` §1 upper bound $b_k \le 120$ ($45\times$ looser!) |
| $E(\ell)$, $E(a)$, $E(1)$, $E(H)$ | $0.070062$, $0.076006$, $0.717099$, $1.836935$ | $\div H$ | Active denominator (`1/E(a) = 13.16`, `1/E(ell) = 14.27`) |
| $N(a)$, $N(1)$, $1 - N(1)$, $N(R_0)$ | $0.062683$, $0.846260$, $0.153740$, $0.988461$ | same | Slack factor $1 - N(1) = 0.1537$ (`LIMIT` §4 eq. (104)) |
| $N'(\ell+)$, $N'(a+)$, $N'(1-)$, $N'(R_0)$ | $6.4535$, $5.4836$, $0.3517$, $0.06689$ | $13.680$, $11.624$, $0.7455$, $0.1418$ | Active derivative jump across $a$ is $0$; $N'(R_0)$ is tiny! |
| $\max |N''|$ on $[\ell, a]$, $[a, 1]$, $[1, R_0]$ | $103.92$, $78.40$, $0.981$ | $467.0$, $352.3$, $4.41$ | Uniform Lipschitz constant of $N'$ (`LIMIT` §5, `THEOREM` §2) |
| $\max_{s \in [a,1]} w(s)/(H-s)$ vs. $1/p$ | $1.392326$ vs. $1.772672$ | same | Margin below $2$: $0.6077$ (`LIMIT` §6 eq. (162)) |
| $f(a)$, $f(1)$, $\max q_Q$, $\min q_Q$ | $0.2842$, $0.8930$, $10.334$, $1.395$ | $\times H$ | Buyer density $q_Q = wf/E$ peaks at $a$ |
| $D(a)$, $D(1)$, $\min_{s \in [a,1]} D(s)$ | $1.2859$, $0.5269$, $0.5228$ | same | $D > 0$ everywhere (`POSTING.md` §3) |
| $Z_L(a)/d(a)^2$, $Z_2(a)$, $w(a)$ | $0.09794$, $4.3266$, $2.7639$ | $0.09794$, $\div H^2$, $\div H$ | Low-buyer part is only $8.92\%$ of $Z_2(a)$ |
| $\min_{s \in [a,1]} d(s) N'(s)$ | **$0.393824$** (at $s = 1$) | same | Active floor on $[a, 1]$ |
| **$\min_{s \in [\tau, R_0]} d(s) N'(s)$** | **$0.012891$** (at $s = R_0$) | same | **30.5$\times$ smaller than on $[a, 1]$!** (`CONTACT` §4, `LIMIT` §6) |
| $\min_{s \in [a,1]} [J(s) + 2d(s)N'(s)]$ | $1.766976$ (at $s = 1$) | same | `CONTACT` §4 line 119 |
| $\min_{s \in [\tau, R_0]} [J(s) + 2d(s)N'(s)]$ | **$1.528245$** (at $s = R_0$) | same | `CONTACT` §4 line 119 (healthy!) |
| $\min C(s)$ on $[a, 1]$ / $[a, R_0]$ | $0.883488$ / $0.764123$ | same | `LIMIT` §6 eq. (180), (206) |
| $\min A(s)$, $\max A(s)$, $I = \int_a^1 \sqrt{A}$ | $1.12615$, $2.91622$, $1.003753$ | $\times H$, $\times H$, $\div \sqrt{H}$ | `ER-MESH` §1 eq. (1)–(2); $q(a)=1.708$, $q(1)=1.256$ |
| $J(\ell-)$, $J(\ell+)$, $J(a)$, $\max_{[a,1]} J$, $J(1)$, $J(R_0)$ | $+1.286$, $-16.800$, $-13.641$, $+1.035$, $+0.979$, $+1.502$ | same | Jump of **$18.085$** at $\ell$; flat cap $\le 1.035$ above $y_*$! |
| $\max_{[a,1]} |J'|$, $\min_{[\ell, a]/[a, 1]/[1, R_0]} (E^2 J)'$ | $248.49$ (at $a+$); $0.333 / 0.266 / 2.331$ | $\times H$; $\div H$ | `THEOREM` §1 line 25 |
| $K(\ell)$, $K(0.130)$, $K'(a)$ | $0.090091$, $0.038164$, $-7.695217$ | $\div H$, $\div H$, same | For $t = a - \varepsilon$: $K(a - \varepsilon) \approx 7.695\,\varepsilon$ (`CONTACT` §3) |
| **$y_*$ (unique zero of $J$ on $[a, R_0]$)** | **$0.35682777$** | **$0.16832803$** | `THEOREM` §2 eq. (66) |
| **$\min_{\{y \ge a,\, J(y)=0\}} |K(y)| = |K(y_*)|$** | **$0.45648506$** | **$0.21533983$** | Unique zero $\implies$ exact min (`THEOREM` §1 item 3, §3) |
| $J'(y_*)$, $K''(y_*)$, $F(y_*)$, $f(y_*)$, $d(y_*)$, $N'(y_*)$, $Z_2(y_*)$ | $10.201$, $6.479$, $0.6352$, $0.3603$, $1.7630$, $0.9138$, $3.2516$ | — | Local geometry at Motion 1–3 crossing point |

**Important asymmetry of $J$ and $K$ around $y_*$:**
- Below $y_*$: $J(0.15) = -10.41$, $J(0.20) = -4.64$, $J(0.30) = -0.80$ ($K(0.20) = -0.307$).
- Above $y_*$: $J(0.45) = +0.622$, $J(0.55) = +0.895$, $J(0.65) = +1.002$, $J(0.75) = +1.034$, $J(0.95) = +0.999$, $J(1.0) = +0.979$ ($K(0.95) = -0.0484$, $K(1) = 0$).
- Because $\max_{y \in [a,1]} J(y) = 1.0352$ and $J(1) = 0.9793$, Motion 2 ($J(c_j) \le e_2$) loses **all** ability to bound $c_j$ away from $1$ as soon as $e_2 \ge 0.979$! Keeping $|K(c_j)| \ge 0.30$ requires $e_2 \le 1.00$ and $c_j \le 0.66$ (in fact $e_2 \le 0.90$ keeps $c_j \le 0.55$, $|K(c_j)| \ge 0.38$).

---

### 1.2 Step-by-Step Non-Effectiveness Ledger

Every non-quantitative step along the proof chain is cataloged below with exact file, section, and line/equation references.

| # | Step & exact citation | Mechanism in existing proof | Why non-effective | Minimum quantitative replacement needed |
|---|---|---|---|---|
| **L1** | **Global compactness & marginal convergence** (`LIMIT.md` §1, lines 17–24; `LOWER-AUDIT.md` §1) | Extracts weakly convergent subsequences of $(F_k, M_k)$ on $[0, R_0] \cup \{H\}$ using `RATE.md` §1 ($T_k \le R_0 = 10H/11$, $p_k \ge 1/121$, $b_k \le 120$), adverse-loss semicontinuity, and `CLASSIFICATION.md` + `FAMILY.md` uniqueness. Explicitly states: *"No convergence rate for the marginals, convergence of $T_k$, or absence of vanishing outlier atoms is presumed."* | Pure compactness + contradiction; yields zero rates for $\|F_k - F\|_\infty$, $T_k - 1$, $\|Q_k - Q\|_{W_1}$, or $\|{\rm CDF}(Q_k) - {\rm CDF}(Q)\|_\infty$. Also `gamma_k -> Gamma` uses `ER-MESH.md` §4 (`O(1/k)` with uncomputed $O(k^{-2})$ constant $C_2$). | (a) Explicit finite-$k$ upper bound $\gamma_k \le \Gamma + \delta_k$ (e.g., explicit $C_2$ in `ER-MESH` eq. (3)); (b) quantitative stability of Bellam minimizer giving $\|F_k - F\|_\infty$, $|T_k - 1|$, $\|{\rm CDF}(Q_k) - {\rm CDF}(Q)\|_\infty$ in terms of $\delta_k$ (see §2 below). |
| **L2** | **Uniform constants of `RATE.md` §1 vs. limiting values** (`LIMIT.md` §1 line 17, §2 lines 32, 41, §4 line 102; `RATE.md` §1 eq. (1)) | Uses $\alpha = 1/11$ (from a 2×2 test pair), giving $T_k \le 10H/11$, $G_k(0) \ge 1/11$, contraction norm $\le 10/11$ ($11\times$ amplification), $b_k \le 120$ ($45\times$ above $b = 2.654$), and $R_0 = 1.9271$ (where $dN' = 0.01289$, $30.5\times$ below $d(1)N'(1) = 0.3938$). | Explicit, valid for all $k \ge 2$, but catastrophically loose unless replaced by localized bounds from L1 (e.g., $T_k \le 1.05$, $F_k(0) \ge 0.50$, $b_k \le 3.5$). | Localized bounds from L1 (costs additional $k$ to enter the local neighborhood of $(F, Q, T=1)$). |
| **L3** | **Gap area & $\mathcal{R}_k \to 0$** (`LIMIT.md` §2 line 32, §3 eq. (2), line 80) | Dominated convergence gives $\int_0^H (G_k - F_k) \to 0$; boundedness of $J_k$ and $\gamma_k \to g$ give $\mathcal{R}_k \to 0$. | Uses `DCT` with no rate on $\int (G_k - F_k)$ and uncomputed `sup |J_k|` (with $b_k \le 120$, $|J_k| \sim 10^3$; at limit $|J| \le 16.8$). | Effective $\int_0^{R_0} (G_k - F_k) \le \eta_k$ from L1 (plus explicit bound on $\|J_k\|_\infty$). |
| **L4** | **Vanishing hole diameter $L_k = \max(r - l) \to 0$** (`LIMIT.md` §4 line 92) | Proof by contradiction: assumes a subsequence has a hole containing $[u, v]$ with $u > 0$, uses $G_k' \ge 1/(11H)$ to place $[u, v] \subset [a, 1]$, and gets $\mathcal{R}_k \ge c > 0$, contradicting $\mathcal{R}_k \to 0$. | Pure contradiction; gives **zero** bound on $L_k$ in terms of $\mathcal{R}_k$ or $\delta_k$! Even made effective directly from $\mathcal{R}_k$: the high term alone gives $\sum_{\text{hole}} \bar f d_l N_k'(l) V \le \mathcal{R}_k$, hence $\bar f d_l N_k'(l) L_h^2 / 2 \le \mathcal{R}_k \implies L_h = O(\sqrt{\mathcal{R}_k})$ (which only becomes $O(k^{-1/2})$ *after* L3 gives $\int(G_k - F_k) = O(1/k)$, whereas `BRIDGE.md` bypasses $J_k$ — see §2!). | Explicit bound on $L_k$ from either (i) `LIMIT` eq. (2) + §6 (circular with $o(1)$ absorption!) or (ii) `BRIDGE.md` §3–§6 (see §2: gives $L_h = O(k^{-1/2})$ with large constants). |
| **L5** | **Crossing-hole absorption** (`LIMIT.md` §4 lines 94–106, eq. (104)) | For $l < \ell_k < r$, assumes $L = o(1)$ and $l$ bounded away from $0$, gets debit $\ge -O(L^2)$ and slack $1 - \widetilde N(H) \ge c_4 L$, requiring $c_4 E_k(H) L > C_{\mathrm{deb}} L^2$. | Qualitative $c_0, c_1, c_2, c_3, c_4$ and $O(L^2)$ constant. Numerically (`check_effective_k1.py`): tight $E(H) c_4 \approx 0.001884$ vs. $C_{\mathrm{deb}} \approx 2.375$, requiring **$L < 0.00079$** (`RATE.md` $1/11$ factor: **$L < 0.00012$**)! | Effective $L_k < 0.00079$ (or much sharper analysis of the crossing hole using `G^+` directly, avoiding the lossy `1/E(H)^2` lower bound on $e(H)$). |
| **L6** | **Local active hole debit & `o(1) L^2` absorption** (`LIMIT.md` §5 eqs. (3)–(7), §6 lines 173–190) | Replaces $J_k(s)$ on $(l, r)$ by $J_k(l) + o(1)$ and expands to $O(L^3)$ using $\mathrm{Lip}(N') \approx 78.4$ (on $[a, 1]$). Absorbs $o(1) L^2$ against $c_5 = \frac{1}{2}\min(d N', J/2 + d N')$ ($0.197$ on $[a, 1]$, **$0.00645$ on $[a, R_0]$**!). | Even the $O(L^3)$ high-term remainder alone has coefficient $\frac{1}{2}\mathrm{Lip}(N') d_l \approx 77.8$ vs. $d_l N'(l) = 0.394$ on $[a, 1]$ (requiring $L < 0.0051$), or vs. $0.0129$ at $R_0$ (requiring $L < 0.00017$); the optional exact sharpening in `LOWER-AUDIT.md` lines 68–78 removes the $O(L)$ relative error in (3) and (5), leaving only $\mathrm{Lip}(N')$ and oscillation of $J_k$. | Effective bound on $\mathrm{osc}_{L_k}(J_k)$ and $L_k$ (and using `LOWER-AUDIT.md` exact hole identities). |
| **C1** | **Minimum buyer value $b_k$, no cost in $(0, b_k)$, and $F_k(0) \to p$** (`CONTACT.md` §1 line 13; `CONTACT-AUDIT.md` §1 line 9) | Uses $E_{F_k}(b_k) \ge \lambda_k m_{F_k} / g_k$ plus `SUPPORT.md` §3 collapse to zero and `ADJACENT.md` exact support size $k$, implying $c_1 \ge b_k$ and hence $F_k(0) \to p$, $F_k \to F$ uniformly, and $\max_{i \ge 1} u_i \to 0$. | **`[OBSTRUCTION]` (subtle gap in citing `RATE.md` alone!):** `RATE.md` §1 eq. (1) bounds $T_k - m_k \ge \lambda_k$ (an *upper* bound on $m_k$), **not** a positive lower bound on $m_k$! The positive lower bound on $m_{F_k}$ comes from $F_k \Rightarrow F$ ($m_{F_k} \to m = 0.28290$). Note: $L(0, v) \le (1 - F_k(0))(m_k + E_k(v))$ proves $1 - F_k(0) \ge \lambda_k$, which still allows $m_k$ tiny if mass piles near $0+$; quantitative L1 rules that out via $K(t) \approx 0.7254\,t$ on $[0, \ell]$. Once $m_{F_k} \ge m - \eta_m$, $b_k \ge \ell_k = \lambda_k m_{F_k} / (g_k F_k(b_k-)) \ge \ell - O(\eta_m + \delta_k)$ (note: $E(s) \le F(b_k-) s$ holds because $c_1 \ge b_k$? **Circularity check:** no — collapse works at $b_k$ *before* knowing $c_1 \ge b_k$, using $E_{F_k}(b_k) \le b_k$ which only gives $b_k \ge \lambda_k m_k / g_k = p\ell \approx 0.0701$, **Wait!!** $E_{F_k}(b_k) \le F_k(b_k-) b_k$ IS true for every seller because $F_k$ is nondecreasing! So $b_k \ge \lambda_k m_k / (g_k F_k(b_k-)) \ge \ell_k$ holds non-circularly once $F_k(b_k-) \le p + o(1)$! Wait: if you only know $F_k(b_k-) \le 1$, you only get $b_k \ge p\ell = 0.0701$, which still lies in $(0, a)$ where $K(0.0701) = 0.0509 > 0$!). | Explicit lower bound on $m_{F_k}$ from L1 (giving $b_k \ge 0.0701$ immediately, or $\ge 0.120$ once $F_k(b_k-) \le 0.58$). |
| **C2** | **Picard contraction & derivative convergence** (`CONTACT.md` §2 eqs. (1)–(2), lines 27–37) | Solves raw equation $E_X P = g_k E_X - \lambda_k m_X + \sum_{z_i < v} u_i(v - z_i) P(t_i(v))$ with $\alpha_k = \max_{i \ge 1} u_i / P_{i-1} = o(1)$, contraction factor $1 - X(0)$, and gets $\|P - N\|_\infty = o(1)$, $\|P' - N'\|_{L^\infty([\ell_X \vee \ell, R_0])} = o(1)$, $\|J_{k,P} - J\|_{L^1([0, R_0])} = o(1)$, and $P' > 0$ a.e. above $\ell_X$ (proving $P = P_{\mathrm{can}}$). | Zero explicit rates; also **huge amplification constants** (see §1.3 below!): $1/(p E(\ell)) = 25.3$ (or $157$ under `RATE.md`), $\lambda H / (p E(\ell)) = 6.01$, and $1/E(a) = 13.16$, yielding $\|P' - N'\|_{L^\infty} \gtrsim 169 \|X - F\|_\infty + 9.3 \alpha_k$ (+ $Q_k$-error terms)! | Quantitative bounds on $\|X - F\|_\infty$, $\alpha_k$, $|g_k - g|$, and $|\ell_X - \ell|$ small enough that (i) $P' > 0$ a.e. on $[\ell_X, R_0]$, and (ii) $\|J_{k,P} - J\|_{L^1}$, $\|P' - N'\|_{L^\infty}$ clear the thresholds in C3–C4. |
| **C3** | **Low-hole deletion** (`CONTACT.md` §3 lines 69–77) | Fixes $\tau \in (\ell, a)$, deletes holes with $l < \tau$, gets debit per unit mass $\ge \int_0^c J_{k,P} \ge p^{-1} K(c) - \|J_{k,P} - J\|_{L^1([0, c])}$. | Qualitative $\tau < a$ and qualitative $L^1$ convergence. Note $K(t) \approx 7.695 (a - t)$ near $a$, while $J$ jumps by **$18.085$** at $\ell$ (so activation mismatch alone adds $18.085 |\ell_X - \ell|$ to $\|J_{k,P} - J\|_{L^1}$!). At $\tau = 0.130$ ($a - \tau = 0.00473$), $K(\tau) = 0.03816$, so $\|J_{k,P} - J\|_{L^1([0, 0.130])} < 0.0677$ is needed (forcing $|\ell_X - \ell| < 0.00374$ even before $P' - N'$ error!). Note: proving $c_1 \to a$ uniformly requires taking $\tau = a - \varepsilon$ with $\varepsilon \to 0$, sending $K(\tau) \to 0$! | Effective $\varepsilon_k$ such that $\|J_{k,P} - J\|_{L^1([0, a - \varepsilon_k])} < p^{-1} K(a - \varepsilon_k)$ with $a - \varepsilon_k > \ell$ (even just fixing $\tau = 0.130$ suffices for `CONTACT` if we don't need $c_1 \to a$, only $c_1 \ge 0.130 > \ell$ — wait: `THEOREM.md` §2 only needs $c_1 > a - \varepsilon > \ell$!). |
| **C4** | **Retained-hole local estimate** (`CONTACT.md` §4 lines 81–119) | Bounds cell debit by $[J(l) + d_l N'(l)] A_* + d_l N'(l) S_* - \eta_{\mathrm{ret}} S_*$, where $\eta_{\mathrm{ret}}$ absorbs: (i) $\|J_{k,P} - J\|_{L^\infty([\tau, R_0])} + \mathrm{osc}_{L_k}(J)$, (ii) high-term $2 d_l \|P' - N'\|_{L^\infty} + d_l \mathrm{osc}_{L_k}(N') + O(L_k)$, and (iii) low-term `T'(x)` error $\le b_k [\|P'\|_\infty (H-a)\beta_i + (H-a)(2\|P' - N'\|_{L^\infty} + \mathrm{osc}_{L_k}(N') + \beta_i \|P'\|_\infty)]$. | Qualitative $o(1) S_*$ vs. $\min_{[\tau, R_0]} \{d_l N'(l),\, J(l) + 2 d_l N'(l)\}$. **Severe bottleneck at $R_0$:** $\min_{[\tau, R_0]} d_l N'(l) = \mathbf{0.012891}$ (at $R_0 = 1.9271$), while the low-term coefficient on $\|P' - N'\|_{L^\infty}$ is $2 b_k (H - a) \approx \mathbf{10.54}$ (limiting $b = 2.654$) or **$\mathbf{476}$** (`RATE.md` $b_k \le 120$)! Thus **$\|P' - N'\|_{L^\infty} < 0.00122$** (limiting $b$) or **$< 2.7 \times 10^{-5}$** (`RATE.md`)! (Tightening $T_k \le 1.05$ raises $d N'$ to $\approx 0.33$, relaxing the threshold to $< 0.031$!) | Quantitative C2 bound + L4 hole-diameter bound $L_k$ (note $\mathrm{osc}_{L_k}(N') \le 78.4 L_k$ near $a$, requiring $L_k < 0.01289 / (2.654 \cdot 1.985 \cdot 78.4) = \mathbf{3.1 \times 10^{-5}}$ if using the global $\max |N''|$ on $[a, R_0]$, or $< 0.0013$ if using local $N''(s)$!). |
| **C5** | **Uniform $k_0$ via contradiction** (`CONTACT.md` §5 line 125) | *"If no common $k_0$ existed, one could choose a sequence of increasing $k$ and violating attaining pairs, contradicting the proof."* | Pure sequential contradiction. | Automatically eliminated once L1–C4 are explicit functions of $k$ alone. |
| **T1** | **Motions 1 & 2 localization to $y_*$** (`THEOREM.md` §2 eqs. (2)–(3), lines 33–66) | Assumes violating drop $B_{j-1} > B_j$ ($2 \le j \le n$), takes subsequence $c_{j-1} \to x$, $c_j \to y$, moves $c_{j-1}$ right / $c_j$ left by tiny $t$, gets $J(c_{j-1}) \ge -e_1$ and $J(c_j) \le +e_2$, forces $x = y = y_*$ (`J(y_*) = 0`, `K(y_*) = -0.4565`). | Requires `CONTACT.md` first ($k \ge k_0$); uniform `o(1)` over all $t$ uses sequential contradiction (line 43: *"otherwise take a violating subsequence of choices"*). Notice the exact finite-$k$ `PROJECTION_AND_VARIATION.md` eq. (14) makes the $t$-uniformity trivial: pick $t$ small enough that $\|X_t - F_k\|_\infty \le u_i / 100$ (or simply note $X_t - F_k$ changes by $u_i$ on an interval of length $t$, so $\|E_{X_t} - E_{F_k}\|_\infty \le u_i t$, giving an **explicit** $O(u_i t)$ perturbation of $P_t$!). **Key quantitative fact:** because $\max_{y \in [a,1]} J(y) = 1.0352$ and $J(1) = 0.9793$, we need **$e_2 < 0.90$** (to keep $c_j \le 0.55$, $|K(c_j)| \ge 0.38$) and **$e_1 < 3.0$** (to keep $c_{j-1} \ge 0.22$, though Motion 3 only needs $c_j$!). | Explicit $e_1, e_2$ from C2 evaluated on $[a - \varepsilon, R_0]$: $e_i \le \|J_{k,P} - J\|_{L^\infty([a-\varepsilon, R_0])} + b_k(H-a)(2\|P' - N'\|_{L^\infty} + \mathrm{Lip}(N')(H-a)\beta_i + \beta_i \|P'\|_\infty)$. Once $e_2 \le 0.90$ (easily implied by C4!), $c_j \le 0.55$, and $e_1 \le 2.0$ gives $c_{j-1} \ge 0.25$ (so $c_j > c_{j-1} \ge 0.25$, $|K(c_j)| \ge 0.40$!). |
| **T2** | **Motion 3 one-sided rescaling** (`THEOREM.md` §3 eq. (4), lines 70–93; `PROJECTION_AND_VARIATION.md` eq. (15)) | Scales $P_i \mapsto (1-t) P_i$ ($0 \le i < j$), gets $K_{P_t}(c_j) \ge -e_3$ where $e_3 = C \sum_{1 \le i < j} u_i \beta_i + C(\beta_j + t + u_j)$ (with `C = Lip(P) * Z_2(a)`). Contradicts $K(y_*) = -0.4565 < 0$. | Non-effective `o(t)` terms, uncomputed `Lip(P)` and $Z_2$, uncomputed $L^1$ error $\|F_k J_{k,P} - F J\|_{L^1([0, c_j])}$, and sequential `t`-limit. Notice in exact eq. (15), Term 1 ($\sum_{i < j} f_i \int T_{P_t}(c_i, v, \beta_i)\,dM_k$) is **$\ge 0$**, so dropping it *improves* the lower bound on RHS (only Terms 2 and 3 have negative sign!). | Effective bounds on $\beta_j, u_j$, $\|P'\|_\infty$, $b_k$, $\|F_k J_{k,P} - F J\|_{L^1([0, c_j])}$, and $c_j$ localization from T1. **Crucial:** see §1.4 below for the $j = 2$ plateau! |
| **T3** | **Endpoint identification ($T_k \to 1$, $a_k \to a < c_1$, $HF_k(0) > H - T_k$)** (`THEOREM.md` §4 line 97) | Uses weak convergence to pick nodes near $s \in (a, 1)$ so $H - T_k \to H - 1$ and $HF_k(0) \to Hp = 1.1958 > H - 1 = 1.1198$ (gap $0.0760$). | Non-effective threshold for $HF_k(0) > H - T_k$ (needs $|H - T_k - (H - 1)| + H|F_k(0) - p| < 0.0760$, modest once L1 holds!). | Explicit $|T_k - 1|$ and $|F_k(0) - p|$ from L1 (and `a_k > 0`, `c_1 > a_k` follow immediately). |

### 1.3 Why `CONTACT.md` §2 Picard Derivative Amplification Explodes `[HEURISTIC ESTIMATE — NOT PROOF]`

In [CONTACT.md](../../../continuous/rate/CONTACT.md) §2 (lines 29–36), testing $N$ inside the raw operator with contraction norm $\le 1 - X(0)$ gives:
- Sup-norm amplification: $\frac{1}{X(0)} \approx \mathbf{1.773}$ (limiting $p = 0.5641$) vs. $\mathbf{11.00}$ (`RATE.md` $G_k(0) \ge 1/11$).
- Denominator $1/E(\ell) = \mathbf{14.273}$ and $1/E(a) = \mathbf{13.157}$.
- In the raw residual, $\lambda |m_X - m| / E(\ell)$ contributes $\frac{\lambda H}{p E(\ell)} \|X - F\|_\infty \approx \mathbf{6.01}\,\|X - F\|_\infty$ (using $|m_X - m| \le H\|X - F\|_\infty$, or $\approx 2.83$ on $[0, 1]$). Combined with the other forcing terms and $1/p = 1.773$, the coefficient of $\|X - F\|_\infty$ in $\|P - N\|_\infty$ is **$\gtrsim 15.6$** (tight) to **$\gtrsim 157$** (`RATE.md`).
- In the differentiated equation $E_X P' = (g_k - P) X + \sum u_i [P(t_i) - (v - z_i) \beta_i P'(t_i)]$, dividing by $E_X(a) \approx 0.07601$ yields:
  $$\|P' - N'\|_{L^\infty([a, R_0])} \;\gtrsim\; \mathbf{169}\,\|X - F\|_\infty + \mathbf{9.3}\,\alpha_k + (\text{activation mismatch } |\ell_X - \ell| \text{ term}).$$
  *(Note: near $a$, the `O(alpha)` term in eq. (35) is bounded by $(1 - X(0))\,\|P'\|_\infty\,\alpha_k \approx 0.436 \times 6.454\,\alpha_k = 2.81\,\alpha_k$, plus the cutoff shift $N(t_i) - N(z_i)$ and $\|P - N\|_\infty / E(a)$ amplification from $\alpha_k$.)*
- Wait: **is the $169$ factor real or just a crude sup bound?** In reality, on a bellam staircase (`ER-MESH` / `SECOND-ORDER`), $E_X(s)$ is only $0.076$ at $s = a$ and rises to $0.717$ at $s = 1$ (and $1.84$ at $H$). At $s = R_0$ (where $dN' = 0.01289$ is smallest!), $E(R_0) = 1.644$ is $21.6\times$ larger than $E(a)$! So a *weighted* $E_X(s)|P'(s) - N'(s)|$ estimate could gain a factor of $\sim 10\text{–}20\times$ at $R_0$ — a worthwhile optimization, though still leaving `C2` dependent on $\|X - F\|_\infty = O(k^{-1/2})$ and $\alpha_k = O(k^{-1/2})$ (see §2–§3).

### 1.4 Dissection of the `j = 2` ~55% Plateau (`WAVE2_FINDINGS.md` §4) and Candidate A's Eq. (15)

In [WAVE2_FINDINGS.md](../../breaker/WAVE2_FINDINGS.md) §4 (lines 105–127), exact `Fraction` evaluation of `PROJECTION_AND_VARIATION.md` eq. (15) on the optimal staircases $k = 3,\dots,8$ (and floats for $k = 9, 10$) found:
- $|{\rm RHS}_r / {\rm LHS}|$ at $j = 2$: `0.796` ($k=3$), `0.625` ($k=4$), `0.571` ($k=5$), **`0.554` ($k=6$), `0.551` ($k=7$), `0.553` ($k=8$)**, `0.556` ($k=9$), `0.560` ($k=10$).
- $P'(c_1+)$ (in $H=1$ units) grew almost linearly: `1.07` ($k=3$) $\to$ `2.91` ($k=8$) $\to$ `3.68` ($k=10$).

**What is actually happening mathematically (`[PROVED]` mechanism + `[HEURISTIC ESTIMATE — NOT PROOF]` numbers)?**
1. **Why $P'(c_1+)$ grows from $1.07$ to $3.68$:** It is *not* diverging! On the continuous Bellam limit in $H=1$ units, $N'(a+) = \lambda m / (p a^2) = \mathbf{11.6242}$ (with $a/H = 0.06356$). At $k = 8$, the optimal staircase has $a_8 = 0.08332$ and $c_1 = 0.12696$ (roughly $2\times$ above $a/H$), so $P'(c_1+) \approx 2.91$ is simply climbing smoothly toward the finite ceiling $N'(a+) = 11.624$ like $1/(a/H + O(1/k))^2$!
2. **Why $|{\rm RHS}_r / {\rm LHS}|$ hits a $\sim 55\%$ plateau at $k = 6\text{–}10$:** At $k = 8$ ($H = 1$ units), $c_2 = 0.17921$, which corresponds to $T = 1$ price $c_2 H = 0.37989$ — sitting **right on top of $y_* = 0.35683$** (the global minimum of $K$, where $K(y_*)/H = -0.21534$; actual $K_P(c_2) = -0.24250$). Thus $|{\rm LHS}| = |K_P(c_2)|$ happens to reach its maximum near $k = 8$ while $P'(c_1+)$ is only $\sim 25\%$ of $N'(a+)$, creating the temporary $55\%$ trough!
3. **True asymptotic limit at $j = 2$ as $k \to \infty$ (scaling BOTH numerator and denominator as $O(1/k)$):**
   At $j = 2$ with $a_k < c_1 < c_2$ and $c_1 - a_k = \Delta_1$, $c_2 - c_1 = \Delta_2$ (both $O(1/k)$):
   - **LHS:** Since $K(a) = 0$ and $K'(a+) = F(a) J(a) = -7.69522$, ignoring the $O(1/k)$ prefix shift $K_{P_k}(a_k)$ gives:
     $$K_{P_k}(c_2) \approx F(a) J(a)\,(\Delta_1 + \Delta_2) = -7.69522\,(\Delta_1 + \Delta_2).$$
   - **RHS of eq. (15):** Term 1 is $+f_1 \int T_P(c_1, v, \beta_1)\,dM_k = O(f_1 \beta_1) = O(1/k^2)$ (vanishes relative to $O(1/k)$!). Term 2 is $-F_1 \int T_P(c_2, v, \beta_2)\,dM_k \approx -f(a) Z_2(a) N'(a+)\,\Delta_2$. Term 3 is $-f_2 (1 + \beta_2) \int_{v > c_2} (v - c_2)^2 P'(t_2(v))\,dM_k \approx -f(a) Z_2(a) N'(a+)\,\Delta_2$. Summing gives:
     $${\rm RHS}_r \approx -2 f(a) Z_2(a) N'(a+)\,\Delta_2 = -13.48420\,\Delta_2.$$
   - **Exact limiting ratio (modulo the $O(1/k)$ shift $K_{P_k}(a_k)$):**
     $$\frac{|{\rm RHS}_r|}{|{\rm LHS}|} \;\longrightarrow\; \frac{2 f(a) Z_2(a) N'(a+)}{|F(a) J(a)|} \cdot \frac{\Delta_2}{\Delta_1 + \Delta_2} = \mathbf{1.75228} \cdot \frac{\Delta_2}{\Delta_1 + \Delta_2}.$$
     - For the **equal-load staircase** ($\Delta_1 / \Delta_2 \to 1$): the ratio converges to **$0.87614$** (root-only $v = 1$: $0.79799$)! (Note: the separate $O(1/n)$ shift $K_{P_n}(a_n)$ from $P_n - N_{\theta_n}, D_n - D, Y_n - Y$ also enters at $O(1/n)$; e.g., the $-w\,dP_n'$ term alone shifts $K_{P_n}(a_n)$ by roughly $+0.032/n$ vs. $-9.047/n$, so we flag the exact $O(1/n)$ limit including $dD_n, dY_n$ as not computed here.)
     - **CRITICAL `[OBSTRUCTION]` FOR CANDIDATE A (`\Delta_1 << \Delta_2`):** Whenever $\Delta_1 / \Delta_2 < 0.75228$, we have $1.75228 \cdot \frac{\Delta_2}{\Delta_1 + \Delta_2} > 1$ (reaching **$1.75228 > 1$** as $\Delta_1/\Delta_2 \to 0$)! Therefore **eq. (15) at $j = 2$ does NOT forbid a strict drop $B_1 > B_2$ directly** unless $\Delta_1/\Delta_2$ is bounded below (or unless Motion 1 eliminates $c_1 < y_* - \varepsilon$ first, as [THEOREM.md](../../../continuous/rate/THEOREM.md) §2 does!). Note that $2 f(a) Z_2(a) N'(a+) > |F(a) J(a)|$ is *forced* by strict positivity of $A(a) = f(a)[J(a) + 2 N'(a+) Z_2(a)/(H-a)] > 0$ in `ER-MESH` eq. (1)!

*(Quick table from our continuous equal-load probe in `H = 1` units, root-only, confirming the climb past the 55% trough: $k=20$: $c_1=0.0792$, $P'(c_1+)=7.51$, ratio $0.491$; $k=40$: $P'=9.34$, ratio $0.627$; $k=80$: $P'=10.42$, ratio $0.707$; $k=160$: $P'=11.01$, ratio $0.751$; $k=320$: $P'=11.31$, ratio $0.774$; $k=640$: $P'=11.47$, ratio $0.786 \to 0.798$ root-only / $0.876$ full.)*

---

## 2. Explicit Quantitative Test of the Bridge Route (`BRIDGE.md` + $\gamma_k - \Gamma = O(1/k)$)

### 2.1 Existing Global Certificate Margins (Replayed via Repo Integer Checkers)

Running `verify_projected.check` and `verify_S.check` inside [check_effective_k1.py](check_effective_k1.py) gives exact per-band margins (`[PROVED]` integer replay):

| Certificate & band | $\mu_0$ | $\varepsilon$ | Min strict margin | Where attained |
|---|---:|---:|---:|---|
| `PROJECTED` $[20, 24]$ | $0.60$ | $0.03$ | `0.011009511` | $U = 24.0000$ |
| **`PROJECTED` $[24, 29]$** *(contains Bellam $S = 26.219$!)* | **$0.70$** | **$0.03$** | **`0.006415521`** | $U = 25.0000$ |
| `PROJECTED` $[29, 30]$ | $0.80$ | $0.01$ | **`0.005183626`** | $U = 29.0625$ |
| `PROJECTED` $[30, 32]$ | $0.80$ | $0$ | `0.005716637` | $U = 30.0714$ |
| `PROJECTED` $[32, 36]$ | $0.90$ | $0$ | `0.016549348` | $U = 32.2500$ |
| `PROJECTED` $[36, 42]$ | $1.00$ | $0$ | `0.085090612` | $U = 36.6000$ |
| `PROJECTED` $[42, 48]$ | $1.15$ | $0$ | `0.287764661` | $U = 43.0000$ |
| `PROJECTED` $[48, 54]$ | $1.30$ | $0$ | `0.600978770` | $U = 49.0000$ |
| `S_data` $[54, 1200]$ | — | $0$ | `0.062114217` | $[54.25, 55.25]$ |

**Continuous Bellam in `BRIDGE.md` level coordinates ($m = A = \Gamma/(1 - \Gamma) = 4.03787817$):**
$A_0 = 501/124 = 4.04032258$ ($A_0 - A = \mathbf{0.00244441}$), $A_+ = 4.05$ ($A_+ - A = \mathbf{0.01212183}$), scale $A/m_T = 14.273106$, $H = 30.256640$, $T = 14.273106$, $z_a = E(a) = 1.084842$, $z_t = E(T) = 10.235228$, **$S = H - A = 26.218762 \in [24, 29]$**, $p = P(1) = H p_T - 1 = 16.068377$, $G(1) = 9.150385$, $k_{\mathrm{br}} = G(1)/p = 0.569465$, $e^{k_{\mathrm{br}}} = 1.767322$, $\beta = G(1)/(1 + p) = 0.536102$, $\mu_* = (1 + G(1)/(1 + p))/A = 0.380423$. Cross-check: $J_{\mathrm{bar}} = 7.49320274$ vs. $H/A = 7.49320278$ (error $-3.3 \times 10^{-8}$).

### 2.2 Exact Finite-$k$ Modification of `BRIDGE.md` Eqs. (2), (4), (11), (12) `[PROVED]`

Suppose an attaining $k$-cost pair $(F_k, M_k)$ has $\gamma_k = \Gamma + \delta$ ($\delta > 0$, e.g., $\delta \le C_{\mathrm{ER}}/k + O(k^{-2}) \approx 0.14065/k + O(k^{-2})$). Set $\lambda_k = 1 - \gamma_k$ and $A_k = \gamma_k / \lambda_k > A$, and scale so $m_k = \mathbf{E} C_k = A_k$ (so activation is at level $1$ and $S = H - A_k$).

1. **First hurdle — $A_k \le A_0$ fails for small $k$!**
   Since $A_k - A = \delta / (\lambda \lambda_k) \approx 25.38\,\delta \approx 3.570/k$:
   - Reusing `projected.json` and `S_data.json` verbatim requires $A_k \le A_0 = 501/124$, i.e., **$\delta \le 0.00009627 \iff k \ge 1{,}461$** (exact for $\delta = C_{\mathrm{ER}}/k$; note that an explicit finite-$k$ upper bound $\gamma_k \le \Gamma + C_{\mathrm{ER}}/(k-1) + C_2/k^2$ pushes this even higher!).
   - Reusing `BRIDGE.md` eq. (10) / `S54.md` with $A_+ = 4.05$ requires **$k \ge 295$** (note `18 * 4.05^3 = 1195.74 < 1200`, so the analytic tail $S \ge 1200$ still holds verbatim at $A_+ = 4.05$!).

2. **Exact slack in `BRIDGE.md` eq. (2) + eq. (4):**
   The attaining pair satisfies $J_{\mathrm{bar}} - \int_1^t B_*(z) D(z)\,dz \ge H / A_k = 1 + S / A_k$. The projected seller $\bar F_k$ has mean $\bar m = A_k - \Delta$ ($\Delta \ge 0$), and as an unrestricted seller its canonical prefix at target $\Gamma$ activates at $c = \bar m / A = (A_k - \Delta)/A$ and gives $\int_c^S G(z) D_c(z)\,dz \le \bar H / A = (H - \Delta)/A$. Notice **`c` can exceed `1` when $\Delta < A_k - A$!** Splitting both cases:
   - **Case $c \le 1$ ($\Delta \ge A_k - A$):** `BRIDGE.md` §4 applies verbatim:
     $$J_{\mathrm{bar}} \le \frac{H - \Delta}{A} - \frac{\Delta - (A_k - A)}{A}\frac{G(1)}{1 + p} = \frac{H}{A} - \mu_* \Delta + \frac{G(1)}{A(1 + p)}(A_k - A).$$
   - **Case $c > 1$ ($0 \le \Delta < A_k - A$):** Since $D_c(z) = D(z) + \frac{\bar x(z)}{z^2}\int_1^c \frac{ds}{\bar x(s)} \ge D(z)$ on $[c, S]$ and $G(z) D(z) \le G(1)/z \le G(1)$ on $[1, c]$, we get $\int_1^c G D \le G(1)(c - 1) = \frac{G(1)}{A}(A_k - A - \Delta)$, hence
     $$J_{\mathrm{bar}} \le \frac{H}{A} - \frac{1 + G(1)}{A}\Delta + \frac{G(1)}{A}(A_k - A) \le \frac{H}{A} - \mu_* \Delta + \frac{G(1)}{A}(A_k - A).$$
   Subtracting $H / A_k$ gives the exact non-asymptotic inequality (both cases):
   $$\mu_* \Delta - \int_1^t B_*(z) D(z)\,dz \;\le\; \varepsilon_k^{\mathrm{base}} := H\left(\frac{1}{A} - \frac{1}{A_k}\right) + \frac{G(1)}{A}\cdot\begin{cases} \frac{A_k - A}{1 + p} & (c \le 1), \\ A_k - A & (c > 1). \end{cases} \tag{B4'}$$
   Numerically at continuous Bellam for $\delta = C_{\mathrm{ER}}/k$ (`check_effective_k1.py`):
   - **Case $c \le 1$:** $\varepsilon_k^{\mathrm{base}} \approx (47.10 + 3.37)\,\delta = 50.47\,\delta \approx \mathbf{7.10 / k}$.
   - **Case $c > 1$:** $\varepsilon_k^{\mathrm{base}} \approx (47.10 + 57.51)\,\delta = 104.61\,\delta \approx \mathbf{14.71 / k}$.
   - **For `PROJECTED.md` on $[24, 29]$** (when $\bar m \le A_0$, i.e. $\Delta \ge A_k - A_0$): $\mu_0 \Delta - \int_1^t B_* D \le \varepsilon + S(1/A_0 - 1/A_k) + \mu_0(A_k - A_0)$, where the extra finite-$k$ slack is $\approx \mathbf{8.24 / k}$ (clearing the minimum margin `0.006416` at **$k \ge 1{,}284$**, slightly before $A_k \le A_0$ at $k \ge 1{,}461$!).

   *(Notice: to even apply `PROJECTED.md` in Case $\Delta < A_k - A_0$, we must have $A_k \le A_0$, i.e., $k \ge 1{,}461$ — or re-certify `projected.json` at $A_+ = 4.05$ for $k \ge 295$.)*

### 2.3 Explicit Finite-$k$ Bounds on `(i) Startup Hole L`, `(ii) Ordinary Holes r - l`, and `(iii) ||F_k - F||_infty, ||Q_k - Q||_W1`

#### (i) Startup-hole length $L$ and jump $r$
- **`[OBSTRUCTION]` from `PROJECTED.md` table alone:** On $[24, 29]$ (and $[20, 24]$, $[29, 30]$), the certificate uses fixed $\varepsilon = 0.03$ (resp. $0.03$, $0.01$). Adding fixed $+0.03$ into eq. (12) gives $0.03 - 1.237\,r \ge 0$, which cannot force $r \to 0$ or $L \to 0$!
- **`[PROVED]` at Bellam via `(mu_*, eps_k)` (small-$(r, L)$) + `(0.70, 0.03 + eps_k)` (large-$(r, L)$):**
  Scanning eq. (12) numerically at the continuous Bellam parameters (`S = 26.219`, `p = 16.068`, `k_br = 0.5695`, `check_effective_k1.py` + inline scan):
  - With $\mu_* = 0.3804$ alone (`BRIDGE.md` eq. (4)), eq. (12) turns **strictly positive** for large $(r, L)$ (e.g., $+0.00045$ at $(r, L) = (0.10, 0.45)$, $+0.0702$ at $(0.50, 1.10)$) — so `PROJECTED.md` is genuinely needed to rule out $r \ge 0.09$.
  - With $\mu_{\mathrm{proj}} = 0.70$, eq. (12) is strictly negative everywhere for $(r, L) \ne (0, 0)$ (e.g., $-0.0816$ at $r = 0.10$, $-0.4035$ at $r = 0.50$), killing all $r \ge 0.05$ once $\varepsilon_k < 0.038 - 0.03 = 0.008$.
  - Once pushed into the small-$(r, L)$ regime, the **base** pair $(\mu_*, \varepsilon_k^{\mathrm{base}})$ gives (at $r = 0$):
    $$\varepsilon_k^{\mathrm{base}} - 0.3085\,L^2 \ge 0 \quad\Longrightarrow\quad L \le \frac{4.796}{\sqrt{k}} \quad (\text{in } z\text{-units; } \approx \tfrac{0.536}{\sqrt{k}} \text{ in } T = 1 \text{ units})$$
    (and $r \le \varepsilon_k^{\mathrm{base}} / (\mu_* e^{k_{\mathrm{br}}}) \approx 10.6 / k$ linearly for $r$!). Note the quadratic-in-$r$ term balances $-\mu_* e^{k_{\mathrm{br}}} r$ at $r \approx 0.0084$.
  - **Quantitative threshold (`[HEURISTIC ESTIMATE — NOT PROOF]`):** Just forcing $L < z_a - 1 = 0.0848$ (so the startup hole stays inside $[1, z_a]$) needs **$k \ge 3{,}196$** (with $\mu_* = 0.3804$; or $3{,}019$ with $\mu = 0.70$); forcing $\Delta r_{\mathrm{start}} < 0.005$ (in $T = 1$ units) needs **$k \ge 11{,}500$**. Moreover, turning this into a *proof* requires running a modified `startup_check.cpp` on all 9 bands with $\varepsilon_{\mathrm{extra}} = \varepsilon_k^{\mathrm{base}}$ **excising only a small neighborhood $L \le L_{\max}(k), r \le r_{\max}(k)$** — not yet done!

#### (ii) Ordinary hole diameters $r - l$
- **`[PROVED]` coercivity from `BRIDGE.md` §3 + `LEVEL.md` §4 (assuming startup hole is already excluded or absorbed into $\varepsilon_k$):**
  For any ordinary hole $(a_0, d_0)$ of length $L_h = d_0 - a_0$, `LEVEL.md` §4 proves $\int_{a_0}^{d_0} B_*(z) D(z)\,dz \ge c_{\mathrm{hole}}(a_0)\,L_h^2$, where (when $\bar D$ is nonincreasing, which holds here since $a_0^2 - a_0 \le 2 P(a_0) \approx 31.97$ for all $a_0 \le 6.17$, and for $a_0 \in [6.17, 10.24]$ $\beta_a < 0.20 < 1/2$!) $c_{\mathrm{hole}}(a_0) \ge \frac{1 - \beta_a}{2 d_0^2}$ (actually $\frac{1 - \beta_a}{2} \min D$).
  - At $z_a = 1.085$: $\beta_a = 0.5361$, $D \ge 0.850$, $c_{\mathrm{hole}} = 0.1971 \implies L_h \le 6.00/\sqrt{k}$ ($z$-units), or **$\Delta r_h \le 0.745 / \sqrt{k}$** ($T = 1$ units).
  - Near $z_t = 10.235$: $\beta_a \approx 0.004$, $D \ge 0.0097$, $c_{\mathrm{hole}} = 0.00485 \implies L_h \le 38.3/\sqrt{k}$ ($z$-units), or **$\Delta r_h \le 2.681 / \sqrt{k}$** ($T = 1$ units).
  - **Note the advantage over `LIMIT.md` §6:** `BRIDGE.md` avoids $N_k' - N'$ entirely!
  - **Quantitative threshold (`[HEURISTIC ESTIMATE — NOT PROOF]`):** Getting $\Delta r_h < 0.005$ (needed for `LIMIT` §5's $O(L^3)$ term) requires **$k \ge 22{,}221$** near $a$ and **$k \ge 287{,}432$** near $1$! Getting $\Delta r_h < 0.00079$ (needed for `LIMIT` §4's crossing hole) requires **$k \ge 8.9 \times 10^5$** near $a$ (and $1.15 \times 10^7$ near $1$).
  - **Subtle `[OBSTRUCTION]`:** When a startup hole of size $L = O(\sqrt{\delta})$ *is* present, eq. (12) can have a positive-minus-negative balance, so one must keep **both** the startup-hole negative contribution and the ordinary-hole positive contribution in (B4') together; their sum gives $\Delta r_h = O(\sqrt{\delta})$ with the same $k^{-1/2}$ exponent (not worse), once $L \le L_{\max}(k)$.

#### (iii) $\|F_k - F\|_\infty$ and $\|Q_k - Q\|_{W_1}$ (and $\|{\rm CDF}(Q_k) - {\rm CDF}(Q)\|_\infty$)
- **`[OBSTRUCTION]` — `BRIDGE.md` does NOT bound $\|F_k - F\|_\infty$ or $\|Q_k - Q\|_{W_1}$!**
  Equation (B4') only bounds $\Delta = A_k - \bar m = O(\delta)$ (the distance between $F_k$ and its **own** posting projection $\bar F_k$) — and ordinary hole lengths $O(\sqrt{\delta})$. It says **nothing** about how close the posting seller $\bar F_k$ is to the unique Bellam optimizer $F$, nor how close $Q_k$ is to $Q$!
- **What missing quantitative stability theorems are needed (`[CONDITIONAL]`):**
  1. **Quantitative `POSTING.md` §3–§4 stability (for $\|\bar F_k - F\|_\infty$ and $|T_k - 1|$):**
     Even restricting to the 2-parameter Bellam family (`FAMILY.md` §4 / `DISPLACEMENT.md`), the Hessian $M = \nabla^2 g_{\theta_*}$ has $\lambda_{\min}(M) = 0.05707$, $\lambda_{\max}(M) = 1.3207$ ($\mathrm{cond} = 23.14$), giving $g(\theta) - \Gamma \ge 0.02853\,\|\theta - \theta_*\|^2$ and hence for $\delta = C_{\mathrm{ER}}/k$:
     $$|H_k - H| \le \frac{2.200}{\sqrt{k}}, \qquad |a_k - a| \le \frac{0.551}{\sqrt{k}}.$$
     *(Just enforcing $|a_k - a| < a - \ell = 0.01054$ from `FAMILY.md` alone needs **$k \ge 2{,}736$**; enforcing $|H_k - H| < 0.01$ needs **$k \ge 48{,}383$**!)*
     For arbitrary posting sellers $\bar F_k$ (varying $H$, $T$, and control $\theta(s) \in [0, 1]$), `POSTING.md` §3 only proves a *first-order* directional derivative $\int_0^T \frac{K(t)}{H-t}(\eta - \theta)\,dt \ge 0$. Because $K(t)$ has a **simple zero** at $a$ ($K'(a) = -7.695$) and at $1$ ($K'(1-) = +0.979$), flipping $\theta$ on a strip of width $h$ costs:
     - at switch $a$: $\frac{p |J(a)|}{2(H - a) B}\,h^2 = 0.5411\,h^2 \implies h_a \le 0.510 / \sqrt{k}$ ($h_a < a - \ell$ needs $k \ge 2{,}341$);
     - at top $T = 1$: $\frac{F(1) J(1)}{2(H - 1) B}\,h^2 = 0.1221\,h^2 \implies h_1 \le 1.073 / \sqrt{k}$;
     - at $0$: $\frac{p D(a)}{2 H B}\,h^2 = 0.0478\,h^2 \implies h_0 \le 1.716 / \sqrt{k}$.
     A **fully nonlinear** version of `POSTING.md` §3 (also accounting for the nonlinear perturbation $N_\varepsilon - N$ and joint variation of $(H, T, \theta)$) is **currently missing** from the repository. Best possible scaling even once proved: **$\|F_k - F\|_\infty = O(\sqrt{\delta}) = O(k^{-1/2})$** (with constant $C_F \gtrsim 0.5\text{–}2.2$)!
  2. **Quantitative `CLASSIFICATION.md` §2 stability (for $\|Q_k - Q\|_{W_1}$ and $\|{\rm CDF}(Q_k) - {\rm CDF}(Q)\|_\infty$):**
     This is **missing** from the repository, *though a promising direct route exists (`[CONDITIONAL]`)*: for the padded reserve law $dN_k$, let $\mathcal{D}_k(R) = \int_{[0, R]} E_k\,dQ_k + \int_{(R, T_k]} w_k\,dF_k$ be the adverse loss curve. Since $\mathcal{D}_k(R) - \lambda_k B_k \ge 0$ for all $R$ and its integral against $dN_k$ is $\le (\gamma_k - \Gamma) B_k = O(\delta)$ (by `LIMIT.md` eq. (2)), positivity of $N_k' \ge c > 0$ gives **$\|\mathcal{D}_k - \lambda_k B_k\|_{L^1([\ell_k, T_k])} = O(\delta)$**. Integrating by parts against smooth tests gives $\|Q_k - Q\|_{W_1} = O(\delta + \|F_k - F\|_\infty) = O(k^{-1/2})$.
     - **CRITICAL:** `CONTACT.md` eq. (50) and `THEOREM.md` eq. (2) require **$Y_k(s) = Q_k((s, R_0])$ in CDF sup norm**, *not* $W_1$!
     - Naive $W_1$-to-CDF interpolation against $Q$'s bounded density ($q_Q(a) = 10.334$) degrades the rate to **$\|{\rm CDF}(Q_k) - {\rm CDF}(Q)\|_\infty \le 2\sqrt{q_Q \|Q_k - Q\|_{W_1}} = O(k^{-1/4})$**!
     - A sharper BV/Lipschitz spike bound directly on $\mathcal{D}_k(R) - \lambda_k B_k$ (using $d\mathcal{D}_k = E_k\,dQ_k - w_k\,dF_k$ and bounded jumps $w_k u_i = O(L_k)$) recovers **$\|{\rm CDF}(Q_k) - {\rm CDF}(Q)\|_\infty = O(\sqrt{\delta} + L_k + \|F_k - F\|_\infty) = O(k^{-1/2})$**, with constant $\gtrsim \frac{\sqrt{2 w(a) f(a) \cdot (0.504 / 0.35)}}{E(a)} \approx \mathbf{19.8}$ (because $E(a) = 0.0760$ sits in the denominator!).

*(Summary of scaling: the `BRIDGE.md` + `POSTING.md` + `CLASSIFICATION.md` route hits a fundamental **$O(k^{-1/2})$ floor** — or $O(k^{-1/4})$ with naive $W_1$ interpolation — for $L_k$, $\alpha_k$, $\|F_k - F\|_\infty$, and $\|{\rm CDF}(Q_k) - {\rm CDF}(Q)\|_\infty$!)*

---

## 3. Concrete Quantitative $k_1$ Feasibility Verdict & Order-of-Magnitude Estimates

All thresholds below are **`[HEURISTIC ESTIMATE — NOT PROOF]`** unless marked otherwise, assuming an explicit finite-$k$ upper bound $\gamma_k - \Gamma \le C_{\mathrm{ER}} / k + O(k^{-2}) \approx 0.14065 / k$ is first proved.

| Target / Regime | Dominant requirement | Estimated error scaling | Estimated threshold $k$ |
|---|---|---|---:|
| **Pre-req: `A_k <= 4.05` (`BRIDGE` eq. (10), `S54.md`)** | $\gamma_k \le 4.05/5.05 = 0.801980$ | $3.570 / k \le 0.01212$ | $\mathbf{\ge 295}$ |
| **Pre-req: `A_k <= 501/124` (reuse `projected.json` & `S_data.json`)** | $\gamma_k \le 501/625 = 0.801600$ | $3.570 / k \le 0.002444$ | $\mathbf{\ge 1{,}461}$ |
| **Pre-req: `PROJECTED [24, 29]` slack $<$ min margin** | $8.24 / k < 0.006416$ | $O(1/k)$ | $\mathbf{\ge 1{,}284}$ |
| **`BRIDGE` startup hole $L < z_a - 1$ (at $r = 0$)** | $4.80/\sqrt{k} < 0.0848$ | $O(k^{-1/2})$ | $\mathbf{\ge 3{,}200}$ *(+ modified `startup_check` for $r > 0$!)* |
| **`FAMILY` Hessian $|a_k - a| < a - \ell$** | $0.551/\sqrt{k} < 0.01054$ | $O(k^{-1/2})$ | $\mathbf{\ge 2{,}736}$ *(full $\|\theta - \theta_*\| < 0.01$: $\mathbf{48{,}400}$)* |
| **`POSTING` switch-a $h_a < a - \ell$ (fixed $H, T$)** | $0.510/\sqrt{k} < 0.01054$ | $O(k^{-1/2})$ | $\mathbf{\ge 2{,}341}$ *(nonlinear $(H,T,\theta)$ unproved!)* |
| **`BRIDGE` ordinary hole $\Delta r_h < 0.005$ (at $a$ / near $1$)** | $0.745/\sqrt{k}$ / $2.681/\sqrt{k} < 0.005$ | $O(k^{-1/2})$ | $\mathbf{2.2 \times 10^4}$ / $\mathbf{2.9 \times 10^5}$ |
| **`LIMIT` §4 crossing hole $L < 0.00079$** | $c_4 E(H) L > C_{\mathrm{deb}} L^2$ | $O(k^{-1/2})$ | $\mathbf{4.6 \times 10^5}$–$\mathbf{1.4 \times 10^7}$ *(RATE $1/11$: $\sim 10^8$)* |
| **`CONTACT` §3 low-hole deletion ($\tau = 0.130$, $K(\tau) = 0.0382$)** | $\|J_{k,P} - J\|_{L^1} < 0.0677$ (incl. $18.1 |\ell_X - \ell|$) | $O(k^{-1/2})$ | $\mathbf{10^5\text{–}10^7}$ *(note: $\tau \to a-$ sends $K(\tau) \to 0$!)* |
| **`CONTACT` §4 retained hole — sharpened ($T_k \le 1.05$, $b \le 3.5$)** | $\|P' - N'\|_{L^\infty} < 0.031$, $\|{\rm CDF}(Q_k) - Q\| < 0.1$, $\mathrm{osc}(J) < 0.1$ | $50/\sqrt{k} < 0.031$ *(optimistic)* | **$\mathbf{k_{\mathrm{contact}} \approx 10^6\text{–}10^8}$** |
| **`CONTACT` §4 retained hole — at $R_0 = 10H/11$ ($b \approx 2.654$)** | $10.54 \|P' - N'\|_{L^\infty} < 0.01289 \implies \|P' - N'\| < 0.00122$ | $50/\sqrt{k} < 0.00122$ *(optimistic; $169 C_F$ worse!)* | **$\mathbf{k_{\mathrm{contact}} \approx 10^8\text{–}10^{10}}$** |
| **`CONTACT` §4 — literal `RATE.md` ($b_k \le 120$, $G(0) \ge 1/11$, $R_0$)** | $476 \|P' - N'\|_{L^\infty} < 0.01289 \implies \|P' - N'\| < 2.7 \times 10^{-5}$ | $O(k^{-1/2})$ (or $O(k^{-1/4})$ via $W_1$) | **$\mathbf{k_{\mathrm{contact}} \gtrsim 10^{11}\text{–}10^{13}}$** *(via $W_1$: $\gtrsim 10^{16}$)* |
| **`THEOREM` §3 Motion 3 *only* (if $c_j \approx y_*$, $\alpha = O(1/n)$ given)** | RHS $< |K(y_*)| = 0.4565$ | $1.95/n$ (tight), $14.62/n$ (lit.), $2410/n$ (`RATE`) | $n > 4.3$ (tight), $32.0$ (lit.), $5{,}280$ (`RATE`) |
| **`THEOREM` §§1–3 full non-circular $k_{\mathrm{nodrop}}$** | Requires $k \ge k_{\mathrm{contact}}$ + $e_2 < 0.90$ ($c_j \le 0.55$) | Dominated by `CONTACT` §4 | **$\mathbf{k_{\mathrm{nodrop}} \approx k_{\mathrm{contact}} \approx 10^6\text{–}10^8}$** (sharpened) / **$\mathbf{10^{11}+}$** (literal) |
| **Candidate A direct `j = 2` eq. (15) (no Motion 1)** | $\Delta_1/\Delta_2 > 0.7523$ required asymptotically! | Ratio $\to 0.8761$ (eq.-load) or **$1.7523 > 1$** ($\Delta_1 \ll \Delta_2$) | **`[OBSTRUCTION]` — fails without mesh-ratio bound near $a$!** |

*(Check on `||P' - N'||` in the sharpened row: even if one assumed an **oracle** $O(1/k)$ rate on $\|X - F\|_\infty = 0.5/k$ and $\alpha_k = 0.71/k$, `CONTACT` §4 at $R_0 = 10H/11$ would still need $169 \cdot 0.5 / k < 0.00122 \implies k \gtrsim 7 \times 10^4$ — and we do NOT have $O(1/k)$ before `THEOREM.md`, only $O(k^{-1/2})$!)*

---

### 3.1 Single Dominating Bottleneck Constant

Two coupled bottlenecks dominate $k_1$:
1. **Structural exponent bottleneck (`[OBSTRUCTION]`):** Going from $\gamma_k - \Gamma = O(1/k)$ to marginal/hole closeness via `BRIDGE.md` + `POSTING.md` + `CLASSIFICATION.md` loses a **square root**, giving only **$O(k^{-1/2})$** for $L_k$, $\alpha_k$, $\|F_k - F\|_\infty$, and $\|{\rm CDF}(Q_k) - {\rm CDF}(Q)\|_\infty$ (and $O(k^{-1/4})$ if routed through $W_1$!). Every constant factor $C$ in front of $k^{-1/2}$ gets **squared** into $C^2$ in $k_1$!
2. **Exact numerical bottleneck constant:** **$\|P' - N'\|_{L^\infty([a, R_0])}$ amplified by $1/E(a) = 13.16$ and $1/(p E(\ell)) = 25.30$ ($\gtrsim 169\,\|X - F\|_\infty$), measured against the tiny target $\min_{s \in [\tau, R_0]} d(s) N'(s) = \mathbf{0.012891}$ at $R_0 = 10H/11$** (multiplied by $2 b_k (H - a) = 10.54$ for limiting $b$, or $476$ for `RATE.md` $b_k \le 120$). Even after removing $R_0$ (gaining $30\times$ in $dN'$), the $O(k^{-1/2})$ exponent keeps $k_1 \approx 10^6\text{–}10^8$, and the **missing** nonlinear stability lemmas for `POSTING.md` §3 and `CLASSIFICATION.md` §2 mean even those $10^6\text{–}10^8$ bounds are not yet proved.

*(Secondary bottleneck: the tiny margin $A_0 - A = 0.002444$ forces $k \ge 1{,}461$ before `projected.json` / `S_data.json` can even be invoked verbatim, and the $18.085$ jump of $J$ at $\ell$ amplifies any activation error $|\ell_X - \ell|$ inside `CONTACT.md` §3.)*

---

### 3.2 Strategic Recommendation: (a) vs. (b)

- **Option (a) — Asymptotic-crossover finisher paired with finite CAP certificates: NOT VIABLE with the current proof.** Closing $k = 7,\dots,10^6$ (let alone $10^{11}$) by individual finite-$k$ CAP boxes is computationally out of reach; the gap between $k = 6$ (currently proved) and $k_1 \sim 10^6\text{–}10^{11}$ is 5 to 10 orders of magnitude. (Even a hypothetical $O(k^{-1/2})$ proof without `CONTACT`'s Picard amplification would still sit at $k \gtrsim 2{,}000\text{–}50{,}000$ because of $A_0 - A$, `PROJECTED`'s margin, and `FAMILY`'s Hessian $\lambda_{\min} = 0.057$.)
- **Option (b) — Source of quantitative lemmas feeding Candidates A/B: STRONGLY RECOMMENDED.** Specifically, the following exact non-asymptotic ingredients harvested from this audit are genuinely useful for finite-$k$ proofs (and do **not** suffer from $k^{-1/2}$ amplification):
  1. **Finite-$k$ `BRIDGE.md` inequality (B4')** — gives an exact, non-asymptotic, $P'$-free relation between $\Delta$, ordinary-hole integrals $\int B_* D$, and the excess $\gamma_k - \Gamma$.
  2. **The $L^1$ loss-tightness bound** $\|\mathcal{D}_k - \lambda_k B_k\|_{L^1([\ell_k, T_k])} \le (\gamma_k - \Gamma) B_k / \inf N_k'$ — turns any $O(1/k)$ upper bound into direct quantitative buyer localization.
  3. **Exact finite-$k$ `CONTACT` / `THEOREM` inequalities** (`PROJECTION_AND_VARIATION.md` eqs. (10)–(15)) + the exact hole identities of `LOWER-AUDIT.md` lines 68–78 — eliminating $O(L)$ relative error without needing $L \to 0$.
  4. **The `j = 2` plateau diagnosis (§1.4):** warns Candidate A immediately that eq. (15) at $j = 2$ approaches ratio $0.8761$ (equal-load) and **breaks ($1.7523 > 1$)** if $\Delta_1 / \Delta_2 < 0.7523$, proving that **Motion 1** (or explicit mesh-ratio localization at $c_1, c_2$) is mathematically mandatory!

---

## 4. Reproducibility

Run (pure Python 3.12 stdlib, zero third-party packages):
```sh
python3.12 \
  unified-k/wave3/teamD_effective_and_audit/check_effective_k1.py
```
Note: `check_effective_k1.py` verifies `|C_ER - C_ER_CERT| < 1e-8` and replays all 150 `projected.json.gz` intervals and all 17 `S_data.json.gz` intervals via the repository's integer checkers, while printing floating-point diagnostics of all continuous Bellam and `BRIDGE.md` quantities cited above.
