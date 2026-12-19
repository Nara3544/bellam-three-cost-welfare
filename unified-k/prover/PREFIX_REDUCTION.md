# Prefix Reduction for General Finite-$k$ Sellers ($k \ge 3$)

**Status summary.** Every statement below is labeled explicitly as `[PROVED]`, `[CONDITIONAL]`, `[PARTIAL REDUCTION]`, `[OBSTRUCTION / COUNTEREXAMPLE]`, or `[OPEN]`. Numerical checks are separated from mathematical proofs. Pure-stdlib exact rational checks live in [verify_identities.py](verify_identities.py).

## 0. Model, conventions, and notation

Work in Bellam's independent buyer-offering-with-a-reserve true-welfare model (see [finite-support/THEOREM.md](../../finite-support/THEOREM.md) and [continuous/ADJACENT.md](../../continuous/ADJACENT.md)):

- A seller cost $C \ge 0$ and a buyer value $V \ge 0$ are independent random variables with $\mathbb{E}[V] < \infty$, $|\operatorname{supp}(C)| \le k$ (so $\mathbb{E}[C] < \infty$), and positive first-best welfare $W^* := \mathbb{E}[\max(C, V)] > 0$.
- Given a deterministic reserve $R \ge 0$ and realized value $v \ge 0$, the buyer chooses either to opt out (profit $0$, acceptance probability $0$) or to bid $p \ge R$ maximizing $(v - p) F(p)$, where $F(p) = \Pr(C \le p)$ is the right-continuous seller CDF (the seller accepts a weakly covering bid $C \le p$).
- **Adverse-welfare tie rule:** among profit-maximizing actions, the buyer selects one with the smallest acceptance probability (in particular, opts out whenever maximum profit is $0$, including at $R = v$). Under this rule, write $L_C(R, v) := \mathbb{E}[(v - C)^+] - \mathbb{E}[(v - C)\mathbf{1}_{\{C \le p^*\}}]$ (with $p^* = -\infty$ for opt-out) for the realized welfare loss, $W_R := W^* - \mathbb{E}[L_C(R, V)]$, and
  $$
  \gamma_k := \inf_{|\operatorname{supp}(C)| \le k,\, V} \sup_{R \ge 0} \frac{W_R}{W^*}.
  $$
  (Extension of equal infima to arbitrary well-defined profit-maximizing tie rules follows from the downward perturbation inequality (A) of [finite-support/THEOREM.md](../../finite-support/THEOREM.md), and the upper-bound instance perturbation in [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md), Theorem 4.)
- For a fixed seller with distinct costs $0 = c_0 < c_1 < \cdots < c_{k-1}$, probabilities $f_i = \Pr(C = c_i) > 0$, cumulative probabilities $F_i = \sum_{l=0}^i f_l$, and mean $M = \sum_{i=1}^{k-1} f_i c_i > 0$, define $E(v) := \sum_{i=0}^{k-1} f_i (v - c_i)^+$, $W(v) := M + E(v)$, and for a target welfare ratio $\tau \in (0, 1)$, set
  $$
  \lambda := 1 - \tau \in (0, 1), \qquad K := \frac{\tau}{1 - \tau} = \frac{\tau}{\lambda} \in (0, \infty).
  $$
- For $u > 0$ and $i \in \{1, \dots, k-1\}$ with $c_i < u$, let $I_i(u) \subseteq [0, c_i)$ be the initial interval of reserves $R \in [0, u)$ at which cost $c_i$ is missed under adverse ties, and let $\theta_i(u) := \sup I_i(u) \in [0, c_i]$ ($\theta_i(u) = 0$ if $I_i(u) = \emptyset$). By [finite-support/THEOREM.md](../../finite-support/THEOREM.md) eqs. (B)–(C), define the continuous nondecreasing canonical envelope $N_K$ on $[0, c_{k-1}]$ by $N_K(0) = 0$ and, for $c_j < u \le c_{j+1}$ ($0 \le j \le k-2$),
  $$
  \Psi(u) := 1 - \frac{\lambda W(u)}{E(u)} + \frac{1}{E(u)}\sum_{i=1}^{j} f_i (u - c_i) N_K(\theta_i(u)), \qquad
  N_K(u) := \max\Big\{N_K(c_j),\, \sup_{c_j < t \le u} \Psi(t)\Big\}.
  $$
  Writing $n_K(u) := N_K(u) / \lambda$ and $\psi_K(u) := \Psi(u) / \lambda$ (and extending $n_K(t) := 0$ for $t \le 0$), we have $1/\lambda = K + 1$, so
  $$
  \psi_K(u) = K + \frac{1}{E(u)}\left[\sum_{i=1}^{j} f_i (u - c_i) n_K(\theta_i(u)) - M\right], \qquad
  n_K(u) = \max\Big\{n_K(c_j),\, \sup_{c_j < t \le u} \psi_K(t)\Big\}.
  \tag{1}
  $$
  On $(0, c_1]$, $E(u) = f_0 u$ and the sum is empty, so $n_K(u) = (K - M / (f_0 u))^+$, with activation threshold
  $$
  \ell_C := \frac{M}{f_0 K} > 0.
  $$
  (Note: if $\ell_C \ge c_1$, then $n_K(u) = 0$ on all of $[0, c_1]$ and activation occurs at some point $\ge c_1$.)
- **Canonical test (D)** of [finite-support/THEOREM.md](../../finite-support/THEOREM.md) at target $\lambda = 1 - \tau$:
  $$
  N_K(c_{k-1}) \le 1 \;\;(\Longleftrightarrow\; n_K(c_{k-1}) \le K + 1)
  \quad\text{and}\quad
  \sum_{i=1}^{k-1} f_i (v - c_i) n_K(\theta_i(v)) \le v \quad \forall\, v > c_{k-1}.
  \tag{2}
  $$
- **Hazard-profit coordinates.** Given $0 = c_0 < c_1 < \cdots < c_{k-1} < 1$ and $f_i > 0$ summing to $1$, set $a_i := f_i / F_i \in (0, 1)$ for $1 \le i \le k-1$, $P_0 := 1$, $P_i := \prod_{j=1}^i (1 - a_j)$, $q := P_{k-1} = f_0$, and $Y_i := (1 - c_i) / P_i > 0$. Then $F_i = q / P_i$, $f_i = q a_i / P_i$, $c_i = 1 - P_i Y_i$, and $(1 - c_i) F_i = q Y_i$. The diagonal benchmark odds and ratio are (defined in full in [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md))
  $$
  K_D^{(k)} := \inf_{(a, s) \in (0, 1)^k} \frac{B_k(a, s)}{L_k(a, s)}, \qquad
  \tau_D^{(k)} := \frac{K_D^{(k)}}{1 + K_D^{(k)}} = \inf_{(a, s) \in (0, 1)^k} \frac{B_k(a, s)}{B_k(a, s) + L_k(a, s)}.
  $$

*(Index dictionary with [continuous/rate/FAMILY-INTERIOR.md](../../continuous/rate/FAMILY-INTERIOR.md), [LAST-SPLIT.md](../../continuous/rate/LAST-SPLIT.md), and [TRUE-RADIAL.md](../../continuous/rate/TRUE-RADIAL.md): their $m$ is $k - 1 \ge 1$, $x = 1 - s \in (0, 1)$, $r = (1 - x)/x = s / (1 - s) \in (0, \infty)$, $1 + r = 1/(1 - s)$, $A = \sum_{j=1}^{k-1} a_j$, $q = P_{k-1}$, $d_{\mathrm{FI}} = (1 + r)(1/q - 1) - A = d / (1 - s)$ where $d := M/q = 1/q - 1 - A(1-s)$, $C_{\mathrm{FI}} = (1 + r)/q$, $G_{\mathrm{FI}} = (1 + r) L_k / q$, $H_{\mathrm{FI}} = \sum_{w \ne ()} w_w$, $B_k = 1 + q d H_{\mathrm{FI}}$, and $K_D^{(k)} = k_{k-1}$ in FAMILY-INTERIOR's notation. In particular $d_{\mathrm{FI}} < K r \iff d < K s$.)*

---

## 1. Strict monotonicity of $\tau_D^{(k)}$, base case $k = 2$, and inductive hypothesis

### Theorem 1 (`[PROVED]`, reusing [FAMILY-INTERIOR.md](../../continuous/rate/FAMILY-INTERIOR.md) and [LAST-SPLIT.md](../../continuous/rate/LAST-SPLIT.md))

For every integer $k \ge 2$:
1. $K_D^{(k)} \in (0, \infty)$ is attained in the open cube $(0, 1)^k$ (with compact minimizing set), and every interior stationary point satisfies strict activation $d < K_D^{(k)} s$.
2. For every $k \ge 3$,
   $$
   K_D^{(k)} < K_D^{(k-1)} \qquad \text{and hence} \qquad \tau_D^{(k)} < \tau_D^{(k-1)} < 1.
   $$

*Proof and exact dependency.* Translate coordinates via the dictionary above ($m = k - 1 \ge 1$, bijection $(a, s) \in (0, 1)^k \leftrightarrow (a, r) \in (0, 1)^m \times (0, \infty)$ via $r = s / (1 - s)$). Items 1–3 of the Theorem in [continuous/rate/FAMILY-INTERIOR.md](../../continuous/rate/FAMILY-INTERIOR.md) (whose sole external dependency is the last-hazard refinement in [continuous/rate/LAST-SPLIT.md](../../continuous/rate/LAST-SPLIT.md)) prove attainment in the open domain, compactness of the minimizing set, strict activation $d_{\mathrm{FI}} < K_D^{(k)} r \iff d < K_D^{(k)} s$ at every interior stationary point, and $k_{m+1} < k_m$. The map $K \mapsto K / (1 + K)$ is strictly increasing on $(0, \infty)$ with image $(0, 1)$, yielding $\tau_D^{(k)} < \tau_D^{(k-1)} < 1$. $\square$

*(Remark on the proof in [LAST-SPLIT.md](../../continuous/rate/LAST-SPLIT.md): splitting the last hazard $a_m = u + (1 - u) v$ with $u, v \in (0, 1)$ keeps $q$ and $c_m$ unchanged, decreases $d_{\mathrm{FI}}$ by $uv$, preserves activation $d_{\mathrm{FI}}/\kappa \le r$, and yields $T_{\kappa, \mathrm{new}} \le T_\kappa - uv H_{\mathrm{new}} < T_\kappa$ by the two-sided raw slope bound (3) of LAST-SPLIT.)*

### Theorem 2 (`[PROVED]`, elementary closed form for $k = 2$ and self-contained bound for $k = 3$)

1. **Exact value at $k = 2$:**
   $$
   \gamma_2 = \tau_D^{(2)}, \qquad K_D^{(2)} = \min_{a \in (0, 1)} \frac{1 + 2 a^{3/2} + a^2}{a(1 - a)} \ge \frac{67}{10} = 6.7,
   $$
   and in fact $6.7 \le K_D^{(2)} < 6.73$.
2. **Rational upper bound for all $k \ge 3$:**
   $$
   K_D^{(k)} \le K_D^{(3)} \le K_3\Big(\frac{1}{6}, \frac{1}{5}, \frac{1}{10}\Big) < \frac{57}{10} \le K_D^{(2)} - 1.
   $$
   (Also $K_3(18/100, 23/100, 13/100) < 17/3 < 57/10$.)

*Proof.*
1. By [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) Theorem 4, $\gamma_2 \le \tau_D^{(2)}$. For the reverse inequality, apply Theorem 3 below at $k = 2$ with $\tau = \tau_D^{(2)} < 1 = \gamma_1$ (since a $1$-cost seller achieves first best at reserve $R = c_0$). If $\gamma_2 < \tau_D^{(2)}$, we obtain a $2$-cost seller $0 < c_1 < 1$ with $a_1 \in (0, 1)$, $Y_1 = (1 - c_1)/(1 - a_1)$, $q = 1 - a_1$, $M = a_1 c_1 = q d$, and high test $S = f_1(1 - c_1) n_K(\theta_1(1)) > 1$ at $K = K_D^{(2)}$. Since $S > 0$, we must have $\theta_1(1) > \ell_C > 0$, which forces $Y_1 < 1$ (otherwise bidding $c_1$ weakly beats bidding $0$ at $R = 0$, giving $\theta_1(1) = 0$). Writing $s := 1 - Y_1 \in (0, 1)$ and $x := 1 - s = Y_1$, we have $\theta_1(1) = s < c_1$ and $K s > d$. Thus
   $$
   1 - S = 1 - q a_1 x \Big(K - \frac{d}{s}\Big) = 1 + q d \frac{a_1 x}{s} - K q a_1 x = B_2(a_1, s) - K L_2(a_1, s) \ge 0,
   $$
   contradicting $S > 1$. Hence $\gamma_2 = \tau_D^{(2)}$.

   For the closed form, substitute $d = a/(1 - a) - a x$ (with $a = a_1$, $x = 1 - s$, $s = 1 - x$) into $B_2 / L_2$:
   $$
   \frac{B_2(a, s)}{L_2(a, s)}
   = \frac{1 + a^2 x (1 - x + a x) / (1 - x)}{(1 - a) a x}
   = \frac{1}{a(1 - a)} + \frac{a}{1 - a} + \left[\frac{1 - x}{a(1 - a) x} + \frac{a^2 x}{(1 - a)(1 - x)}\right].
   $$
   By AM-GM on the bracketed pair of positive terms,
   $$
   \frac{1 - x}{a(1 - a) x} + \frac{a^2 x}{(1 - a)(1 - x)} \ge \frac{2\sqrt{a}}{1 - a},
   $$
   with equality at $x = 1 / (1 + a^{3/2}) \in (0, 1)$. Summing gives $B_2(a, s)/L_2(a, s) \ge (1 + 2 a^{3/2} + a^2)/(a(1 - a))$, attained along $x = 1/(1 + a^{3/2})$.

   To prove $K_D^{(2)} \ge 67/10$, set $u = \sqrt{a} \in (0, 1)$ and $t = u - 4/7 \in (-4/7, 3/7)$. Direct algebraic expansion (verified exactly in [verify_identities.py](verify_identities.py), Check 1) gives
   $$
   10(1 + 2 u^3 + u^4) - 67 u^2(1 - u^2)
   = 77 u^4 + 20 u^3 - 67 u^2 + 10
   = (u + 1)\Big[t^2(77 t + 75) + \frac{2}{7} t + \frac{2}{49}\Big].
   $$
   Since $t > -4/7$, we have $77 t + 75 > 75 - 44 = 31$, so the bracket exceeds $31 t^2 + \frac{2}{7} t + \frac{2}{49}$. Its discriminant is $(2/7)^2 - 4 \cdot 31 \cdot (2/49) = -244/49 < 0$, so it is strictly positive for all $t \in \mathbb{R}$. As $u + 1 > 0$, this proves $K_D^{(2)} > 67/10$. Evaluating at the rational witness $u = 57/100$, $a = u^2$, $x = 1/(1 + u^3)$ gives $B_2/L_2 < 673/100$ (exact check in [verify_identities.py](verify_identities.py), Check 1).

2. For $k = 3$, the diagonal tree $T_3$ has root $()$ and two leaves $(1)$ at $s$ ($b = 0$, $w_1 = a_1 x / s$) and $(2)$ at $c_1$ ($b = a_1$, $w_2 = a_2 x / (s + a_1 x)$), with $q = (1 - a_1)(1 - a_2)$, $d = 1/q - 1 - (a_1 + a_2)x$, $L_3 = q x (a_1 + a_2)$, $B_3 = 1 + q d (w_1 + w_2)$. Direct exact rational evaluation at $(a_1, a_2, s) = (1/6, 1/5, 1/10)$ yields $K_3 \approx 5.689091 < 57/10$ (and at $(18/100, 23/100, 13/100)$ yields $K_3 \approx 5.651455 < 17/3 < 57/10$; exact `Fraction` assertions in [verify_identities.py](verify_identities.py), Check 2). Monotonicity $K_D^{(k)} \le K_D^{(3)}$ for all $k \ge 3$ follows from Theorem 1. $\square$

### Remark on the relation between $\tau_D^{(k)}$ and $\gamma_{k-1}$ (`[PROVED]` vs `[CONDITIONAL]`)

- **Unconditionally**, [continuous/ADJACENT.md](../../continuous/ADJACENT.md) proves $\gamma_k < \gamma_{k-1}$ for all $k \ge 2$, and [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) proves $\gamma_k \le \tau_D^{(k)}$ for all $k \ge 2$. Together with Theorem 1, these give $\gamma_k \le \tau_D^{(k)} < \tau_D^{(k-1)}$ and $\gamma_k < \gamma_{k-1} \le \tau_D^{(k-1)}$. **Unconditional $\gamma_k < \gamma_{k-1}$ alone does NOT imply $\tau_D^{(k)} \le \gamma_{k-1}$** (because we could a priori have $\gamma_k < \gamma_{k-1} < \tau_D^{(k)} < \tau_D^{(k-1)}$).
- **Inductively**, if one proves $\gamma_k = \tau_D^{(k)}$ by induction on $k$ starting from the proved base case $k = 2$ (Theorem 2), then at step $k \ge 3$ the induction hypothesis $\mathrm{IH}(k-1): \gamma_{k-1} = \tau_D^{(k-1)}$ **immediately yields**
  $$
  \tau_D^{(k)} < \tau_D^{(k-1)} = \gamma_{k-1}.
  $$
  (Note that [five-cost/SHARP.md](../../five-cost/SHARP.md) and [six-cost/SHARP.md](../../six-cost/SHARP.md) avoided assuming $\mathrm{IH}(k-1)$ only because they used a separate preliminary lower bound $\gamma_{k-1} \ge 24/29 > \tau_D^{(k)}$.)

---

## 2. Translation, conditioning, recursive prefix caps, and high-buyer reduction

### Theorem 3 (`[PROVED]`, valid for all integers $k \ge 2$)

Fix any integer $k \ge 2$ and any target $\tau \in (0, \gamma_{k-1})$ (for $k = 2$, $\gamma_1 = 1$; for $k \ge 3$, under $\mathrm{IH}(k-1): \gamma_{k-1} = \tau_D^{(k-1)}$, we may take $\tau = \tau_D^{(k)}$ by Theorem 1). Set $\lambda = 1 - \tau \in (0, 1)$ and $K = \tau / (1 - \tau) \in (0, \infty)$.

Suppose $\gamma_k < \tau$. Then there exists a $k$-cost seller with distinct costs
$$
0 = c_0 < c_1 < \cdots < c_{k-1} < 1,
$$
strictly positive probabilities $f_0, \dots, f_{k-1} > 0$ with $\sum_{i=0}^{k-1} f_i = 1$, shifted mean $M = \sum_{i=1}^{k-1} f_i c_i > 0$, cumulative probabilities $F_i = \sum_{l=0}^i f_l$, and normalized canonical prefix $n_K = N_K / \lambda$ (defined using the **shifted** mean $M$ in (1)) such that:

1. **Exact support and lower activation gap:** $|\operatorname{supp}(C)| = k$, and
   $$
   c_1 > \ell_C := \frac{M}{f_0 K} > 0.
   $$
   (In particular, on $(0, c_1]$ we have $n_K(u) = (K - M/(f_0 u))^+$, which is strictly positive on $(\ell_C, c_1]$.)
2. **Non-failure of the low prefix test and recursive conditioning caps:** $N_K(c_{k-1}) \le 1$ (equivalently $n_K(c_{k-1}) \le K + 1$). More strongly, for every $m \in \{1, \dots, k - 1\}$, writing $M_m := \sum_{i=1}^{m-1} f_i c_i$ (with $M_1 = 0$) and $\rho_m := (1 - \gamma_m)/(1 - \tau) \in [0, 1)$ (since $\gamma_m \ge \gamma_{k-1} > \tau$ by [ADJACENT.md](../../continuous/ADJACENT.md)), we have
   $$
   n_K(u) \le \max\!\left\{0,\; K + \rho_m - \frac{M - \rho_m M_m}{E(u)}\right\}
   \qquad \forall\, u \in (0, c_m].
   \tag{3}
   $$
   In particular, taking $m = k - 1$ and weakening $\rho_{k-1} < 1$ to $1$ yields
   $$
   n_K(u) \le \max\!\left\{0,\; K + 1 - \frac{f_{k-1} c_{k-1}}{E(u)}\right\} < K + 1
   \qquad \forall\, u \in (0, c_{k-1}],
   \tag{4}
   $$
   so $N_K(c_{k-1}) < 1$ strictly. (Since $E(u) \le F_{k-2} u$ on $(0, c_{k-1}]$, (4) generalizes eq. (4) of [four-cost/SHARP.md](../../four-cost/SHARP.md) to all $k \ge 3$.)
3. **Strict high-buyer violation at $H = 1$:** Writing $a_i = f_i / F_i \in (0, 1)$ and $Y_i = (1 - c_i) / P_i > 0$,
   $$
   S(a, Y; K) := \sum_{i=1}^{k-1} f_i (1 - c_i) n_K(\theta_i(1)) > 1.
   \tag{5}
   $$
   Moreover, $f_{k-1} < c_{k-1}$ and $f_0 + M < \tau$ (equivalently $1 - f_0 - M > \lambda$).

*Proof.*

**Step 1 (Strict support $k$ and translation to $c_0 = 0$).**
Since $\gamma_k < \tau$, there exists an independent pair $(C, V)$ with $C, V \ge 0$, $|\operatorname{supp}(C)| \le k$, $\mathbb{E}[V] < \infty$, $W^* = \mathbb{E}[\max(C, V)] > 0$, and some $\eta > 0$ such that
$$
\mathbb{E}[L_C(R, V)] \ge (\lambda + \eta) W^* \qquad \forall\, R \ge 0.
$$
We must have $|\operatorname{supp}(C)| = k$: otherwise $\sup_{R \ge 0} W_R / W^* \ge \gamma_{k-1} > \tau = 1 - \lambda$, contradicting $\mathbb{E}[L_C(R, V)] \ge (\lambda + \eta) W^*$. Enumerate $\operatorname{supp}(C)$ as $0 \le c_0 < c_1 < \cdots < c_{k-1}$ with probabilities $f_i > 0$.

If $c_0 > 0$, replace $(C, V)$ independently by $(C', V') := (C - c_0, (V - c_0)^+)$. Notice that for every realization of $V \ge 0$ and $C \ge c_0$:
- If $V \le c_0$, then $\max(C, V) = C = c_0 + C' = c_0 + \max(C', V')$, and no trade yields positive gain in either game, so $L_{C'}(R', V') = 0 = L_C(R' + c_0, V)$ for all $R' \ge 0$ (at $V = c_0$, bidding $c_0$ earns zero profit and adverse opt-out loses $0$).
- If $V > c_0$, then $\max(C, V) = c_0 + \max(C - c_0, V - c_0) = c_0 + \max(C', V')$. For any $R' \ge 0$, put $R = R' + c_0$. In the original game, bids $p < c_0$ have acceptance probability $0$ and profit $0$; bids $p \ge R$ correspond bijectively via $p' = p - c_0 \ge R'$ to feasible bids in the shifted game with identical acceptance probabilities $\Pr(C \le p) = \Pr(C' \le p')$ and identical profits $(V - p)\Pr(C \le p) = (V' - p')\Pr(C' \le p')$. Under adverse ties, the optimal trade set (or opt-out) and all trade gains $V - C = V' - C'$ are identical, so $L_{C'}(R', V') = L_C(R' + c_0, V)$.

Hence $(W')^* = \mathbb{E}[\max(C', V')] = W^* - c_0$ exactly, and $(W')^* \ge \mathbb{E}[L_{C'}(0, V')] = \mathbb{E}[L_C(c_0, V)] \ge (\lambda + \eta) W^* > 0$. Also $\mathbb{E}[V'] \le \mathbb{E}[V] < \infty$. For all $R' \ge 0$,
$$
\frac{\mathbb{E}[L_{C'}(R', V')]}{(W')^*}
= \frac{\mathbb{E}[L_C(R' + c_0, V)]}{W^* - c_0}
\ge \frac{(\lambda + \eta) W^*}{W^* - c_0}
\ge \lambda + \eta > \lambda.
$$
Renaming $(C', V')$ back to $(C, V)$, we have $0 = c_0 < c_1 < \cdots < c_{k-1}$, shifted mean $M = \sum_{i=1}^{k-1} f_i c_i > 0$, positive first-best welfare $W^*$, finite $\mathbb{E}[V]$, and a uniform strict violation of $\lambda$ over all $R \ge 0$. (Unlike [finite-support/THEOREM.md](../../finite-support/THEOREM.md), where the seller is fixed so the original mean $m$ is retained, optimizing over the class of $k$-cost sellers permits replacing $m$ by the shifted mean $M$.)

**Step 2 (Canonical test failure and recursive conditioning caps (3)–(4)).**
Apply the theorem of [finite-support/THEOREM.md](../../finite-support/THEOREM.md) to this shifted $k$-cost seller at target $\lambda = 1 - \tau$. Because $V$ defeats $\lambda$ uniformly over all $R \ge 0$, the canonical test (2) must fail.

We first prove (3) for every $m \in \{1, \dots, k - 1\}$ (which in particular proves $N_K(c_{k-1}) < 1$, ruling out the first clause of (2)). Fix $m \in \{1, \dots, k - 1\}$, and let $C_m$ be the $m$-cost seller obtained by conditioning $C$ on $\{C \le c_{m-1}\}$, with cumulative mass $F_{m-1} = \sum_{i=0}^{m-1} f_i > 0$, probabilities $f_{m, i} := f_i / F_{m-1}$ ($0 \le i \le m - 1$), and mean $M_{\mathrm{sub}, m} := M_m / F_{m-1}$. By [ADJACENT.md](../../continuous/ADJACENT.md), $\gamma_m \ge \gamma_{k-1} > \tau$. Hence $C_m$ satisfies the canonical test (2) at target $\lambda_m := 1 - \gamma_m \in [0, \lambda)$ (for $m = 1$, $\gamma_1 = 1$, $\lambda_1 = 0$, $N_{C_1} \equiv 0$, and the high-test sum is empty and equals $0$). Write $N_m$ for the continuous canonical envelope of $C_m$ at target $\lambda_m$ on $[0, c_{m-1}]$ (so $N_m(c_{m-1}) \le 1$), and note that $E_C(u) = F_{m-1} E_{C_m}(u)$ and $W_C(u) = F_{m-1} W_{C_m}(u) + (M - M_m)$ for every $u \in (0, c_m]$.

For every $u \in (0, c_m]$, any bid $p \ge c_m$ earns $(u - p) F(p) \le 0$ (and if $u = p = c_m$, adverse ties opt out). Every positive-profit bid lies in $[0, c_m)$, where $C$'s acceptance probability equals $F_{m-1}$ times $C_m$'s acceptance probability. Therefore the adverse missed-cost cutoffs agree identically: $\theta_i^C(u) = \theta_i^{C_m}(u) \le c_i$ for all $1 \le i \le m - 1$ and all $u \in (0, c_m]$.

We prove by induction on $j = 0, \dots, m - 1$ that $N_K(u) \le N_m(u)$ for all $u \in [0, c_j]$ (with $N_K(0) = N_m(0) = 0$). For $j \in \{0, \dots, m - 2\}$, assuming $N_K \le N_m$ on $[0, c_j]$, take any $u \in (c_j, c_{j+1}]$. Since $\theta_i^C(u) \le c_i \le c_j$ for all $i \le j$,
$$
\begin{aligned}
\Psi_C(u)
&= 1 - \frac{\lambda W_C(u)}{E_C(u)} + \frac{1}{E_C(u)} \sum_{i=1}^{j} f_i (u - c_i) N_K(\theta_i^C(u)) \\
&\le 1 - \frac{\lambda W_{C_m}(u)}{E_{C_m}(u)} - \frac{\lambda (M - M_m)}{E_C(u)} + \frac{1}{E_{C_m}(u)} \sum_{i=1}^{j} f_{m, i} (u - c_i) N_m(\theta_i^{C_m}(u)) \\
&= \Psi_{C_m, \lambda_m}(u) - \frac{(\lambda - \lambda_m) W_{C_m}(u)}{E_{C_m}(u)} - \frac{\lambda (M - M_m)}{E_C(u)}
\le \Psi_{C_m, \lambda_m}(u) \le N_m(u),
\end{aligned}
$$
using $\lambda > \lambda_m$ and $M \ge M_m$. Taking the nonnegative running maximum (and using monotonicity of $N_m$) yields $N_K(u) \le N_m(u)$ on $[0, c_{j+1}]$, closing the induction through $c_{m-1}$.

Now derive (3) for every $u \in (0, c_m]$:
- If $u \in (0, c_{m-1}]$, the inequality $\sum_{i: c_i < u} f_{m, i} (u - c_i) N_m(\theta_i^{C_m}(u)) \le \lambda_m W_{C_m}(u) - E_{C_m}(u)(1 - N_m(u)) \le \lambda_m W_{C_m}(u)$ holds by definition of $N_m$ and $N_m(u) \le 1$.
- If $u \in (c_{m-1}, c_m]$ (note $m = 1$ has an empty sum $\le 0 = \lambda_1 W_{C_1}(u)$), the same inequality $\sum_{i=1}^{m-1} f_{m, i} (u - c_i) N_m(\theta_i^{C_m}(u)) \le \lambda_m W_{C_m}(u)$ holds by the high test (2) for $C_m$ at target $\lambda_m$.

In both cases, multiplying by $F_{m-1}$ and using $N_K \le N_m$ on $[0, c_{m-1}]$ gives
$$
\sum_{i: c_i < u} f_i (u - c_i) N_K(\theta_i^C(u)) \le \lambda_m F_{m-1} W_{C_m}(u) = \lambda_m (E_C(u) + M_m).
$$
Substituting into $\Psi_C(u)$ and using $W_C(u) = E_C(u) + M$:
$$
\Psi_C(u) \le 1 - \lambda + \lambda_m - \frac{\lambda M - \lambda_m M_m}{E_C(u)}.
$$
Divide by $\lambda = 1/(K + 1)$, recalling $(1 - \lambda)/\lambda = K$ and $\rho_m = \lambda_m / \lambda \in [0, 1)$:
$$
\psi_K(u) \le K + \rho_m - \frac{M - \rho_m M_m}{E_C(u)} \qquad \forall\, u \in (0, c_m].
$$
Since $M - \rho_m M_m = (M - M_m) + (1 - \rho_m) M_m > 0$ (as $M - M_m = \sum_{i=m}^{k-1} f_i c_i > 0$) and $E_C(u)$ is strictly increasing on $(0, c_m]$, the right-hand side is strictly increasing in $u$. Taking the nonnegative running maximum yields (3) for all $u \in (0, c_m]$. Setting $m = k - 1$ gives $M - \rho_{k-1} M_{k-1} \ge M - M_{k-1} = f_{k-1} c_{k-1} > 0$ and $\rho_{k-1} < 1$, proving (4) and $N_K(c_{k-1}) < 1$.

*(Note: when $k = 2$, $m = 1$ gives $n_K(u) \le \max\{0, K - M / E(u)\}$, which is exact on $(0, c_1]$.)*

**Step 3 (High-buyer violation and rescaling to $H = 1$).**
Since $N_K(c_{k-1}) < 1$, the canonical test (2) must fail at some $H > c_{k-1}$:
$$
\sum_{i=1}^{k-1} f_i (H - c_i) n_K(\theta_i(H)) > H.
$$
Divide all seller costs, reserves, and buyer values by $H > 0$ (replacing $c_i \leftarrow c_i / H$, $M \leftarrow M / H$, $H \leftarrow 1$). Since $E(v)$, $W(v)$, $\Delta_i(v) = f_i(v - c_i)$, and $\theta_i(v)$ are all homogeneous of degree $1$, the ratios in (1) are scale-invariant, so $n_{K,\mathrm{scaled}}(u/H) = n_K(u)$. Thus $0 = c_0 < c_1 < \cdots < c_{k-1} < 1$, (3)–(4) remain true, and dividing the strict inequality by $H$ gives (5).

Notice $f_{k-1} < c_{k-1}$: otherwise $1 - c_{k-1} \ge 1 - f_{k-1} = F_{k-2}$, so at $v = 1$ bidding $c_{k-1}$ earns $1 - c_{k-1} \ge F_{k-2} > (1 - p) F(p)$ for every $p \in (0, c_{k-1})$ (and at $p = 0$, earns $F_0 \le F_{k-2} \le 1 - c_{k-1}$, where ties pick $0$ only if $F_0 = F_{k-2} = 1 - c_{k-1}$, i.e., $k = 2$ and $f_1 = c_1$, giving $\theta_1(1) = 0$ and $S = 0$!). Hence $\theta_i(1) = 0$ for all $i$ and $S = 0 < 1$, a contradiction. (In original units this says $H < c_{k-1} / f_{k-1}$.) Finally, since $n_K(\theta_i(1)) < K + 1$, (5) implies
$$
1 < (K + 1) \sum_{i=1}^{k-1} f_i (1 - c_i) = (K + 1)(1 - f_0 - M),
$$
so $f_0 + M < 1 - \lambda = \tau$.

**Step 4 (Lower activation gap $c_1 > \ell_C$).**
From the failing high test (5) and the converse construction (E)–(F) of [finite-support/THEOREM.md](../../finite-support/THEOREM.md), the finite nonzero buyer measure
$$
Q := \delta_1 + \sum_{i=1}^{k-1} f_i (1 - c_i) Q_{\theta_i(1)}
$$
(normalized to a probability law $V_1$) has support of size at most $2^{k-1}$ and satisfies $\mathbb{E}[L_C(R, V_1)] - \lambda \mathbb{E}[W_C(V_1)] \ge \varepsilon_1 > 0$ uniformly for all $R \ge 0$. Observe that every atom of $Q_{\theta_i(1)}$ is chosen inductively as a maximizer $u > 0$ with $\psi_K(u) = n_K(x) > 0$ (since $Q_x = 0$ whenever $n_K(x) = 0$). In particular, if $u \le \ell_C = M / (f_0 K)$, then $u \le c_1$ whenever $c_1 > \ell_C$, and if $c_1 \le \ell_C$, then on $(0, c_1]$ we have $\psi_K(u) = K - M / (f_0 u) \le 0$.

Therefore, let $b := \min \operatorname{supp}(V_1) > 0$. We claim $c_1 \ge b$ (and in fact $c_1 > \ell_C$):
Suppose for contradiction that $c_1 \le \ell_C$. Then $n_K(u) = 0$ on all of $[0, c_1]$, so every maximizer $u$ with $\psi_K(u) > 0$ satisfies $u > c_1$. As $V_1$ is finite, $b > c_1$ strictly. Apply the mass-collapse argument of [continuous/SUPPORT.md](../../continuous/SUPPORT.md) §3: construct $\widetilde C$ by moving all mass of $C$ strictly below $b$ down to $0$ (so $\widetilde f_0 = \Pr(C < b)$, leaving all costs $\ge b$ and their masses unchanged), keeping the buyer $V_1$ fixed. Because $c_1 < b$, we have $|\operatorname{supp}(\widetilde C)| \le k - 1$, and $\widetilde C$ has no costs in $(0, b)$. Write $a := \Pr(C < b) > 0$.
- Since every $v \in \operatorname{supp}(V_1)$ satisfies $v \ge b$, first-best welfare $\widetilde W^* = \mathbb{E}[\max(\widetilde C, V_1)] = \mathbb{E}[\max(C, V_1)] = W^* > 0$ is unchanged.
- For every $R \ge b$, all feasible bids $p \ge R$ have identical acceptance probabilities and profits under $\widetilde C$ and $C$, so $\widetilde W_R = W_R$.
- For every $R < b$, every $v \ge b$ obtains positive profit $\ge (v - R) a > 0$ under $\widetilde C$. As $R$ increases within $[0, b)$, each buyer's least profit-maximizing bid is nondecreasing (if the previous optimizer remains feasible it remains least; otherwise every feasible bid exceeds it), so the trade set can only expand, adding nonnegative gains (since $p^* < v$). Hence $\widetilde W_R$ is nondecreasing on $[0, b)$ and $\sup_{R < b} \widetilde W_R = \lim_{R \uparrow b} \widetilde W_R$.
- For any sequence $R_r \uparrow b$ and each $v \ge b$, let $P(v) := \max(0, \sup_{p \ge b} (v - p) F(p))$, which is identical for $C$ and $\widetilde C$. On $[R_r, b)$, $\widetilde C$'s profit is $(v - R_r) a$, while $C$'s maximal profit lies in $[(v - R_r) F(R_r), (v - R_r) a]$; both converge to $(v - b) a$ since $F(R_r) \uparrow \Pr(C < b) = a$.
  - If $P(v) > (v - b) a$, then for sufficiently large $r$ both $\widetilde C$ and $C$ strictly prefer the exact same optimal bid set in $[b, \infty)$, yielding identical realized welfare.
  - If $P(v) \le (v - b) a$, then since $(v - R_r) a > (v - b) a \ge P(v)$, for all $r$ the buyer under $\widetilde C$ bids $R_r$ strictly and trades exactly $\{0\}$ (welfare $v a + \mathbb{E}[C \mathbf{1}_{C \ge b}]$). Under $C$ (using $F(R_r) \to a > 0$, so $(v - R_r) F(R_r) > 0$ even when $v = b$ and $P(b) = 0$), eventually the buyer trades either some set containing $\{C < b\}$ (realized welfare $\ge$ that of $\widetilde C$) or bids in $[R_r, b)$ (missing at most costs in $(R_r, b)$, welfare deficit $\le v \Pr(R_r < C < b) \to 0$).
  (Note that $V_1$ is finite, so taking the limit over the finite sum gives $\lim_{r \to \infty} \widetilde W_{R_r} \le \liminf_{r \to \infty} W_{R_r} \le \sup_{R \ge 0} W_R$ directly!)
- Combining $R < b$ and $R \ge b$:
  $$
  \sup_{R \ge 0} \frac{\widetilde W_R}{\widetilde W^*} \le \sup_{R \ge 0} \frac{W_R}{W^*} \le \tau - \frac{\varepsilon_1}{W^*} < \tau < \gamma_{k-1}.
  $$
  Since $|\operatorname{supp}(\widetilde C)| \le k - 1$, this contradicts the definition of $\gamma_{k-1}$!

Therefore $c_1 > \ell_C = M / (f_0 K)$ strictly. $\square$

*(Remark: in fact the same proof shows $c_1 \ge b = \min \operatorname{supp}(V_1) > \ell_C$ strictly for the constructed finite witness $V_1$!)*

---

## 3. Inactive-cost reduction: exact positive cases and exact counterexample

For a seller from Theorem 3, define the **inactive index set** at $H = 1$:
$$
\mathcal{Z} := \{j \in \{1, \dots, k - 1\} : n_K(\theta_j(1)) = 0\}.
$$

### Proposition 4 (`[PROVED]`, structure of $\mathcal{Z}$, valid for all $k \ge 3$)

1. The high thresholds are weakly ordered: $0 \le \theta_1(1) \le \theta_2(1) \le \cdots \le \theta_{k-1}(1) < c_{k-1} < 1$.
2. Because $n_K$ is nondecreasing, $\mathcal{Z}$ is always an initial prefix $\{1, \dots, r\}$ for some $0 \le r \le k - 2$ (possibly empty, $r = 0$). In particular, the top cost $c_{k-1}$ is **never** inactive, and no interior cost $c_j$ with $j > r$ can be inactive.
3. $\theta_1(1) = 0 \iff \max_{1 \le i \le k-1} Y_i \ge 1$ (equivalently, some positive cost weakly beats bidding $0$ at $H = 1$). More generally, putting $Y_0 := 1$ and $\widetilde Y_i := \max_{i \le m \le k-1} Y_m$, we have $\theta_i(1) = 0$ if and only if $Y_l < \widetilde Y_i$ for all $1 \le l < i$ and $Y_0 \le \widetilde Y_i$ (so if $i_0 := \min\{m \ge 1 : Y_m = \max_{1 \le l \le k-1} Y_l\}$ satisfies $Y_{i_0} \ge 1$, then $\theta_1(1) = \cdots = \theta_{i_0}(1) = 0$).

*Proof.* At any reserve $R < 1$, trade sets are nested prefixes of $\{c_0, \dots, c_{k-1}\}$, so missing $c_j$ implies missing every $c_l$ with $l > j$. Thus $I_j(1) \subseteq I_{j+1}(1)$, giving $\theta_j(1) \le \theta_{j+1}(1)$. Also $I_{k-1}(1) \subseteq [0, c_{k-1})$, and for $R < c_{k-1}$ sufficiently close to $c_{k-1}$ we have $(1 - R) F_{k-2} < 1 - c_{k-1} = (1 - c_{k-1}) F_{k-1}$, so $\theta_{k-1}(1) < c_{k-1} < 1$. Since $S > 1$, $r = k - 1$ is impossible.

For item 3, fix $i \in \{1, \dots, k - 1\}$. Any bid $p \in [0, c_i)$ lies in $[c_l, c_{l+1})$ for a unique $0 \le l < i$ and earns $(1 - p) F_l \le (1 - c_l) F_l = q Y_l$ (with strict inequality whenever $p > c_l$). The maximum profit among bids $\ge c_i$ is $q \widetilde Y_i$. Under adverse ties, $I_i(1)$ has positive supremum iff either some $1 \le l < i$ satisfies $Y_l \ge \widetilde Y_i$ (then at every $R \in [0, c_l]$, bidding $c_l$ weakly beats all bids $\ge c_i$ with smaller acceptance, giving $\theta_i(1) \ge c_l > 0$), or $Y_0 = 1 > \widetilde Y_i$ (then $(1 - R) f_0 > q \widetilde Y_i$ on a nonempty interval $[0, \delta)$, giving $\theta_i(1) \ge \delta > 0$). Conversely, if $Y_l < \widetilde Y_i$ for all $1 \le l < i$ and $1 \le \widetilde Y_i$, then no $R \in (0, c_i)$ belongs to $I_i(1)$, so $I_i(1) \subseteq \{0\}$ and $\theta_i(1) = 0$. Taking $i = 1$ gives $\theta_1(1) = 0 \iff \widetilde Y_1 \ge 1$. For $i \le i_0$ when $Y_{i_0} = \widetilde Y_1 \ge 1$, minimality of $i_0$ gives $Y_l < Y_{i_0} = \widetilde Y_i$ for all $1 \le l < i$, so $\theta_1(1) = \cdots = \theta_{i_0}(1) = 0$. $\square$

### Theorem 5 (`[PROVED]`, valid positive cases of inactive-cost collapse, all $k \ge 3$)

In the setting of Theorem 3 with $\tau < \gamma_{k-1}$ and $\mathcal{Z} = \{1, \dots, r\}$ ($1 \le r \le k - 2$):

1. **Case $\theta_{k-1}(1) \le c_1$:** Impossible! (Collapsing $c_1, \dots, c_r$ to $0$ preserves $S > 1$ while reducing support to $k - r \le k - 1$, contradicting $\tau < \gamma_{k-1}$.)
2. **Case $r = k - 2$ (only the top cost $c_{k-1}$ is active at $H = 1$):** Impossible whenever $K \le K_D^{(2)} - 1$ (in particular, impossible for **all** $k \ge 3$ at $K = K_D^{(k)}$, by Theorem 2, without any computer search!).

*Proof.*
1. Suppose $r \ge 1$ and $\theta_{k-1}(1) \le c_1$. Form $\widetilde C$ by moving masses $f_1, \dots, f_r$ down to $0$ (so $\widetilde f_0 = F_r$, and $c_{r+1}, \dots, c_{k-1}$ keep their exact prices and masses). Then $|\operatorname{supp}(\widetilde C)| = k - r \le k - 1$ and $\widetilde M = M - \sum_{i=1}^r f_i c_i < M$.
   - For every $i \in \{r + 1, \dots, k - 1\}$, we claim $\widetilde \theta_i(1) \ge \theta_i(1)$. Indeed, for any $R \in I_i(1) \subseteq [0, c_i)$, some feasible bid $p \in [R, c_i)$ weakly beats all bids $\ge c_i$ under $C$. Because $\widetilde F(p) \ge F(p)$ for all $p \in [0, 1]$ with equality for all $p \ge c_r$ (and $c_r < c_i$), the bid $p$ weakly increases in profit under $\widetilde C$ while all bids $\ge c_i$ have unchanged profit. Hence $R \in \widetilde I_i(1)$. Taking suprema gives $\widetilde \theta_i(1) \ge \theta_i(1)$.
   - For every $i \in \{r + 1, \dots, k - 1\}$, we have $\theta_i(1) \le \theta_{k-1}(1) \le c_1 < c_{r+1}$. On $(0, c_1]$, $n_K^C(u) = (K - M / (f_0 u))^+$, while on $(0, c_{r+1}]$, $n_K^{\widetilde C}(u) = (K - \widetilde M / (F_r u))^+$. Since $\widetilde M < M$ and $F_r > f_0$, we have $\widetilde M / (F_r u) < M / (f_0 u)$, so $n_K^{\widetilde C}(u) \ge n_K^C(u)$ for all $u \in (0, c_1]$ (strictly whenever $n_K^C(u) > 0$). By monotonicity of $n_K^{\widetilde C}$, $n_K^{\widetilde C}(\widetilde \theta_i(1)) \ge n_K^{\widetilde C}(\theta_i(1)) \ge n_K^C(\theta_i(1))$.
   - Because $n_K^C(\theta_i(1)) = 0$ for $1 \le i \le r$,
     $$
     S(\widetilde C; K) = \sum_{i=r+1}^{k-1} f_i (1 - c_i) n_K^{\widetilde C}(\widetilde \theta_i(1))
     \ge \sum_{i=r+1}^{k-1} f_i (1 - c_i) n_K^C(\theta_i(1)) = S(C; K) > 1.
     $$
     Thus $\widetilde C$ fails the canonical test (2) at target $\tau$, so by [finite-support/THEOREM.md](../../finite-support/THEOREM.md) it has a buyer defeating $\tau$ uniformly, contradicting $|\operatorname{supp}(\widetilde C)| \le k - 1$ and $\tau < \gamma_{k-1}$.

2. Suppose $r = k - 2$, so $S = f_{k-1}(1 - c_{k-1}) n_K(\theta_{k-1}(1)) > 1$. Set $g := f_{k-1} \in (0, 1)$, $F := F_{k-2} = 1 - g$, and $v := (1 - c_{k-1}) / F$. Then $c_{k-1} = 1 - F v$, and since $0 < c_{k-1} < 1$ and $g = f_{k-1} < c_{k-1}$ (Theorem 3, item 3), we have $v \in (0, 1)$. Every bid $p < c_{k-1}$ has acceptance probability $\le F$, so $(1 - R) F \ge 1 - c_{k-1} = F v$ is necessary for $R \in I_{k-1}(1)$; hence $\theta_{k-1}(1) \le 1 - v$ (and $\theta_{k-1}(1) > 0$ since $S > 1$). Since $E(u) \le F u$ on $(0, c_{k-1}]$, inequality (4) gives
   $$
   S \le g F v \max\!\left\{0,\; K + 1 - \frac{g (1 - F v)}{F (1 - v)}\right\}.
   $$
   Since $S > 1$, the maximum is strictly positive, so dividing by $g F v > 0$ gives
   $$
   1 < g F v \left(K + 1 - \frac{g(1 - F v)}{F(1 - v)}\right)
   \iff K + 1 < \frac{1}{g(1 - g) v} + \frac{g(1 - (1 - g) v)}{(1 - g)(1 - v)}.
   $$
   By the exact identity in Theorem 2(1) (with $(a, x) = (g, v)$ and $s = 1 - v$), the right-hand side equals $B_2(g, 1 - v) / L_2(g, 1 - v)$, which satisfies
   $$
   \frac{B_2(g, 1 - v)}{L_2(g, 1 - v)}
   = \frac{1}{g(1 - g)} + \frac{g}{1 - g} + \left[\frac{1 - v}{g(1 - g) v} + \frac{g^2 v}{(1 - g)(1 - v)}\right]
   \ge K_D^{(2)}.
   $$
   Thus $K + 1 \le K_D^{(2)}$ implies $K + 1 \le B_2(g, 1 - v) / L_2(g, 1 - v)$, which rearranges to
   $$
   g F v \left(K + 1 - \frac{g(1 - F v)}{F(1 - v)}\right) \le 1,
   $$
   contradicting $S > 1$. By Theorem 2, $K_D^{(k)} \le K_D^{(3)} < 57/10 \le K_D^{(2)} - 1$, so $K_D^{(k)} + 1 < K_D^{(2)}$ holds for **all** $k \ge 3$. $\square$

*(Remark: compare item 2 with the `onlytop` Bernstein certificate in [four-cost/SHARP.md](../../four-cost/SHARP.md) §7, which checked $K = 517/100$; Theorem 5(2) gives a 5-line, computer-free proof valid for ALL $k \ge 3$ and ALL $K \le 57/10$.)*

### Partial reduction (`[PARTIAL REDUCTION]`, collapsing $c_1, \dots, c_r$ when $\theta_r(1) \le \ell_C < c_1 < \theta_{k-1}(1)$)

Suppose $r \ge 1$ and $\theta_r(1) \le \ell_C < c_1 < \theta_{k-1}(1)$. What happens if we collapse $c_1, \dots, c_r$ to $0$ (forming $\widetilde C$ with $\widetilde f_0 = F_r$, $\widetilde M = M - \sum_{i=1}^r f_i c_i < M$, and $\widetilde E(u) = E(u) + \sum_{i=1}^r f_i \min(u, c_i) > E(u)$)?
1. **Why naive domination fails algebraically:**
   - First, $\theta_1(u)$ is nonincreasing in $u > c_1$, and as $u \downarrow c_1$, $\theta_1(u) \to c_1 > \ell_C$ (since $c_1$ cannot be bypassed immediately above $c_1$ when $c_1 < c_2$). Therefore, **even though $c_1$ is inactive at the top buyer $H = 1$, it is strictly active as a shading cost for intermediate buyers $u \in (c_1, \theta_{k-1}(1)]$**!
   - Second, in $\psi_K(u) = K + [\text{shading}(u) - M] / E(u)$, collapsing $c_1$ to $0$ simultaneously (i) lowers $M$ (favorable), (ii) raises $E(u)$ (favorable when $\psi_K(u) \le K$, **unfavorable** when $\psi_K(u) > K$), and (iii) **removes the positive shading term $f_1(u - c_1) n_K(\theta_1(u))$** (unfavorable!).
2. **Exact sufficient condition for collapsing $c_1, \dots, c_r$ to preserve $S > 1$:** If for every $u \in (c_1, \theta_{k-1}(1)]$,
   $$
   \sum_{i=1}^{r} f_i (u - c_i)^+ n_K^C(\theta_i^C(u))
   \le \big(M - \widetilde M\big) + \big(\widetilde E(u) - E(u)\big)\big(K - \psi_K^C(u)\big)
   + \sum_{i=r+1: c_i < u}^{k-1} f_i (u - c_i) \big[n_K^{\widetilde C}(\widetilde \theta_i(u)) - n_K^C(\theta_i^C(u))\big],
   \tag{6}
   $$
   then inductively $n_K^{\widetilde C}(u) \ge n_K^C(u)$ on $[0, \theta_{k-1}(1)]$, and since $\widetilde \theta_i(1) \ge \theta_i(1)$ for $i > r$, we get $S(\widetilde C; K) \ge S(C; K) > 1$. (Verify: (6) is equivalent to $\widetilde \psi_K(u) \ge \psi_K^C(u)$ after multiplying by $\widetilde E(u) > 0$, because $\widetilde E (\widetilde \psi_K - K) - E(\psi_K^C - K) = [\widetilde{\text{sh}} - \text{sh}] + (M - \widetilde M)$, and $\widetilde E(\widetilde \psi_K - \psi_K^C) = [\widetilde{\text{sh}} - \text{sh}] + (M - \widetilde M) + (\widetilde E - E)(K - \psi_K^C)$.) Note that when $u \le c_1$, (6) holds automatically because $\text{sh} = 0$ and $\widetilde E(u) - E(u) = (F_r - f_0) u$ while $K - \psi_K^C(u) = M/(f_0 u) > 0$.

### Theorem 6 (`[OBSTRUCTION / COUNTEREXAMPLE]`, naive inactive-cost deletion fails under $\tau < \gamma_{k-1}$)

There exists an explicit rational $3$-cost seller $C$ and target odds $K = 67/10 < K_D^{(2)}$ (hence $\tau = 67/77 < \tau_D^{(2)} = \gamma_2$, by Theorem 2) such that:
1. $0 = c_0 < \ell_C < c_1 < \theta_2(1) < c_2 < 1$, and $\theta_1(1) < 0 < \ell_C$ (so cost $c_1$ is strictly inactive at $H = 1$);
2. $S(C; K) > 1$ (so $C$ strictly defeats $\tau$);
3. Collapsing $c_1$ down to $0$ (masses $(F_1, f_2)$ at $(0, c_2)$) yields $S(\widetilde C; K) < 1$;
4. Deleting $c_1$ and renormalizing (masses $(f_0/(1 - f_1), f_2/(1 - f_1))$ at $(0, c_2)$) also yields $S(C_{\mathrm{cond}}; K) < 1$.

*Exact rational proof (verified in [verify_identities.py](verify_identities.py), Check 3).*
Take $K = 67/10$, $c = (0, 2/25, 43/100)$, $f = (595/1000, 80/1000, 325/1000)$ (so $\sum f_i = 1$, $F_1 = 675/1000 = 27/40$). Then:
- $M = f_1 c_1 + f_2 c_2 = 14615/100000 = 2923/20000$, $\ell_C = M / (f_0 K) \approx 0.036661 < 0.08 = c_1$.
- $\theta_1(1) = c_1 - (f_1/f_0)(1 - c_1) \approx -0.043697 < 0 < \ell_C$, so $n_K(\theta_1(1)) = 0$ and $\mathcal{Z} = \{1\}$.
- $\theta_2(1) = c_2 - (f_2/F_1)(1 - c_2) = 7/45 \approx 0.155556 \in (c_1, c_2)$.
- At $u = \theta_2(1)$, the lower threshold is $t_1(\theta_2(1)) = c_1 - (f_1/f_0)(\theta_2(1) - c_1) \approx 0.069841 \in (\ell_C, c_1)$, so $n_K(t_1(\theta_2(1))) = K - M / (f_0 t_1(\theta_2(1)))$. Evaluating the single raw value $\psi_K(\theta_2(1))$ gives
  $$
  S(C; K) = f_2(1 - c_2) n_K(\theta_2(1)) \ge f_2(1 - c_2) \psi_K(\theta_2(1)) = \frac{52203203}{52060800} \approx 1.002735 > 1.
  $$
- Collapsing $c_1 \to 0$ gives $\widetilde M = f_2 c_2$, same $\theta_2(1)$, and exact score
  $$
  S(\widetilde C; K) = f_2(1 - c_2)\Big(K - \frac{\widetilde M}{F_1 \theta_2(1)}\Big) = \frac{111397}{112000} \approx 0.994616 < 1.
  $$
- Deleting $c_1$ and renormalizing gives $f_{0,\mathrm{c}} = 595/920$, $f_{2,\mathrm{c}} = 325/920$, $M_{\mathrm{c}} = f_{2,\mathrm{c}} c_2$, $\theta_{2,\mathrm{c}}(1) = c_2 - (f_{2,\mathrm{c}}/f_{0,\mathrm{c}})(1 - c_2) \approx 0.118655$, and exact score $S(C_{\mathrm{cond}}; K) \approx 0.950521 < 1$. $\square$

**Honest conclusion on other deletion strategies:**
- **Moving $c_1$ up to $c_2$:** raises the mean by $f_1(c_2 - c_1) > 0$ and raises the mass at $c_2$ from $f_2$ to $f_1 + f_2$, lowering $\theta_2(1)$ from $c_2 - (f_2/F_1)(1 - c_2)$ to $c_2 - ((f_1 + f_2)/f_0)(1 - c_2)$. Both effects strictly reduce the $(c_2)$ term.
- **Deleting an interior cost $c_j$ with $j \in \mathcal{Z}$ ($1 < j \le r$):** faces the exact same obstruction as $c_1$ (it can still shade intermediate buyers $u \in (c_j, \theta_{k-1}(1)]$), and collapsing it to $c_0$ also lowers $M$ while removing its shading term and increasing $E(u)$.
- **Deleting an interior cost $c_j$ with $j > r$:** cannot apply because $n_K(\theta_j(1)) > 0$, so $c_j$ contributes strictly positively to $S$.
- **Deleting $c_{k-1}$:** cannot apply because $k - 1 \notin \mathcal{Z}$ (Proposition 4(2)).
- **Status of ruling out $1 \le r \le k - 3$ at $K = K_D^{(k)}$:** `[OPEN]` for general $k \ge 7$ (settled by finite polynomial certificates for $k = 4, 5, 6$ in [four-cost/SHARP.md](../../four-cost/SHARP.md) §6, `five-cost/INACTIVE.md`, `six-cost/INACTIVE.md`, and ruled out for $k = 3$ in [PROOF.md] / [K234-EQUALITY.md](../../continuous/rate/K234-EQUALITY.md) §2). Note that Theorem 6 only refutes naive reduction under $\tau < \gamma_{k-1}$; it does NOT exhibit a violation of $S(C; K_D^{(k)}) \le 1$ at $K = K_D^{(k)}$.

---

## 4. Coincident, zero-mass, and boundary cases (`[PROVED]`)

For completeness, list every degenerate case when starting from an arbitrary seller $C$ with $|\operatorname{supp}(C)| \le k$ and arbitrary independent buyer $V \ge 0$ with $\mathbb{E}[V] < \infty$, $W^* > 0$, under adverse ties:

1. **Zero-mass or coincident atoms ($f_i = 0$ or $c_i = c_{i+1}$):** Merge coincident atoms (adding probabilities) and drop zero-mass points. This strictly reduces the number of distinct support points to $\le k - 1$, yielding $\sup_R W_R / W^* \ge \gamma_{k-1} > \tau$ when $\tau < \gamma_{k-1}$.
2. **Deterministic seller ($|\operatorname{supp}(C)| = 1$):** Reserve $R = c_0$ achieves first best ($\gamma_1 = 1 > \tau$).
3. **Positive minimum cost ($c_0 > 0$):** Covered exactly by Step 1 of Theorem 3; $(W')^* = W^* - c_0 > 0$, all reserves $R < c_0$ are equivalent to $R = c_0$ (zero acceptance probability for $p < c_0$, opt-out gives same loss).
4. **Top cost at or above buyer value ($v \le c_{k-1}$, including $v = c_{k-1}$):** Covered by $N_K(c_{k-1}) < 1$ (Theorem 3, item 2). Even if $V$ is unbounded above, the canonical test (2) is purely pointwise in $v > c_{k-1}$, and any failing $H > c_{k-1}$ is finite and satisfies $H < c_{k-1} / f_{k-1}$ (Theorem 3, item 3), so no boundedness of $\operatorname{supp}(V)$ is needed.
5. **Tie endpoints ($\theta_i(u) = 0$ or $\theta_i(u) = c_j$):** Because $N_K$ is continuous and atomless on $[0, c_{k-1}]$ with $N_K(0) = 0$ ([finite-support/THEOREM.md](../../finite-support/THEOREM.md)), the values of the indicators at single endpoints $\theta_i(u) = c_j$ do not affect $N_K(\theta_i(u))$ or the integral $\int_{[0, c_j]} L(R, u) \, dN_K(R)$. When $\theta_i(1) = 0$ (even if $I_i(1) = \{0\}$), $n_K(\theta_i(1)) = n_K(0) = 0$ holds identically.
6. **Boundary $\ell_C = c_1$ or $\ell_C > c_1$:** Ruled out unconditionally by Theorem 3, item 4 ($c_1 > \ell_C$).

---

## 5. Summary table

| Statement | Scope | Status |
|---|---|---|
| $K_D^{(k)} < K_D^{(k-1)}$, $\tau_D^{(k)} < \tau_D^{(k-1)}$, interior attainment, $d < K_D^{(k)} s$ | All $k \ge 3$ ($k \ge 2$ for attainment) | `[PROVED]` (reuses [FAMILY-INTERIOR.md](../../continuous/rate/FAMILY-INTERIOR.md), [LAST-SPLIT.md](../../continuous/rate/LAST-SPLIT.md)) |
| $\gamma_2 = \tau_D^{(2)}$, $K_D^{(2)} = \min_a \frac{1+2a^{3/2}+a^2}{a(1-a)} \in [6.7, 6.73)$ | $k = 2$ | `[PROVED]` (computer-free) |
| $K_D^{(k)} \le K_D^{(3)} < 57/10 \le K_D^{(2)} - 1$ | All $k \ge 3$ | `[PROVED]` (explicit rational witness) |
| $\tau_D^{(k)} < \gamma_{k-1}$ | All $k \ge 3$ | `[CONDITIONAL]` on $\mathrm{IH}(k-1): \gamma_{k-1} = \tau_D^{(k-1)}$ (not implied by $\gamma_k < \gamma_{k-1}$ alone) |
| Translation, $|\operatorname{supp}|=k$, $c_1 > \ell_C$, $N_K(c_{k-1}) < 1$, recursive cap (3), high test $S > 1$ at $H = 1$ | All $k \ge 2$, $\tau < \gamma_{k-1}$ | `[PROVED]` |
| $\mathcal{Z} = \{1, \dots, r\}$ ($r \le k - 2$); impossible if $\theta_{k-1}(1) \le c_1$ | All $k \ge 3$, $\tau < \gamma_{k-1}$ | `[PROVED]` |
| $r = k - 2$ (`onlytop`) impossible | All $k \ge 3$, $K \le 57/10$ (incl. $K_D^{(k)}$) | `[PROVED]` (computer-free) |
| Naive deletion/collapsing of inactive $c_1$ when $\ell_C < c_1 < \theta_{k-1}(1)$ | $\tau < \gamma_{k-1}$ | `[OBSTRUCTION / COUNTEREXAMPLE]` (exact rational $k=3$ at $K = 67/10$) |
| Ruling out $1 \le r \le k - 3$ at $K = K_D^{(k)}$ | $k \ge 7$ | `[OPEN]` (certificates for $k=4,5,6$; asymptotic for $k \ge k_0$) |
