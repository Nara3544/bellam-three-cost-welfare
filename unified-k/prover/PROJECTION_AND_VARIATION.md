# Finite-$k$ Projections, Adjoint Variations, Primal Variations, and Candidate Closing Conditions

**Status summary.** Every identity, sufficient condition, counterexample, and open gap below is explicitly labeled. Pure-stdlib exact rational checks live in [verify_identities.py](verify_identities.py). Throughout, $k \ge 2$, $m := k - 1$, $0 = c_0 < c_1 < \cdots < c_m < 1$, $f_i > 0$, $F_i = \sum_{l=0}^i f_l$, $a_i = f_i / F_i \in (0, 1)$, $P_0 = 1$, $P_i = \prod_{j=1}^i (1 - a_j)$, $q = P_m = f_0$, $Y_0 = 1$, $Y_i = (1 - c_i) / P_i > 0$ ($1 \le i \le m$), $\rho_i = a_i / (1 - a_i)$, $M = \sum_{i=1}^m f_i c_i = q d$, $d = \sum_{i=1}^m a_i (1/P_i - Y_i)$, $\tau \in (0, 1)$, $\lambda = 1 - \tau$, and $K = \tau / \lambda$.

---

## 1. Contact / bypass projection and hazard-adjusting alternatives

### 1.1 Fixed-hazard contact projection $\widetilde Y_i := \max_{i \le r \le m} Y_r$

Given any $k$-cost seller $(a, Y)$ with $0 = c_0 < c_1 < \cdots < c_m < 1$ (equivalently $P_i Y_i < P_{i-1} Y_{i-1}$ for all $1 \le i \le m$), define
$$
\widetilde Y_i := \max_{i \le r \le m} Y_r \qquad (1 \le i \le m),
$$
holding the hazards $a_1, \dots, a_m$ (hence $P_i$, $q$, $f_i$, $F_i$) fixed. Put $\widetilde c_0 := 0$ and $\widetilde c_i := 1 - P_i \widetilde Y_i$.

#### Proposition 1 (`[PROVED]`, exact geometry and transformation formulas)

1. **Exact support/range condition:** $0 < \widetilde c_1 < \widetilde c_2 < \cdots < \widetilde c_m < 1$ holds **if and only if** $\max_{1 \le i \le m} Y_i < 1/P_1$. More precisely, $\max_{1 \le i \le m} Y_i < 1$ (equivalently $\theta_1(1) > 0$, by [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Proposition 4) is the exact condition under which $c_0 = 0$ is **not** bypassed at $H = 1$ ($\widetilde Y_1 < 1 = Y_0$, so $\widetilde \theta_1(1) > 0$). If $1 \le \max_{1 \le i \le m} Y_i < 1/P_1$, then $0 < \widetilde c_1 < \cdots < \widetilde c_m < 1$ still holds, while $c_0 = 0$ is bypassed at $H = 1$ ($\widetilde Y_1 \ge 1 = Y_0$); if $\max_{1 \le i \le m} Y_i \ge 1/P_1$, then $\widetilde c_1 \le 0$ leaves $(0, 1)$.
2. **Exact cost, mean, and gain shifts (assuming $\max_i Y_i < 1$):**
   $$
   \widetilde c_i = c_i - P_i(\widetilde Y_i - Y_i) \le c_i, \qquad
   \widetilde M = M - q \sum_{i=1}^{m} a_i(\widetilde Y_i - Y_i) \le M, \qquad
   \widetilde d = d - \sum_{i=1}^{m} a_i(\widetilde Y_i - Y_i) \le d,
   $$
   and $\widetilde E(v) = E(v) + \sum_{i=1}^m f_i \big[(v - \widetilde c_i)^+ - (v - c_i)^+\big] \ge E(v)$ for all $v \ge 0$.
3. **Exact high-threshold jump (assuming $\max_i Y_i < 1$):** For each $1 \le i \le m$, define the preceding contact index $p(i) := \max\{l \in \{0, \dots, i - 1\} : Y_l \ge \widetilde Y_i\}$ (well-defined since $Y_0 = 1 > \widetilde Y_i$). Under adverse ties at $H = 1$,
   $$
   \theta_i(1) = 1 - P_{p(i)} \widetilde Y_i, \qquad
   \widetilde \theta_i(1) = \widetilde U_i = 1 - P_{i-1} \widetilde Y_i,
   $$
   so
   $$
   \widetilde \theta_i(1) - \theta_i(1) = \big(P_{p(i)} - P_{i-1}\big)\widetilde Y_i \ge 0,
   \tag{1}
   $$
   with strict inequality iff $p(i) < i - 1$ (i.e., iff $c_{i-1}$ is bypassed relative to $\widetilde Y_i$).
   *(Subtle adverse-tie remark: whenever $Y_{i-1} < Y_i$ is bypassed, in the projected seller $\widetilde Y_{i-1} = \widetilde Y_i$, so $(1 - \widetilde c_{i-1}) F_{i-1} = (1 - \widetilde c_i) F_i$; under adverse ties, bidding $\widetilde c_{i-1}$ beats $\widetilde c_i$ and misses $\widetilde c_i$, yielding $\widetilde \theta_i(1) = \widetilde c_{i-1} = 1 - P_{i-1} \widetilde Y_i$, **not** $\theta_i(1)$!)*
4. **Exact high-weight change:** $\widetilde f_i(1 - \widetilde c_i) = q a_i \widetilde Y_i \ge q a_i Y_i = f_i(1 - c_i)$.
5. **Exact difference in $S$ and sign condition:**
   $$
   S(a, \widetilde Y; K) - S(a, Y; K)
   = q \sum_{i=1}^{m} a_i \Big[
     (\widetilde Y_i - Y_i) n_K^{\widetilde Y}(\widetilde \theta_i(1))
     + Y_i \big(n_K^{\widetilde Y}(\widetilde \theta_i(1)) - n_K^{\widetilde Y}(\theta_i(1))\big)
     + Y_i \big(n_K^{\widetilde Y}(\theta_i(1)) - n_K^Y(\theta_i(1))\big)
   \Big].
   \tag{2}
   $$
   The first two bracketed terms are always $\ge 0$ (since $\widetilde Y_i \ge Y_i$, $\widetilde \theta_i(1) \ge \theta_i(1)$, and $n_K^{\widetilde Y}$ is nondecreasing). A **sufficient** condition for $S(a, \widetilde Y; K) \ge S(a, Y; K)$ is $n_K^{\widetilde Y}(\theta_i(1)) \ge n_K^Y(\theta_i(1))$ for all active $i$, or more generally nonnegativity of the weighted sum (2).
   At the prefix recursion level, for any $u > 0$,
   $$
   \widetilde E(u)\big(\widetilde \psi_K(u) - \psi_K(u)\big)
   = q \sum_{i=1}^m a_i(\widetilde Y_i - Y_i)
     + \big(\widetilde E(u) - E(u)\big)\big(K - \psi_K(u)\big)
     + \sum_{j: \widetilde c_j < u} f_j(u - \widetilde c_j) n_K^{\widetilde Y}(\widetilde t_j(u))
     - \sum_{j: c_j < u} f_j(u - c_j) n_K^Y(\theta_j(u)).
   \tag{3}
   $$
   Notice that shifting a bypassed $c_j$ left to $\widetilde c_j$ lowers $\widetilde t_j(u) = \widetilde c_j - \rho_j(u - \widetilde c_j) = t_j(u) - (c_j - \widetilde c_j)/(1 - a_j)$, which can make the last difference in (3) negative!

*Proof.* Items 1–2 follow immediately from $\widetilde c_i = 1 - P_i \widetilde Y_i$ and $\widetilde Y_1 \ge \cdots \ge \widetilde Y_m > 0$ (which gives $P_i \widetilde Y_i < P_{i-1} \widetilde Y_{i-1}$ strictly). For item 3, at $H = 1$ and $R < c_i$, a bid $< c_i$ misses $c_i$ iff it weakly beats $\max_{r \ge i} (1 - c_r) F_r = q \widetilde Y_i$. Every cost $l$ with $p(i) < l < i$ has profit $q Y_l < q \widetilde Y_i$, so no reserve in $[c_{p(i)+1}, c_i)$ can beat $q \widetilde Y_i$; for $R \in [c_{p(i)}, c_{p(i)+1})$, bidding $R$ gives $(1 - R) F_{p(i)} \ge q \widetilde Y_i \iff R \le 1 - P_{p(i)} \widetilde Y_i$ (which lies in $[c_{p(i)}, c_{p(i)+1})$ because $Y_{p(i)} \ge \widetilde Y_i > Y_{p(i)+1}$). For $\widetilde Y$, every index is a contact, so $\widetilde \theta_i(1) = \widetilde U_i = 1 - P_{i-1} \widetilde Y_i$ (using adverse ties when $\widetilde Y_{i-1} = \widetilde Y_i$). Items 4–5 are algebraic identities (for (3), expand $\widetilde E(\widetilde \psi_K - K) - E(\psi_K - K)$ and rearrange). $\square$

### Corollary 1.1 (`[PROVED]`, $k = 3$ unconditional bypass projection)

For $k = 3$, any $K > 0$, and any $(a_1, a_2, Y_1, Y_2)$ with $\max(Y_1, Y_2) < 1$ and $0 < c_1 < c_2 < 1$, we have $S(a, \widetilde Y; K) \ge S(a, Y; K)$.

*Proof.* Only $Y_1 < Y_2$ is nontrivial; then $\widetilde Y_1 = \widetilde Y_2 = Y_2$, $\theta_1(1) = \theta_2(1) = 1 - Y_2 =: X < \widetilde c_1 = \widetilde \theta_2(1)$, and $X < c_1$. On $(0, \widetilde c_1]$, $n_K^{\widetilde Y}(u) = (K - \widetilde d/u)^+ \ge (K - d/u)^+ = n_K^Y(u)$ since $\widetilde d < d$. Hence $n_K^{\widetilde Y}(\theta_i(1)) \ge n_K^Y(\theta_i(1))$ for both $i = 1, 2$, and (2) is nonnegative. $\square$

### Theorem 1.2 (`[OBSTRUCTION / COUNTEREXAMPLE]`, $S(a, \widetilde Y; K) \ge S(a, Y; K)$ fails for $k = 4$)

For $k = 4$ and $K = 517/100$, the exact rational instance
$$
a = \Big(\frac{68}{1000}, \frac{331}{1000}, \frac{240}{1000}\Big), \qquad
Y = \Big(\frac{829}{1000}, \frac{968}{1000}, \frac{800}{1000}\Big), \qquad
\widetilde Y = \Big(\frac{968}{1000}, \frac{968}{1000}, \frac{800}{1000}\Big)
$$
satisfies $0 < c_1 < c_2 < c_3 < 1$, $\max_i Y_i < 1$, $0 < \widetilde c_1 < \widetilde c_2 < \widetilde c_3 < 1$, and strictly reverses the inequality:
$$
S(a, Y; K) \ge 0.42549488 > 0.41983491 \ge S(a, \widetilde Y; K)
\qquad (\text{gap} \ge 0.00565996).
$$

*Exact rational proof (zero grid error; verified in [verify_identities.py](verify_identities.py), Check 7).*
Here $\theta_1(1) = \theta_2(1) = 32/1000$, $\widetilde \theta_1(1) = 32/1000$, and (by the exact adverse tie $(1 - \widetilde c_1) F_1 = (1 - \widetilde c_2) F_2$) $\widetilde \theta_2(1) = \widetilde c_1 \approx 0.09782$. Crucially, $\widetilde c_1 < \widetilde \ell \approx 0.10291 < \ell \approx 0.10474$, so costs $1$ and $2$ are **strictly inactive at $H = 1$ in both sellers**, leaving only $i = 3$ (with common $\theta_3(1) = \widetilde \theta_3(1) \approx 0.50119$).
- **Original lower bound:** At $u = \theta_3(1)$, $c_1$ is *not* bypassed ($(u - c_1) F_1 > (u - c_2) F_2 > (u - c_3) F_3$), with $\ell < t_1(u) \approx 0.20739 < c_1 < t_2(u) \approx 0.34462 < c_2$ and $\ell < t_1(t_2(u)) \approx 0.21882 < c_1$. Evaluating the exact rational $\psi_K(u)$ using $n_K(t_1(u)) = K - M/(f_0 t_1(u))$ and $n_K(t_2(u)) \ge \psi_K(t_2(u))$ gives $S(a, Y; K) \ge 0.42549488$.
- **Projected upper bound:** Because $\widetilde c_1 < \widetilde \ell$, we have $n_K^{\widetilde Y} \equiv 0$ on $[0, \widetilde c_1]$, and on $[\widetilde c_1, c_2]$ we have $n_K^{\widetilde Y}(v) = \max(0, K - \widetilde M / (f_0 v + f_1(v - \widetilde c_1)))$ identically. Splitting $[c_2, \theta_3(1)]$ into $25$ rational subintervals $[v_r, v_{r+1}]$ and bounding $n_K^{\widetilde Y}(\widetilde t_2(v)) \le C_2 := n_K^{\widetilde Y}(\widetilde t_2(v_r))$ (while $\widetilde t_1(v) < \widetilde c_1 < \widetilde \ell$ gives zero) yields an increasing rational upper envelope $B_3(v) = K + (f_2(v - c_2) C_2 - \widetilde M) / (f_0 v + f_1(v - \widetilde c_1) + f_2(v - c_2)) \le B_3(v_{r+1})$, giving $S(a, \widetilde Y; K) \le 0.41983491 < S(a, Y; K)$. $\square$

*(Mechanism & numerical note: when $\widetilde c_1 > \widetilde \ell$, the extra adverse-tie term $q a_2 \widetilde Y_2 n_K^{\widetilde Y}(\widetilde c_1) > 0$ jumps up massively; in our random sweep of $k = 4$ bypasses with $\widetilde c_1 \le \widetilde \ell$, $45/198$ violated $S(\widetilde Y) \ge S(Y)$, whereas for random $k = 4$ with $\widetilde c_1 > \widetilde \ell$ and active $\theta_1(1) > \ell$, no violation survived fine-grid verification. Whether $S(a, \widetilde Y; K) \ge S(a, Y; K)$ holds whenever $\theta_1(1) > \ell$ and $\max_i Y_i < 1$ is `[OPEN]`.)*

### 1.2 Alternative projections (handling $\max_i Y_i \ge 1$, mean preservation, and level-space projection)

1. **Capped projection when $\max_i Y_i \ge 1$ (`[PROVED]` geometry):** Define $\widehat Y_i := \min(1, \max_{i \le r \le m} Y_r)$. Then $1 \ge \widehat Y_1 \ge \cdots \ge \widehat Y_m > 0$ and $0 < \widehat c_1 < \cdots < \widehat c_m < 1$ always (for $Y_r \ge 1$, $\widehat Y_r = 1 < Y_r$ raises cost $\widehat c_r = 1 - P_r > c_r$, so $\widehat M$ may increase rather than decrease, and no universal $S(\widehat Y) \ge S(Y)$ holds).
2. **Mean-preserving $a_1$-adjusted contact projection (`[PROVED]` existence & uniqueness, assuming $\max_i Y_i < 1$):** Keep $\widetilde Y_i = \max_{r \ge i} Y_r$ and $a_2, \dots, a_m$ fixed, and vary $a_1 \in (0, 1)$. For $i \ge 2$, $f_i = a_i \prod_{j > i}(1 - a_j)$ is **independent of $a_1$**; $f_1 = a_1 \prod_{j > 1}(1 - a_j)$ increases with $a_1$ while $f_0 = (1 - a_1)\prod_{j > 1}(1 - a_j)$ decreases, and every cost $\widetilde c_i(a_1) = 1 - (1 - a_1) \widetilde Y_i \prod_{2 \le j \le i}(1 - a_j)$ strictly increases in $a_1$. Hence $\widetilde M(a_1) = \sum_{i=1}^m f_i \widetilde c_i(a_1)$ is continuous and strictly increasing in $a_1$, with $\widetilde M(a_1^{\mathrm{orig}}) = \widetilde M \le M$ and $\lim_{a_1 \uparrow 1} \widetilde M(a_1) = 1 > M$. Therefore there is a **unique** $\widetilde a_1 \in [a_1^{\mathrm{orig}}, 1)$ preserving the exact seller mean $\widetilde M(\widetilde a_1) = M$ and support $\le k$. *(Wait: its effect on $S$ is not monotone in general, because increasing $a_1$ shrinks $q$ and lowers $Y_0 = 1$ weight while raising $f_1$ and $\widetilde c_i$.)*
3. **Mean-preserving $Y$-scaling (`[PROVED]` formula):** Keeping $a$ fixed, replace $\widetilde Y_i$ by $\beta \widetilde Y_i$ with $\beta := (\sum_{i=1}^m a_i Y_i) / (\sum_{i=1}^m a_i \widetilde Y_i) \in (0, 1]$. This restores $d(\beta \widetilde Y) = d(Y)$ and $M(\beta \widetilde Y) = M(Y)$ identically and preserves the contact ordering $1 > \beta \widetilde Y_1 \ge \cdots \ge \beta \widetilde Y_m > 0$ and support $\le k$, at the cost of lowering every high profit by $\beta$ (which can decrease $S$ when a seller is close to diagonal).
4. **Comparison with the level-space projection of [continuous/global/BRIDGE.md](../../continuous/global/BRIDGE.md) §1 (`[PROVED]` structural contrast):** Mapping $z = E(r)$, $x(z) = 1/F(r(z))$, $P_0(z) = (1 - r(z))/x(z)$, $P(z) = \max_{u \in [z, S]} P_0(u)$ and solving $(\log \bar Y)' = -1/P$ backwards from $[t, S]$ gives a seller $\bar F$ that preserves the exact level curve $\bar E(\bar r(z)) = z$, satisfies $\bar m \le m$ ($\Delta = m - \bar m \ge 0$), makes all types post (yielding the exact posting prefix density $D(z)$ and $J_{\mathrm{bar}} \le H/A - \mu_* \Delta$), **but replaces each discrete hole $\{P > P_0\}$ by a continuous density interval**, destroying finite support $|\operatorname{supp}| \le k$! Thus it cannot be applied directly inside a finite-$k$ induction without controlling the rounding/hole error (which is precisely why [BRIDGE.md](../../continuous/global/BRIDGE.md) needs its startup-hole certificate and [CONTACT.md](../../continuous/rate/CONTACT.md) works asymptotically as $k \to \infty$).

---

## 2. Exact finite-$k$ first-order variations on the ordered contact cone (adjoint posting functional)

Fix $a \in (0, 1)^m$ and $K > 0$. Consider the ordered contact cone
$$
\mathcal{C}_k := \big\{Y \in \mathbb{R}^m : 1 > Y_1 \ge Y_2 \ge \cdots \ge Y_m > 0,\;\; K(1 - Y_1) \ge d(a, Y)\big\},
$$
on the subdomain where $n_{\mathrm{raw}}$ is nondecreasing on $[s, U_m]$ ($s := 1 - Y_1$, $U_i := 1 - P_{i-1} Y_i$), so $n_K = n_{\mathrm{raw}}$ on $[s, U_m]$ and $S(a, Y; K) = S_{\mathrm{raw}}(a, Y; K) = q \sum_{i=1}^m a_i Y_i n_{\mathrm{raw}}(U_i)$.

To handle both the strict interior ($Y_1 > \cdots > Y_m$, where $U_i > c_{i-1}$ creates a child of rank $i - 1$) and any boundary ties ($Y_i = Y_{i-1}$, including the diagonal) seamlessly, index the **full descending binary tree**
$$
\mathcal{T}_k^{\mathrm{full}} := \big\{(i_1, \dots, i_r) : 0 \le r \le m,\; m \ge i_1 > i_2 > \cdots > i_r \ge 1\big\},
\qquad |\mathcal{T}_k^{\mathrm{full}}| = 2^{k-1}.
$$
For $w \in \mathcal{T}_k^{\mathrm{full}}$ with last rank $\mathrm{last}(w) = i$ (and $v_{()} := 1$), set $v_{(i)} := U_i = 1 - P_{i-1} Y_i$ and recursively $v_{(w, l)} := t_l(v_w) = U_l + \rho_l(1 - v_w)$ for $1 \le l < i$ (verify: $U_l + \rho_l(1 - v) = 1 - P_{l-1} Y_l + \rho_l(1 - v) = c_l - \rho_l(v - c_l)$ since $1 - P_{l-1} Y_l = (1 - P_l Y_l) - a_l P_{l-1} Y_l = c_l - \rho_l(1 - c_l)$). Thus $v_w$ is an explicit affine function of $Y$, with
$$
\frac{\partial v_{(w, l)}}{\partial Y_j} = -P_{l-1}\delta_{jl} - \rho_l \frac{\partial v_w}{\partial Y_j}
\qquad \Big(\text{and } \frac{\partial v_{()}}{\partial Y_j} = 0\Big).
\tag{4}
$$
Assign weights $w_{()} := 1$ and $w_{(w, l)} := w_w f_l(v_w - c_l) / E(v_{(w, l)}) \ge 0$ (where $E(v_u) := \sum_{r=0}^{\mathrm{last}(u)-1} f_r(v_u - c_r) > 0$ — strictly positive even when $v_{(i, i-1)} = c_{i-1}$ at a tie $Y_i = Y_{i-1}$, where $w_{(i, i-1)} = 0$ smoothly!). Write $n_w := n_{\mathrm{raw}}(v_w)$ and $n_w' := n_{\mathrm{raw}}'(v_w)$ (the one-sided/rational derivative of the row-$\mathrm{last}(w)$ rational expression; it is well-defined and finite everywhere on $\mathcal{C}_k$ because every denominator $E(v_w) \ge q s > 0$).

### Theorem 2 (`[PROVED]`, exact finite-$k$ adjoint formula, all $k \ge 2$)

Define the **finite-$k$ discrete posting functional** at index $j \in \{1, \dots, m\}$ by
$$
\begin{aligned}
J_j^{(k)}(a, Y; K)
:= &\underbrace{\Big[n_{(j)} + \sum_{\substack{w \ne () \\ \mathrm{last}(w) > j}} w_w n_{(w, j)}\Big]}_{\text{discrete } (1 + Y) n}
   + \underbrace{\Big[\sum_{w \ne ()} w_w + \sum_{\substack{w \ne () \\ \mathrm{last}(w) > j}} w_w (K - n_w)\Big]}_{\text{discrete } D / \lambda} \\
   &- \underbrace{\Big[\frac{1 - c_j}{1 - a_j} n_{(j)}' + \sum_{\substack{w \ne () \\ \mathrm{last}(w) > j}} w_w \frac{v_w - c_j}{1 - a_j} n_{(w, j)}'\Big]}_{\text{discrete } w n'}.
\end{aligned}
\tag{5}
$$
Then on $\mathcal{C}_k$ (as partial derivatives of the rational function $S_{\mathrm{raw}}(a, Y; K)$, including one-sided derivatives at ties $Y_i = Y_{i-1}$ and $K s = d$):
1. **Exact $Y$-gradient (zero $o(1)$ terms):**
   $$
   \frac{\partial S_{\mathrm{raw}}}{\partial Y_j} = q a_j J_j^{(k)}(a, Y; K), \qquad
   \frac{\partial S_{\mathrm{raw}}}{\partial c_j}\Big|_{f\text{ fixed}} = -f_j J_j^{(k)}(a, Y; K)
   \qquad (1 \le j \le m).
   \tag{6}
   $$
2. **Exact ratio and switch derivatives** (in coordinates $Y_1 = 1 - s$, $Y_{i+1} = R_i Y_i$, $W_i = a_i Y_i$, $1 \le r \le m - 1$):
   $$
   \frac{\partial S_{\mathrm{raw}}}{\partial R_r} = \frac{q}{R_r} \sum_{i=r+1}^{m} W_i J_i^{(k)}, \qquad
   \frac{\partial S_{\mathrm{raw}}}{\partial s} = -\frac{q}{1 - s} \sum_{i=1}^{m} W_i J_i^{(k)}.
   \tag{7}
   $$
3. **Exact mixed directional derivative** $\mathcal{D}_r^{(\alpha)} := R_r \partial_{R_r} + \alpha (1 - s) \partial_s$ ($\alpha \in [0, 1)$, as in [six-cost/LOCAL.md](../../six-cost/LOCAL.md) §3):
   $$
   \mathcal{D}_r^{(\alpha)} S_{\mathrm{raw}}
   = q \left[(1 - \alpha) \sum_{i=r+1}^{m} W_i J_i^{(k)} - \alpha \sum_{i=1}^{r} W_i J_i^{(k)}\right].
   \tag{8}
   $$
4. **Exact mean-preserving two-node squeeze:** Since $d = \sum_{i=1}^m a_i(1/P_i - Y_i)$, a tangent vector satisfying $a_{j-1} \dot Y_{j-1} + a_j \dot Y_j = 0$ with $\dot Y_{j-1} = -1/a_{j-1}$, $\dot Y_j = +1/a_j$ ($2 \le j \le m$, all other $\dot Y_i = 0$) preserves $M = q d$ exactly and yields
   $$
   \dot S_{\mathrm{raw}} = q \big(J_j^{(k)} - J_{j-1}^{(k)}\big).
   \tag{9}
   $$

*(Exact continuum dictionary: multiplying (5) by $\lambda = 1/(1 + K)$, setting $N_w = \lambda n_w$, and letting $a_j \to 0$ with $v_{(w, j)} \to c_j$ turns the three brackets of (5) into $(1 + Y(c_j)) N(c_j)$, $\lambda b + \int_{(c_j, 1)} (\tau - N(v)) \, dQ(v) = D(c_j)$, and $w(c_j) N'(c_j)$, recovering $J(s) = (1 + Y) N + D - w N'$ of [continuous/POSTING.md](../../continuous/POSTING.md) eq. (6) symbol for symbol!)*

*Proof.*
Introduce the Lagrangian with Lagrange multipliers (adjoint variables) $\mu_w$ for each nonroot raw equation $\Phi_w := E(v_w) n_w - K E(v_w) + M - \sum_{l < \mathrm{last}(w)} f_l(v_w - c_l) n_{(w, l)} = 0$:
$$
\mathcal{L}(Y, n) := \sum_{i=1}^m f_i(1 - c_i) n_{(i)} - \sum_{w \in \mathcal{T}_k^{\mathrm{full}} \setminus \{()\}} \mu_w \Phi_w.
$$
Setting $\partial \mathcal{L} / \partial n_w = 0$ yields the top-down adjoint recursion $\mu_{(i)} = f_i(1 - c_i) / E(U_i) = w_{(i)}$ and $\mu_{(w, l)} = \mu_w f_l(v_w - c_l) / E(v_{(w, l)}) = w_{(w, l)}$. Thus the adjoint weights $\mu_w$ are **precisely the threshold-tree buyer weights $w_w$**!

Since $\Phi_w(Y, n_{\mathrm{raw}}(Y)) \equiv 0$, by the envelope theorem $\partial S_{\mathrm{raw}} / \partial Y_j = (\partial \mathcal{L} / \partial Y_j)|_{n = n_{\mathrm{raw}}(Y)}$ (holding all $n_w$ fixed). Note that for each $w \ne ()$ with $i = \mathrm{last}(w)$, $E(v_w) = F_{i-1} v_w - \sum_{l=1}^{i-1} f_l c_l$, $\partial c_l / \partial Y_j = -P_l \delta_{jl}$, $f_j P_j = q a_j$, and $\partial M / \partial Y_j = -q a_j$, so $\partial E(v_w)/\partial Y_j = F_{i-1}(\partial v_w/\partial Y_j) + q a_j \mathbf{1}_{\{j < i\}}$. Differentiating $\mathcal{L}$ with respect to $Y_j$ gives:
$$
\frac{\partial S_{\mathrm{raw}}}{\partial Y_j}
= q a_j n_{(j)}
  + q a_j \sum_{w \ne ()} w_w
  + q a_j \sum_{\substack{w \ne () \\ \mathrm{last}(w) > j}} w_w \big(K - n_w + n_{(w, j)}\big)
  + \sum_{w \ne ()} w_w \Big[(K - n_w) F_{\mathrm{last}(w)-1} + \sum_{l < \mathrm{last}(w)} f_l n_{(w, l)}\Big] \frac{\partial v_w}{\partial Y_j}.
$$
Now differentiate the raw row-$\mathrm{last}(w)$ equation with respect to $v_w$:
$$
(K - n_w) F_{\mathrm{last}(w)-1} + \sum_{l < \mathrm{last}(w)} f_l n_{(w, l)}
= E(v_w) n_w' + \sum_{l < \mathrm{last}(w)} f_l(v_w - c_l) \rho_l n_{(w, l)}'.
$$
Multiply by $w_w$ and use $w_w f_l(v_w - c_l) = w_{(w, l)} E(v_{(w, l)})$: the final sum becomes
$$
\sum_{u \ne ()} w_u E(v_u) n_u' \frac{\partial v_u}{\partial Y_j}
+ \sum_{\substack{w \ne () \\ l < \mathrm{last}(w)}} w_{(w, l)} E(v_{(w, l)}) n_{(w, l)}' \rho_l \frac{\partial v_w}{\partial Y_j}
= \sum_{u \ne ()} w_u E(v_u) n_u' \Big(\frac{\partial v_u}{\partial Y_j} + \rho_{\mathrm{last}(u)} \frac{\partial v_{\mathrm{parent}(u)}}{\partial Y_j}\Big),
$$
since $\partial v_{()} / \partial Y_j = 0$. By (4), the parenthesis equals $-P_{j-1} \mathbf{1}_{\{\mathrm{last}(u) = j\}}$. Finally, for every $u = (w, j)$ (including $w = ()$), $P_{j-1} w_u E(v_u) = P_{j-1} w_w f_j(v_w - c_j) = q a_j (P_{j-1}/P_j) w_w (v_w - c_j) = q a_j w_w (v_w - c_j)/(1 - a_j)$. Substituting proves (5) and the first identity in (6). The second uses $\partial Y_j / \partial c_j = -1/P_j$ and $q a_j / P_j = f_j$. Equations (7)–(9) follow immediately from the chain rule ($\partial_{R_r} Y_i = \mathbf{1}_{\{i > r\}} Y_i / R_r$, $\partial_s Y_i = -Y_i / (1 - s)$). $\square$

*(Exact verification: dual-number `Fraction` checks for $k = 2, 3, 4$, both off-diagonal and on-diagonal, pass identically in [verify_identities.py](verify_identities.py), Check 8; floating-point finite-difference checks for $k = 2, 3, 4, 5, 6$ agree to $\le 1.2 \times 10^{-9}$.)*

### Empirical behavior of $J_j^{(k)}$, $E(c_j)^2 J_j^{(k)}$, and $E(U_j)^2 J_j^{(k)}$ (`[NUMERICAL EVIDENCE — NOT PROOF]`)

From floating-point evaluation of (5) at the near-optimal diagonals and across the active boxes of [five-cost/LOCAL.md](../../five-cost/LOCAL.md) and [six-cost/LOCAL.md](../../six-cost/LOCAL.md):

1. **Failure of naive $J_j^{(k)}$ monotonicity (and of mean-preserving two-node squeeze):** At the near-optimal $k = 6$ witness from [six-cost/SHARP.md](../../six-cost/SHARP.md) ($K = 4.73905$, $S \approx 0.999999$),
   $$
   J^{(6)} \approx (-16.0325,\; -0.8060,\; 2.9961,\; 3.8158,\; 3.7347), \qquad
   E(c_j)^2 J_j^{(6)} \approx (-0.13529,\; -0.01573,\; 0.11368,\; 0.24824,\; 0.38173).
   $$
   Here $J_5^{(6)} < J_4^{(6)}$, so the mean-preserving squeeze (9) at $(4, 5)$ is **strictly negative** even at the optimum!
2. **Failure of $E(c_j)^2 J_j^{(k)}$ monotonicity off-diagonal at $k = 6$:** In $2{,}377$ active random samples from the $k = 6$ box of [six-cost/LOCAL.md](../../six-cost/LOCAL.md) ($K = 4.73906$), $E(c_j)^2 J_j^{(6)}$ failed strict increase $60$ times (always when $J_1, J_2 < 0$ and $a_2 \gg a_1$, e.g., $E(c_j)^2 J_j^{(6)} \approx (-0.193, -0.302, 0.131, 0.360, 0.551)$ with $J^{(6)} \approx (-44.98, -12.65, 2.59, 4.18, 4.79)$). In the same $2{,}377$ samples, **$E(U_j)^2 J_j^{(6)}$ had $0/2377$ failures** (since $n_{(j)}'$ is evaluated near $U_j$ rather than $c_j$), though in $2{,}955$ active $k = 5$ local samples $E(U_j)^2 J_j^{(5)}$ had $1/2955$ failure while $E(c_j)^2 J_j^{(5)}$ had $0/2955$.
3. **Zero failures of single-crossing:** Across all $2{,}955$ ($k = 5$ local), $2{,}377$ ($k = 6$ local), $2{,}695$ ($k = 5$ local with $S > 1$ at $K = 5.2$), and $1{,}559$ ($k = 6$ local with $S > 1$ at $K = 5.0$) samples, the **single-crossing** property of $J^{(k)}$ (Definition in §4 below) and the suffix-sum dichotomy had **$0$ failures**. *(Again, numerical evidence only — NOT a proof!)*

---

## 3. Exact finite-$k$ primal variation (generalizing [CONTACT.md](../../continuous/rate/CONTACT.md) eq. (3) and [THEOREM.md](../../continuous/rate/THEOREM.md) eq. (2))

Let $F_{\mathrm{old}}$ be a $k$-cost contact seller on $0 = c_0 < c_1 < \cdots < c_m \le R_0 < 1$ with masses $f_i > 0$, cumulative heights $F_i$, and $\beta_i := f_i / F_{i-1} = \rho_i$ ($1 \le i \le m$). Fix any one-high finite buyer measure $M_1 = \delta_1 + Q_1$ with $\operatorname{supp}(Q_1) \subseteq [0, R_0]$, and target $\tau \in (0, 1)$ ($\lambda = 1 - \tau$, $K = \tau / \lambda$). Let $X$ be any alternative seller supported on $[0, R_0]$ with $X(0) > 0$, and let $P := N_X$ be the continuous canonical prefix of $X$ at target $\lambda$ on $[0, R_0]$ (extended by $P(s) = 0$ for $s \le 0$).

Assume:
- (H1) $F_{\mathrm{old}}$ incurs loss $\ge \lambda W_{F_{\mathrm{old}}}$ against $M_1$ at every reserve $R \ge 0$ (e.g., $F_{\mathrm{old}}$ attains $\gamma_k = \tau$ and $M_1$ is a worst buyer);
- (H2) $P(R_0) \le 1$ and $\sum_{c > 0} \Pr_X(C = c)(1 - c) P(t_{1, X}(c)) \le \lambda$ (so the reserve law $\nu_P := dP|_{[0, R_0]} + (1 - P(R_0))\delta_{R_0}$ achieves loss $\le \lambda W_X$ against $M_1$, since $R_0 < 1$ trades efficiently with $v = 1$ and shuts out all $v \le R_0$).

Define $\phi(s) := X(s) - F_{\mathrm{old}}(s)$ (right-continuous, vanishing at $s = R_0$ and for $s < 0$), $b := Q_1([0, R_0])$, and
$$
w(s) := \int (v - s)^+ \, dM_1(v), \qquad
Y_{M_1}(s) := Q_1((s, R_0]), \qquad
D_P(s) := \lambda b + \int_{(s, R_0]} (\tau - P(v)) \, dQ_1(v),
$$
$$
J_P(s) := (1 + Y_{M_1}(s)) P(s) + D_P(s) - w(s) P'(s) \qquad (\text{Lebesgue-a.e. on } [0, R_0]),
$$
and for any seller $Y$ supported on $[0, R_0]$ with $Y(0) > 0$, define the exact discrete shading-correction functional and contact kernel:
$$
\mathcal{R}_Y(P) := \sum_{c > 0} \Pr_Y(C = c) \int_{v > c} (v - c)\big[P(c) - P(t_{v, Y}(c))\big] \, dM_1(v),
$$
$$
T_P(x, v, \beta) := (v - x)^+ \big[P(x) - P\big(x - (v - x)^+ \beta\big)\big].
$$
(For a contact seller with costs $z_0 = 0 < z_1 < \cdots < z_m$ and $\beta_i = u_i / Y(z_i-)$, we have $t_{v, Y}(z_i) = \max(0, z_i - (v - z_i)\beta_i)$, so $\mathcal{R}_Y(P) = \sum_{i=1}^m u_i \int T_P(z_i, v, \beta_i)\, dM_1(v)$.)

### Theorem 3 (`[PROVED]`, exact non-asymptotic primal inequality, zero $o(1)$ terms)

1. **Exact comparison identity (reproving [CONTACT.md](../../continuous/rate/CONTACT.md) eq. (3) non-asymptotically):** Under (H1)–(H2),
   $$
   0 \ge \int_0^{R_0} \big(X(s) - F_{\mathrm{old}}(s)\big) J_P(s) \, ds + \mathcal{R}_{F_{\mathrm{old}}}(P) - \mathcal{R}_X(P).
   \tag{10}
   $$
2. **Exact cancellation of $P$ and $w P'$ in the node-motion kernel:** Where $P$ is differentiable at $x$ and $x - (v - x)\beta$ (with $P' = 0$ on $(-\infty, 0)$), for $v > x$,
   $$
   \partial_x T_P(x, v, \beta) = -\big[P(x) - P(x - (v - x)\beta)\big] + (v - x)\big[P'(x) - (1 + \beta) P'(x - (v - x)\beta)\big],
   $$
   and $\partial_x T_P = 0$ for $v < x$. Defining (at continuity points of $Q_1$, with right limit $v > x$ at $x+$ and left limit $v \ge x$ at $x-$)
   $$
   \widehat J(x; \beta) := J_P(x) + \int \partial_x T_P(x, v, \beta) \, dM_1(v)
   = D_P(x) + \int_{v > x} \Big[P\big(x - (v - x)\beta\big) - (1 + \beta)(v - x) P'\big(x - (v - x)\beta\big)\Big] \, dM_1(v),
   \tag{11}
   $$
   the terms $(1 + Y_{M_1}(x)) P(x)$ and $-w(x) P'(x)$ cancel **identically**! Moreover, when $M_1$ is the threshold-tree buyer on $\mathcal{T}_k^{\mathrm{full}}$ and $P = \lambda n_{\mathrm{raw}}$, the left limit $\widehat J(c_j-; \beta_j) = \lambda J_j^{(k)}$ identically (since $1 + \beta_j = 1/(1 - a_j)$ and $c_j - (v - c_j)\beta_j = t_j(v)$); on the diagonal where buyer node $(j+1)$ sits **at** $v = c_j$ ($1 \le j < m$), the right limit excludes that atom and satisfies $\widehat J(c_j+; \beta_j) = \lambda J_j^{(k)} - w_{(j+1)} \tau$ (verified in exact `Fraction` in [verify_unified.py](../verify_unified.py)).
3. **Exact finite-$k$ Motions 1 and 2 (generalizing [THEOREM.md](../../continuous/rate/THEOREM.md) eq. (2)):** Suppose $F_{\mathrm{old}}$ has a strict high-profit drop $B_{j-1} > B_j$ ($2 \le j \le m$, where $B_i = (1 - c_i) F_i$). Assume both perturbed sellers satisfy (H2) with their respective canonical prefixes $P_{1, t}, P_{2, t}$:
   - *Motion 1 (move $c_{j-1}$ right by $t \in (0, \min\{c_j - c_{j-1},\, (B_{j-1} - B_j)/F_{j-1}\})$):* dividing (10) by $f_{j-1} t > 0$ gives
     $$
     \frac{1}{t} \int_{c_{j-1}}^{c_{j-1} + t} \widehat J_{P_{1, t}}(s; \beta_{j-1}) \, ds \ge 0.
     \tag{12}
     $$
   - *Motion 2 (move $c_j$ left by $t \in (0, \min\{c_j - c_{j-1},\, (B_{j-1} - B_j)/F_j\})$):* dividing (10) by $f_j t > 0$ gives
     $$
     \frac{1}{t} \int_{c_j - t}^{c_j} \widehat J_{P_{2, t}}(s; \beta_j) \, ds \le 0.
     \tag{13}
     $$
   Subtracting (13) from (12) yields the exact finite-$k$ difference inequality (retaining every discrete term with zero $o(1)$ dropped):
   $$
   \frac{1}{t}\int_{c_{j-1}}^{c_{j-1}+t} J_{P_{1,t}}(s)\,ds - \frac{1}{t}\int_{c_j-t}^{c_j} J_{P_{2,t}}(s)\,ds
   + \frac{1}{t}\int \Big[\big(T_{P_{1,t}}(c_{j-1}+t, v, \beta_{j-1}) - T_{P_{1,t}}(c_{j-1}, v, \beta_{j-1})\big)
   - \big(T_{P_{2,t}}(c_j, v, \beta_j) - T_{P_{2,t}}(c_j-t, v, \beta_j)\big)\Big] dM_1(v) \ge 0.
   \tag{14}
   $$
4. **Exact finite-$k$ Motion 3 (one-sided rescaling, generalizing [THEOREM.md](../../continuous/rate/THEOREM.md) eq. (4)):** Suppose $B_{j-1} > B_j$ ($2 \le j \le m$) and $0 < t < \min\{1, (B_{j-1} - B_j)/B_{j-1}\}$. Replace $F_i$ by $(1 - t) F_i$ for $0 \le i < j$ (leaving $F_i$ for $i \ge j$ and all prices fixed), so $\widetilde f_i = (1 - t) f_i$ ($i < j$), $\widetilde f_j = f_j + t F_{j-1}$, $\widetilde \beta_i = \beta_i$ ($i < j$), and $\widetilde \beta_j = (\beta_j + t)/(1 - t)$. Assuming this competitor satisfies (H2) with prefix $P_t$, writing $K_{P_t}(c_j) := \int_0^{c_j} F_{\mathrm{old}}(s) J_{P_t}(s) \, ds$, dividing (10) by $t > 0$ gives the exact finite-$k$ bound:
   $$
   K_{P_t}(c_j)
   \ge \sum_{i=1}^{j-1} f_i \int T_{P_t}(c_i, v, \beta_i) \, dM_1(v)
     - F_{j-1} \int T_{P_t}(c_j, v, \widetilde \beta_j) \, dM_1(v)
     - f_j \int \frac{T_{P_t}(c_j, v, \widetilde \beta_j) - T_{P_t}(c_j, v, \beta_j)}{t} \, dM_1(v).
   \tag{15}
   $$
   *(In the $t \downarrow 0$ limit, assuming $P_t \to P$ in $W^{1, \infty}$ away from null sets of $t_j(v)$, the three right-hand terms equal $\sum_{i < j} f_i \int T_P(c_i, v, \beta_i) \, dM_1 - F_{j-1} \int T_P(c_j, v, \beta_j) \, dM_1 - f_j(1 + \beta_j) \int_{v > c_j} (v - c_j)^2 P'(t_j(v)) \, dM_1$, using $\widetilde \beta_j'(0) = 1 + \beta_j$ and $\partial_\beta T_P(c_j, v, \beta) = (v - c_j)^2 \mathbf{1}_{v > c_j} P'(c_j - (v - c_j)\beta)$. **Staircase kink note:** on the exact diagonal $B_{j-1} = B_j$, the root node $v = 1$ maps to $t_j(1) = U_j = c_{j-1}$, where $P$ has a derivative jump $P'(c_{j-1}+) - P'(c_{j-1}-) = \lambda f_{j-1} K / E(c_{j-1}) > 0$; thus `RHS_r` (using $P'(c_{j-1}+)$) gives the $\lim_{B_{j-1}\downarrow B_j}\lim_{t\downarrow 0}$ limit for a strict drop, whereas `RHS_l` (using $P'(c_{j-1}-)$) gives the literal $\lim_{t\downarrow 0}$ limit at exact $B_{j-1} = B_j$. All three vanish as $\max \beta_i \to 0$, recovering $K(y) \ge 0$ of [THEOREM.md](../../continuous/rate/THEOREM.md) §3.)*

*Proof.*
**Part 1.** By (H1)–(H2), $0 \ge \int [L_X - \lambda W_X] \, d\nu_P \, dM_1 - \int [L_{F_{\mathrm{old}}} - \lambda W_{F_{\mathrm{old}}}] \, d\nu_P \, dM_1$. For any seller $Y$ on $[0, R_0]$ with $Y(0) > 0$, because $P$ is continuous and atomless on $[0, R_0]$ with $P(0) = 0$, formula (B) of [finite-support/THEOREM.md](../../finite-support/THEOREM.md) gives
$$
\int L_Y(R, v) \, d\nu_P(R)
= (1 - P(v)) E_Y(v) \mathbf{1}_{\{v \le R_0\}} + \int_{(0, v]} (v - c) P(c) \, dY(c) - \sum_{c > 0} \Pr_Y(C = c)(v - c)^+\big[P(c) - P(t_{v, Y}(c))\big].
$$
Set $U(v) := \int_0^v \phi(s) \, ds = E_X(v) - E_{F_{\mathrm{old}}}(v)$, so $M_X - M_{F_{\mathrm{old}}} = -U(R_0)$ and $W_X(v) - W_{F_{\mathrm{old}}}(v) = U(v) - U(R_0)$ (vanishing at $v = 1$). Taking the difference $X$ minus $F_{\mathrm{old}}$ and integrating against $dM_1 = \delta_1 + dQ_1$:
- The $(1 - P(v)) U(v) - \lambda(U(v) - U(R_0))$ part equals $\int_{[0, R_0]} [(\tau - P(v)) U(v) + \lambda U(R_0)] \, dQ_1(v)$. Since $\phi$ is bounded and $Q_1$ is finite, Fubini yields $\int_0^{R_0} \phi(s) D_P(s) \, ds$ (the countable atoms of $Q_1$ are Lebesgue-null, so $[s, R_0]$ and $(s, R_0]$ agree a.e.).
- The Stieltjes posting part equals $\int_{(0, R_0]} P(c) w(c) \, d\phi(c)$ by Fubini. Since $P$ and $w$ are Lipschitz on $[0, R_0]$, $g(c) := P(c) w(c)$ is absolutely continuous with $g(0) = 0$, and $\phi$ is right-continuous of bounded variation with $\phi(R_0) = 0$. Exact Lebesgue-Stieltjes integration by parts gives
  $$
  \int_{(0, R_0]} g(c) \, d\phi(c) = -\int_0^{R_0} \phi(s) g'(s) \, ds = \int_0^{R_0} \phi(s)\big[(1 + Y_{M_1}(s)) P(s) - w(s) P'(s)\big] \, ds,
  $$
  since $w'(s) = -(1 + Y_{M_1}(s))$ a.e.
- Adding the shading-correction difference $-(\mathcal{R}_X(P) - \mathcal{R}_{F_{\mathrm{old}}}(P))$ yields (10).

**Parts 2–4.** For (11), note $1 + Y_{M_1}(x) = \int_{v > x} dM_1(v)$ and $w(x) = \int_{v > x} (v - x)\, dM_1(v)$ at continuity points of $Q_1$, so $P(x)$ and $(v - x) P'(x)$ cancel pointwise. For Motions 1 and 2, all indices $i \ne \text{moved}$ have unchanged price, mass, and $\beta_i$, so they cancel in $\mathcal{R}_{F_{\mathrm{old}}} - \mathcal{R}_X$; the CDF difference is $-f_{j-1}$ on $[c_{j-1}, c_{j-1} + t)$ (Motion 1) and $+f_j$ on $[c_j - t, c_j)$ (Motion 2). Writing $T_P(c + t) - T_P(c) = \int_c^{c+t} \partial_x T_P(x, v, \beta)\, dx$ (justified by absolute continuity of $T_P(\cdot, v, \beta)$ and nonzero inner affine slope $1 + \beta > 0$!) and dividing by $f_{j-1} t$ or $f_j t$ yields (12)–(14). For Motion 3, $\phi(s) = -t F_{\mathrm{old}}(s) \mathbf{1}_{\{s < c_j\}}$, indices $i > j$ cancel in $\mathcal{R}_{F_{\mathrm{old}}} - \mathcal{R}_X$, indices $i < j$ contribute $+t f_i \int T_{P_t}(c_i, v, \beta_i)\, dM_1$, and index $j$ contributes $\int [f_j T_{P_t}(c_j, v, \beta_j) - (f_j + t F_{j-1}) T_{P_t}(c_j, v, \widetilde \beta_j)] \, dM_1$; dividing by $t > 0$ and rearranging yields (15). $\square$

*(Exact `Fraction` verification of (10) for Motion 1 at $k = 3$ with zero numerical quadrature: [verify_identities.py](verify_identities.py), Check 9.)*

*(Subtle note on taking $t \downarrow 0$ in (12)–(13) at fixed $k$: in Motion 1, $x \to c_{j-1}+$, so any buyer atom of $Q_1$ **at** $c_{j-1}$ is excluded from $v > x$; in Motion 2, $x \to c_j-$, so any buyer atom of $Q_1$ **at** $c_j$ is included! Also one must justify convergence $P_t \to P$ in $W^{1,\infty}$ at fixed $k$, which requires the raw prefix of $F_{\mathrm{old}}$ to stay strictly activated and monotone in a neighborhood of $F_{\mathrm{old}}$ — automatic when $F_{\mathrm{old}}$ satisfies (13) of [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) with strict inequality.)*

---

## 4. Sharpest candidate general-$k$ sufficient conditions to close $\gamma_k = \tau_D^{(k)}$

Combining [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md), [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md), and §§1–3 above yields an exact **5-link inductive architecture** for proving $\gamma_k = \tau_D^{(k)}$ for all $k \ge 2$ (starting from the proved base case $k = 2$).

### Theorem 4 (`[CONDITIONAL]`, single-crossing reduction from the active ordered cone to the diagonal, all $k \ge 3$)

Fix $k \ge 3$, $a \in (0, 1)^{k-1}$, $K > 0$, and a compact box $\mathcal{B} = \{(s, R) \in [s_{\min}, s_{\max}] \times [R_{\min}, 1]^{k-2} : K s \ge d(a, Y)\}$ with $0 < s_{\min} < s_{\max} < 1$ and $0 < R_{\min} < 1$ (here $Y_1 = 1 - s$, $Y_{i+1} = R_i Y_i$). Assume:
1. **(Raw monotonicity)** For every $(s, R) \in \mathcal{B}$, $n_{\mathrm{raw}}$ is nondecreasing on $[s, U_{k-1}]$ (e.g., inequality (13) of [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) holds on $\mathcal{B}$).
2. **(Upper-boundary exclusion)** If $s = s_{\max}$ and $(s, R) \in \mathcal{B}$, then either $S(a, Y; K) < 1$ or $\sum_{i=1}^{k-1} W_i J_i^{(k)} \ge 0$ (i.e., $\partial_s S > 0$ cannot occur at a maximizer with $s = s_{\max}$ and $S \ge 1$).
3. **(Finite-$k$ single-crossing of $J^{(k)}$)** For every $(s, R) \in \mathcal{B}$ with $S(a, Y; K) \ge 1$, the vector $J^{(k)}(a, Y; K) = (J_1^{(k)}, \dots, J_{k-1}^{(k)})$ from (5) satisfies:
   - $J_{k-1}^{(k)} > 0$,
   - there is no pair $1 \le i_1 < i_2 \le k - 1$ with $J_{i_1}^{(k)} > 0 \ge J_{i_2}^{(k)}$, and
   - if $\sum_{i=1}^{k-1} W_i J_i^{(k)} \ge 0$ and $J_r^{(k)} \le 0$ for some $r \ge 2$, then $J_1^{(k)} < 0$.
   *(In particular, item 3 follows immediately from strict monotonicity of $E(c_j)^2 J_j^{(k)}$ with $J_{k-1}^{(k)} > 0$, OR from strict monotonicity of $E(U_j)^2 J_j^{(k)}$ with $J_{k-1}^{(k)} > 0$!)*

Then if $\mathcal{B}$ contains any point with $S(a, Y; K) \ge 1$ (resp. $> 1$), the diagonal $\{R_1 = \cdots = R_{k-2} = 1\} \cap \mathcal{B}$ contains a point with $S \ge 1$ (resp. strictly greater $S$ if the initial point was off-diagonal). In particular, at $K = K_D^{(k)}$, $\mathcal{B}$ contains **no** point with $S > 1$ (and any equality $S = 1$ lies on the diagonal).

*Proof.* By assumption 1 and Theorem 2(2), $S = S_{\mathrm{raw}}$ is continuous (in fact $C^1$ rational) on the compact nonempty set $\mathcal{B}$, so it attains a maximum at some $(s^*, R^*) \in \mathcal{B}$ with $S(s^*, R^*) \ge 1$.
- First observe that on $\mathcal{B}$ we have $K > A$ automatically: since $1/q = \prod_{j=1}^{k-1}(1 - a_j)^{-1} \ge e^A \ge 1 + A + A^2/2$ and $Y_i \le 1 - s$, we have $d = \sum_{i=1}^{k-1} a_i(1/P_i - Y_i) \ge \sum_{i=1}^{k-1} a_i(1/P_i - 1 + s) = (1/q - 1 - A) + A s \ge A^2/2 + A s$. Thus $K s \ge d$ implies $(K - A) s \ge A^2/2 > 0$, hence $K > A$. Therefore $\partial_s(K s - d) = K - \sum_{i=1}^{k-1} W_i / (1 - s) \ge K - A > 0$ everywhere on $\mathcal{B}$ (and increasing any $R_r$ strictly decreases $d$, hence strictly increases $K s - d$).
- Therefore, if $\sum_{i=1}^{k-1} W_i J_i^{(k)} < 0$ at $(s^*, R^*)$, then $\partial_s S(s^*, R^*) > 0$ by (7), and by assumption 2 we must have $s^* < s_{\max}$, so a small increase in $s^*$ stays in $\mathcal{B}$ and strictly raises $S$, contradicting maximality.
- Thus $\sum_{i=1}^{k-1} W_i J_i^{(k)} \ge 0$ at $(s^*, R^*)$. Take any $r \in \{1, \dots, k - 2\}$:
  - If $J_{r+1}^{(k)} > 0$, then by single-crossing $J_i^{(k)} > 0$ for all $i \ge r + 1$, so $\sum_{i=r+1}^{k-1} W_i J_i^{(k)} > 0$.
  - If $J_{r+1}^{(k)} \le 0$, then by single-crossing $J_i^{(k)} \le 0$ for all $1 \le i \le r$, and $J_1^{(k)} < 0$ (by assumption 3; note $r + 1 \ge 2$). Hence $\sum_{i=1}^{r} W_i J_i^{(k)} < 0$, so $\sum_{i=r+1}^{k-1} W_i J_i^{(k)} = \sum_{i=1}^{k-1} W_i J_i^{(k)} - \sum_{i=1}^r W_i J_i^{(k)} > 0$.
  By (7), $\partial_{R_r} S(s^*, R^*) > 0$ for every $r \in \{1, \dots, k - 2\}$. If any $R_r^* < 1$, a small increase preserves feasibility in $\mathcal{B}$ and strictly raises $S$, contradiction. Hence $R_1^* = \cdots = R_{k-2}^* = 1$. At $K = K_D^{(k)}$, [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md) Theorem 2(2) gives $S(s^*, 1) \le 1$, contradicting $S > 1$ (and forcing any equality to be diagonal). $\square$

*(Remark: Theorem 4 also generalizes immediately to mixed-ascent trajectories $\mathcal{D}_r^{(\alpha_r)} S > 0$ using (8), exactly as in [six-cost/LOCAL.md](../../six-cost/LOCAL.md) §3; notice assumption 3 actually implies the pure `five-cost/LOCAL.md` (3) dichotomy $\partial_s S > 0$ OR $\min_r \partial_{R_r} S > 0$!)*

### Complete 5-link map of the general-$k$ proof $\gamma_k = \tau_D^{(k)}$

| Link | Content | Status for ALL $k \ge 2$ |
|---|---|---|
| **Link 1** | Base case $\gamma_2 = \tau_D^{(2)}$; $\gamma_k \le \gamma_k^{\tau_{\mathrm{rule}}} \le \tau_D^{(k)}$; $\tau_D^{(k)} < \tau_D^{(k-1)} = \gamma_{k-1}$ under $\mathrm{IH}(k-1)$; reduction of $\gamma_k < \tau_D^{(k)}$ to $0 = c_0 < \ell_C < c_1 < \cdots < c_{k-1} < 1$, $N_K(c_{k-1}) < 1$, recursive cap (3), $S(a, Y; K_D^{(k)}) > 1$, and exclusion of `onlytop` ($r = k - 2$). | **`[PROVED]`** ([PREFIX_REDUCTION.md](PREFIX_REDUCTION.md), [DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md)) |
| **Link 2** | **Global reduction to the active ordered contact cone** (ruling out $1 \le r \le k - 3$ inactive initial costs, ruling out bypasses $Y_i < Y_{i+1}$, and confining $(a, s, R)$ to a local box $\mathcal{B}_k$ with $K s \ge d$). | **`[OPEN]`** for $k \ge 7$ (certificates for $k=4,5,6$; asymptotic for $k \ge k_1$ in [CONTACT.md](../../continuous/rate/CONTACT.md), [THEOREM.md](../../continuous/rate/THEOREM.md)) |
| **Link 3** | **Raw monotonicity** $n_{\mathrm{raw}}' \ge 0$ a.e. on $[s, U_{k-1}]$ throughout $\mathcal{B}_k$ (or globally on $K s \ge d$ at $K = K_D^{(k)}$). | **`[PROVED]`** for $k=2,3,4$ and under (13)/(17); **`[OPEN]`** universally at $K_D^{(k)}$ for $k \ge 5$ |
| **Link 4** | **Reduction from $\mathcal{B}_k$ to the diagonal $R = 1$** via **finite-$k$ single-crossing of $J^{(k)}$** (Theorem 4 — or $E(U_j)^2 J_j^{(k)}$ monotonicity, or mixed ascent (8)). | **`[CONDITIONAL]`** on Theorem 4(2)–(3); analytic proof of single-crossing is **`[OPEN]`** for general $k$ |
| **Link 5** | **Diagonal telescoping:** $1 - S(a, s; K_D^{(k)}) = B_k(a, s) - K_D^{(k)} L_k(a, s) \ge 0$, contradicting $S > 1$. | **`[PROVED]`** ([DIAGONAL_TELESCOPING.md](DIAGONAL_TELESCOPING.md), Theorem 2) |

### Sharpest candidate general-$k$ analytic targets

The **single highest-leverage open analytic theorems** that would replace all $k$-by-$k$ box subdivision and close $\gamma_k = \tau_D^{(k)}$ for all $k \ge 2$ simultaneously are:

1. **Candidate A (Direct primal rigidity, bypassing Link 4 entirely):** Prove that at any attaining $k$-cost seller $(C, M_1)$ (with $C$ contact, or first proving contact via a non-asymptotic hole estimate generalizing [CONTACT.md](../../continuous/rate/CONTACT.md) §4), the exact finite-$k$ posting functional $\widehat J(c_j; \beta_j)$ of (11) satisfies single-crossing from $-$ to $+$ and, at any tied zero $\widehat J(c_{j-1}+; \beta_{j-1}) = \widehat J(c_j-; \beta_j) = 0$, the exact finite-$k$ potential $K_P(c_j)$ violates (15). Together with (12)–(13), this forbids every strict drop $B_{j-1} > B_j$, forcing the exact staircase directly!
   - *Key technical obstacle:* unlike the continuous limit ([POSTING.md](../../continuous/POSTING.md) eq. (7)), at finite $k$ the discrete buyer measure $Q_1$ has atoms, $n'$ jumps at every cost and threshold image, and the discrete terms in (14)–(15) do not vanish uniformly.
2. **Candidate B (Dual monotonicity on the active ordered cone, closing Links 3 & 4):** Prove (i) raw monotonicity (13) (or $n_{\mathrm{raw}}' \ge 0$) on the active set $\{K s \ge d, S \ge 1\}$ at $K = K_D^{(k)}$ for all $k \ge 2$, and (ii) **single-crossing of the exact adjoint vector $J_j^{(k)}$** (Theorem 4(3)), for instance via the discrete analogue of $(E^2 J)' > 0$ using $E(U_j)^2 J_j^{(k)}$ (which empirically showed $0/2377$ failures on the $k = 6$ local box!) or via a finite-$k$ mixed-ascent inequality (8).
   - *Key technical obstacle:* Link 2 (ruling out inactive $c_1$ when $\ell_C < c_1 < \theta_{k-1}(1)$ and ruling out bypasses $Y_i < Y_{i+1}$ globally without small-mesh assumptions) still remains open separately, as demonstrated by the exact counterexamples in [PREFIX_REDUCTION.md](PREFIX_REDUCTION.md) Theorem 6 and §1 Theorem 1.2 above.
3. **Candidate C (Uniform-$k_1$ crossover):** Notice that [continuous/rate/CONTACT.md](../../continuous/rate/CONTACT.md) and [continuous/rate/THEOREM.md](../../continuous/rate/THEOREM.md) already prove exact staircase structure for all $k \ge k_1$ (non-effectively)! Making $k_1$ explicit (say $k_1 \le 10$ or $k_1 \le 20$) via quantitative versions of the $L^1$/ess-sup estimates in CONTACT §2 and THEOREM §§2–3 — paired with a finite range of certificates (already done for $k \le 6$) — is an alternative complete closure strategy for all $k \ge 2$. Note that the exact finite-$k$ formulas (10)–(15) supply the exact non-asymptotic remainders needed to make $k_1$ effective!
