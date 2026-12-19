# Diagonal Threshold-Tree Family, Exact Telescoping, Raw Monotonicity, and Primal Upper Bound (All $k \ge 2$)

**Status summary.** Sections 1, 2, and 4 are `[PROVED]` unconditionally for **all** integers $k \ge 2$ with zero computer search. Section 3 proves the exact general-$k$ inductive monotonicity bound (generalizing [six-cost/LOCAL.md](../../six-cost/LOCAL.md) eq. (2)), a closed-form sufficient condition for all $k \ge 2$, and unconditional raw monotonicity for $k = 2, 3$ (all $K > 0$) and $k = 4$ (all $0 < K \le 8$ on $K s \ge d$); it also records an exact obstruction when $K$ is large and labels universal raw monotonicity at $K_D^{(k)}$ for $k \ge 5$ as `[OPEN]`. Exact rational checks live in [verify_identities.py](verify_identities.py).

## 0. Hazard-profit coordinates on the diagonal

Fix any integer $k \ge 2$ and let $m := k - 1 \ge 1$. For $a = (a_1, \dots, a_m) \in (0, 1)^m$ and $s \in (0, 1)$, put $x := 1 - s \in (0, 1)$, and define
$$
P_0 := 1, \qquad P_i := \prod_{j=1}^i (1 - a_j) \;\;(1 \le i \le m), \qquad
q := P_m, \qquad p_0 := 0, \qquad p_i := \sum_{j=1}^i a_j, \qquad A := p_m,
$$
and $\rho_j := a_j / (1 - a_j) > 0$. Setting all normalized high-profit coordinates to the diagonal $Y_1 = \cdots = Y_m = 1 - s = x$, define the $k$-cost seller $C$ by
$$
c_0 := 0, \quad c_i := 1 - P_i x \;\;(1 \le i \le m), \qquad
f_0 := q, \quad f_i := \frac{q a_i}{P_i} \;\;(1 \le i \le m).
$$
Then:
- $1 = P_0 > P_1 > \cdots > P_m = q > 0$, so $0 = c_0 < s < c_1 < c_2 < \cdots < c_m < 1$.
- $F_i := \sum_{l=0}^i f_l = q / P_i$ (using $a_i / P_i = 1/P_i - 1/P_{i-1}$), so $F_m = 1$ and all $f_i > 0$.
- $f_i / F_{i-1} = (a_i / P_i) P_{i-1} = a_i / (1 - a_i) = \rho_i$, and $f_i / F_i = a_i$.
- High-buyer ($v = 1$) bid profits: $(1 - c_0) F_0 = q$ and $(1 - c_i) F_i = q x < q$ for all $1 \le i \le m$ (constant across positive costs, strictly below $c_0$).
- Seller mean:
  $$
  M := \sum_{i=1}^m f_i c_i = q \sum_{i=1}^m a_i \Big(\frac{1}{P_i} - x\Big) = q d,
  \qquad d := \frac{1}{q} - 1 - A x > 0.
  $$
- First-best gain $E(v) := \sum_{l=0}^m f_l (v - c_l)^+$: for any $v = 1 - h x$ with $h \in [P_i, P_{i-1}]$ ($1 \le i \le m$, so $v \in [c_{i-1}, c_i]$; for $i = 1$, $h \in [P_1, 1]$ gives $v \in [s, c_1]$),
  $$
  E(v) = q\Big[1 - h x + x \sum_{j=1}^{i-1} a_j\Big(1 - \frac{h}{P_j}\Big)\Big]
       = q (s + x b),
  \qquad b = 1 + p_{i-1} - \frac{h}{P_{i-1}} \ge 0,
  \tag{1}
  $$
  using $\sum_{j=1}^{i-1} a_j / P_j = 1/P_{i-1} - 1$. In particular, writing
  $$
  U_i := 1 - P_{i-1} x \quad (1 \le i \le m)
  $$
  (so $U_1 = s \in (0, c_1)$ and $U_i = c_{i-1}$ for $2 \le i \le m$), we have $E(U_i) = q D_i$ where $D_i := s + x p_{i-1} > 0$.

---

## 1. Closed-form formulas for the $1 + 2^{k-2}$ canonical threshold-tree buyer (`[PROVED]`)

### Theorem 1 (Exact tree representation, all $k \ge 2$, $(a, s) \in (0, 1)^k$)

Define the adverse-tie missed-cost map for cost $c_j$ ($1 \le j \le m$) and value $v > c_j$ by
$$
t_j(v) := c_j - \rho_j (v - c_j) = 1 - \big(P_{j-1} - \rho_j h\big) x
\qquad (\text{when } v = 1 - h x).
$$
Define the finite index set of words $\mathcal{T}_k$ by
$$
\mathcal{T}_k := \{()\} \;\cup\; \{(1)\} \;\cup\;
\big\{(i_1, i_2, \dots, i_r) : r \ge 1,\; 2 \le i_1 \le k - 1,\; i_1 - 2 \ge i_2 > i_3 > \cdots > i_r \ge 1\big\}.
$$
(For $k = 2$, the third set is empty and $\mathcal{T}_2 = \{(), (1)\}$.) For each word $w = (i_1, \dots, i_r) \in \mathcal{T}_k$, define:
- **Price coefficient and buyer value** ($h_{()} := 0$, $v_{()} := 1$):
  $$
  h_w := \sum_{t=1}^{r} (-1)^{r-t} P_{i_t - 1} \prod_{u=t+1}^{r} \rho_{i_u},
  \qquad v_w := 1 - h_w x.
  \tag{2}
  $$
- **Gain coordinate and first-best gain** (for $w \ne ()$, writing $\ell = i_r$ for the last letter):
  $$
  b_w := 1 + p_{\ell - 1} - \frac{h_w}{P_{\ell - 1}} = 1 - h_w + \sum_{j=1}^{\ell - 1} a_j\Big(1 - \frac{h_w}{P_j}\Big),
  \qquad E(v_w) = q (s + x b_w) > 0.
  \tag{3}
  $$
- **Edge gain factor** (for parent $u$ and valid child $w = (u, j)$):
  $$
  g_{u, j} := a_j\Big(1 - \frac{h_u}{P_j}\Big) > 0, \qquad
  \text{so that } f_j(v_u - c_j) = q x g_{u, j}.
  \tag{4}
  $$
- **Unnormalized tree weight** ($w_{()} := 1$; write $w_{<t} := (i_1, \dots, i_{t-1})$ and $w_{\le t} := (i_1, \dots, i_t)$):
  $$
  w_w := w_{\mathrm{parent}(w)} \frac{f_{i_r}(v_{\mathrm{parent}(w)} - c_{i_r})}{E(v_w)}
       = x^r \prod_{t=1}^{r} \frac{g_{w_{<t}, i_t}}{s + x b_{w_{\le t}}} > 0.
  \tag{5}
  $$
  (Note $g_{(), i_1} = a_{i_1}$. Set $W_w := w_w (s + x b_w) = w_{\mathrm{parent}(w)} x g_{\mathrm{parent}(w), i_r} = w_w E(v_w) / q$.)

Then:
1. **Recursion closure:** For every $w \in \mathcal{T}_k$, the set of ranks $j \in \{1, \dots, k-1\}$ satisfying $c_j < v_w$ is **precisely** the set of $j$ such that $(w, j) \in \mathcal{T}_k$, and $v_{(w, j)} = t_j(v_w)$.
2. **Exact interval localization:** Depth-1 nodes satisfy $v_{(1)} = U_1 = s \in (0, c_1)$ (with $b_{(1)} = 0$) and $v_{(i)} = U_i = c_{i-1}$ for $2 \le i \le k - 1$ (with $b_{(i)} = p_{i-1} > 0$). Every node $w$ of depth $r \ge 2$ ending in $j = i_r$ satisfies $U_j < v_w < c_j$ strictly (i.e., $P_j < h_w < P_{j-1}$), hence $b_w > p_{j-1} \ge 0$. In particular, every nonroot node lies in $[s, U_{k-1}]$ (with $U_1 = s$ for $k = 2$, and $U_{k-1} = c_{k-2}$ for $k \ge 3$).
3. **Exact count and strict distinctness:** $|\mathcal{T}_k| = 1 + 2^{k-2}$, and all $1 + 2^{k-2}$ buyer values $\{v_w : w \in \mathcal{T}_k\}$ are **strictly distinct** on the open domain $(a, s) \in (0, 1)^k$ (every distinct value has multiplicity $1$).
4. **Closed-form welfare components:**
   $$
   L_k(a, s) := \sum_{w \in \mathcal{T}_k \setminus \{()\}} w_w E(v_w)
              = q \sum_{w \ne ()} W_w
              = q x \Big[A + \sum_{w \ne ()} w_w (b_w - 1 + h_w)\Big] > 0,
   \tag{6}
   $$
   $$
   B_k(a, s) := 1 + M \sum_{w \in \mathcal{T}_k \setminus \{()\}} w_w
              = 1 + q d \sum_{w \ne ()} w_w > 1,
   \tag{7}
   $$
   $$
   \tau_D^{(k)}(a, s) := \frac{B_k(a, s)}{B_k(a, s) + L_k(a, s)}, \qquad
   K_D^{(k)}(a, s) := \frac{B_k(a, s)}{L_k(a, s)}.
   \tag{8}
   $$
   Moreover, the normalized buyer mass is $Z_k(a, s) := 1 + \sum_{w \ne ()} w_w$, and the unnormalized total first-best welfare is $1 + \sum_{w \ne ()} w_w (M + E(v_w)) = B_k(a, s) + L_k(a, s)$.

*Proof.*
First verify the $t_j$ identity: for $v = 1 - h x$,
$$
t_j(v) = 1 - P_j x - \rho_j(P_j - h) x = 1 - \big[P_j(1 + \rho_j) - \rho_j h\big] x = 1 - (P_{j-1} - \rho_j h) x,
$$
since $1 + \rho_j = 1/(1 - a_j)$ and $P_j / (1 - a_j) = P_{j-1}$. Inductively this gives the alternating sum (2) (base $r = 1$: $h_{(i_1)} = P_{i_1 - 1}$; step: $P_{i_r - 1} - \rho_{i_r} h_{w_{<r}}$ matches (2)).

Now prove items 1 and 2 by induction on depth $r \ge 0$. For $r = 0$, $h_{()} = 0 < P_j$ for all $1 \le j \le k - 1$, so the valid ranks are $\{1, \dots, k - 1\}$, matching depth-1 words in $\mathcal{T}_k$. For $r = 1$, $h_{(i)} = P_{i-1}$, so $v_{(i)} = 1 - P_{i-1} x = U_i$ (i.e., $s$ for $i = 1$ and $c_{i-1}$ for $i \ge 2$). Note $c_j < U_i \iff h_{(i)} < P_j \iff P_{i-1} < P_j \iff j \le i - 2$ (empty for $i = 1, 2$), matching the condition $i_2 \le i_1 - 2$ in $\mathcal{T}_k$! For $r = 2$, any child $(i_1, j)$ satisfies $j \le i_1 - 2$, so $0 < h_{(i_1)} = P_{i_1 - 1} \le P_{j+1} < P_j$. For $r \ge 3$, assuming inductively $0 < h_{w'} < P_{i_{r-1} - 1}$ where $j < i_{r-1}$, we have $i_{r-1} - 1 \ge j$, so $0 < h_{w'} < P_j$ strictly. In both cases $r \ge 2$, since $\rho_j P_j = a_j P_{j-1}$,
$$
P_j = P_{j-1} - a_j P_{j-1} = P_{j-1} - \rho_j P_j < h_w = P_{j-1} - \rho_j h_{w'} < P_{j-1}.
$$
Hence $U_j = 1 - P_{j-1} x < v_w < 1 - P_j x = c_j$ strictly, so $\{l \in \{1, \dots, k - 1\} : c_l < v_w\} = \{1, \dots, j - 1\}$, matching $i_{r+1} < i_r$ in $\mathcal{T}_k$. The gain coordinate (3) follows immediately from (1) since $v_w \in [U_{i_r}, c_{i_r}) \subseteq [c_{i_r - 1}, c_{i_r})$. Positivity of $g_{u, j} = a_j(1 - h_u / P_j)$ follows from $h_u < P_j$, and (4) holds since $f_j(v_u - c_j) = (q a_j / P_j)(P_j - h_u) x = q x g_{u, j}$. Equation (5) follows by induction along the path from $()$.

For item 3, count words by first letter: $1$ for $()$, $1$ for $(1)$, and for each $i_1 \in \{2, \dots, k - 1\}$ there are $2^{i_1 - 2}$ subsets of $\{1, \dots, i_1 - 2\}$ (arranged in strictly decreasing order as $(i_2, \dots, i_r)$). Thus
$$
|\mathcal{T}_k| = 1 + 1 + \sum_{i_1 = 2}^{k-1} 2^{i_1 - 2} = 2 + (2^{k-2} - 1) = 1 + 2^{k-2}.
$$
*(Note: equivalently, the root children $U_1, U_2, \dots, U_{k-1}$ have subtree sizes $1, 1, 2, 4, \dots, 2^{k-3}$.)* To prove strict distinctness, suppose $v_w = v_{w'}$ for $w, w' \in \mathcal{T}_k$. Since $v_{()} = 1 > c_{k-1} > v_u$ for all $u \ne ()$, either $w = w' = ()$ or both are nonroot. If both are nonroot, item 2 places every word ending in $j$ inside $[U_j, c_j)$, and the intervals $[U_1, c_1) = [s, c_1), [U_2, c_2) = [c_1, c_2), \dots, [U_{k-1}, c_{k-1}) = [c_{k-2}, c_{k-1})$ are pairwise disjoint. Hence $\mathrm{last}(w) = \mathrm{last}(w') =: j$. Because $t_j(v) = c_j - \rho_j(v - c_j)$ is strictly decreasing ($\rho_j > 0$), hence injective, $v_{\mathrm{parent}(w)} = v_{\mathrm{parent}(w')}$. Inducting on $\min(|w|, |w'|)$ yields $w = w'$.

For item 4, the first two equalities in (6) follow directly from $W_w = w_w (s + x b_w) = w_w E(v_w)/q$. Grouping $\sum_{u \ne ()} W_u = \sum_{u \ne ()} w_{\mathrm{parent}(u)} x g_{\mathrm{parent}(u), \mathrm{last}(u)}$ by parent $w \in \mathcal{T}_k$ and noting $\sum_{j: h_w < P_j} g_{w, j} = b_w - (1 - h_w)$ (from (3)–(4), and equal to $A$ at $w = ()$) gives the third equality in (6). Equation (7) uses $M = q d$. $\square$

*(Remark: exact verification for $k = 2, 3, 4, 5, 6$ appears in [verify_identities.py](verify_identities.py), Checks 4–5. If one extends the labeled tree to boundary limits where some $a_j = 0$, distinct words can merge and their weights simply add.)*

---

## 2. Exact algebraic telescoping theorem (all $k \ge 2$)

Fix $(a, s) \in (0, 1)^k$ and $K > 0$ satisfying the **closed active condition** $K s \ge d$. Define the **raw (unclipped)** recursion $n_{\mathrm{raw}}$ on $[s, c_{k-1}]$ inductively:
- On $[s, c_1]$: $n_{\mathrm{raw}}(v) := K - d / v$ (note $E(v) = q v$, $M = q d$, and $n_{\mathrm{raw}}(s) = K - d/s \ge 0$).
- On $[c_{i-1}, c_i]$ ($2 \le i \le k - 1$):
  $$
  n_{\mathrm{raw}}(v) := K + \frac{1}{E(v)}\left[\sum_{j=1}^{i-1} f_j (v - c_j) n_{\mathrm{raw}}(t_j(v)) - M\right].
  \tag{9}
  $$
Since $v \le c_i < 1$, for every $1 \le j \le i - 1$ we have $t_j(v) \in (U_j, c_j) \subseteq [s, c_{i-1})$ when $v > c_{i-1}$, and at $v = c_{i-1}$ the entering term $j = i - 1$ has zero coefficient $f_{i-1}(c_{i-1} - c_{i-1}) = 0$ while $j \le i - 2$ satisfy $t_j(c_{i-1}) \in (U_j, c_j) \subseteq [s, c_{i-2})$. Hence $n_{\mathrm{raw}}$ is a well-defined continuous piecewise rational function on $[s, c_{k-1}]$ with strictly positive denominators $E(v) \ge q s > 0$. Define
$$
S_{\mathrm{raw}}(a, s; K) := \sum_{i=1}^{k-1} f_i (1 - c_i) n_{\mathrm{raw}}(U_i).
$$

### Theorem 2 (`[PROVED]`, exact telescoping for all $k \ge 2$)

1. **Unconditional algebraic identity:** For every $k \ge 2$, every $(a, s) \in (0, 1)^k$, and every $K > 0$ (even without assuming $K s \ge d$ or monotonicity of $n_{\mathrm{raw}}$!),
   $$
   1 - S_{\mathrm{raw}}(a, s; K) = B_k(a, s) - K L_k(a, s).
   \tag{10}
   $$
2. **Identification with the true canonical test:** If $K s \ge d$ and $n_{\mathrm{raw}}$ is nondecreasing on $[s, U_{k-1}]$, then $n_K(v) = (K - d/v)^+$ on $[0, s]$ (in particular, $n_K \equiv 0$ on $[0, s]$ when $K s = d$) and $n_K(v) = n_{\mathrm{raw}}(v)$ on $[s, U_{k-1}]$. Consequently $S(a, s; K) = S_{\mathrm{raw}}(a, s; K)$ and
   $$
   1 - S(a, s; K) = B_k(a, s) - K L_k(a, s).
   \tag{11}
   $$
   In particular, for $K = K_D^{(k)}$, $S(a, s; K_D^{(k)}) \le 1$ (with equality iff $(a, s)$ minimizes $B_k/L_k$).
3. **Without monotonicity:** If $K s \ge d$ but $n_{\mathrm{raw}}$ fails to be nondecreasing on $[s, U_{k-1}]$, then $n_K(v) \ge n_{\mathrm{raw}}(v)$ on $[s, U_{k-1}]$, yielding only the one-sided inequality $1 - S(a, s; K) \le B_k(a, s) - K L_k(a, s)$.

*Proof.*
1. For each nonroot labeled vertex $w \in \mathcal{T}_k \setminus \{()\}$, we have $v_w \in [s, U_{k-1}] \subseteq [s, c_{k-1}]$. By (9) (and the $[s, c_1]$ formula when $v_w < c_1$, where the sum is empty) and Theorem 1(1),
   $$
   E(v_w) n_{\mathrm{raw}}(v_w)
   = K E(v_w) - M + \sum_{j: (w, j) \in \mathcal{T}_k} f_j (v_w - c_j) n_{\mathrm{raw}}(v_{(w, j)}).
   $$
   Multiply by $w_w > 0$ and substitute $w_w f_j (v_w - c_j) = w_{(w, j)} E(v_{(w, j)})$ from (5):
   $$
   w_w E(v_w) n_{\mathrm{raw}}(v_w)
   = K w_w E(v_w) - M w_w + \sum_{j: (w, j) \in \mathcal{T}_k} w_{(w, j)} E(v_{(w, j)}) n_{\mathrm{raw}}(v_{(w, j)}).
   $$
   Sum over all labeled vertices $w \in \mathcal{T}_k \setminus \{()\}$. Every vertex $u$ of depth $\ge 2$ appears exactly once on the left (at $w = u$) and exactly once on the right (at $w = \mathrm{parent}(u) \ne ()$), so all depth $\ge 2$ terms cancel identically — even if two distinct vertices share the same value $v_u$! Only the depth-$1$ vertices $u = (1), \dots, (k - 1)$ survive on the left. Since $w_{(i)} E(v_{(i)}) = w_{()} f_i(1 - c_i) = f_i(1 - c_i)$, the left-hand side equals $S_{\mathrm{raw}}(a, s; K)$. By (6)–(7), the right-hand side equals $K L_k(a, s) - (B_k(a, s) - 1)$. Rearranging yields (10).

2. Assume $K s \ge d$ and $n_{\mathrm{raw}}$ is nondecreasing on $[s, U_{k-1}]$. On $(0, s]$ we have $s < c_1$, so $\psi_K(v) = K - d/v$ and $n_K(v) = (K - d/v)^+$ (which vanishes identically on $[0, s]$ when $K s = d$, and vanishes on $[0, d/K]$ when $K s > d$); in both cases $n_K(s) = K - d/s = n_{\mathrm{raw}}(s) \ge 0$. On $[s, c_1]$ (if $k \ge 3$; for $k = 2$, $[s, U_1] = \{s\}$ already holds), $\psi_K(v) = K - d/v = n_{\mathrm{raw}}(v)$ is strictly increasing, so $n_K = n_{\mathrm{raw}}$ on $[s, c_1]$. Inductively, for $2 \le i \le k - 2$ and $v \in (c_{i-1}, c_i]$, every cutoff $t_j(v)$ ($j < i$) lies in $(U_j, c_j) \subseteq [s, c_{i-1})$ (since $v \le c_i < 1$), so $n_K(t_j(v)) = n_{\mathrm{raw}}(t_j(v))$ and hence $\psi_K(v) = n_{\mathrm{raw}}(v)$. Because $n_{\mathrm{raw}}$ is continuous and nondecreasing on $[c_{i-1}, c_i]$,
   $$
   n_K(v) = \max\Big\{n_{\mathrm{raw}}(c_{i-1}),\, \sup_{c_{i-1} < t \le v} n_{\mathrm{raw}}(t)\Big\} = n_{\mathrm{raw}}(v).
   $$
   (For $k = 2$, $U_1 = s$ and $n_K(s) = n_{\mathrm{raw}}(s)$; for $k \ge 3$, $U_{k-1} = c_{k-2}$, and all $U_i$ lie in $[s, c_{k-2}]$.) Also at $v = 1$, since $(1 - c_i) F_i = q x < q$ for all $i$, the true adverse-tie high cutoffs are $\theta_i(1) = U_i$ (proved in Theorem 4 below). Hence $S(a, s; K) = S_{\mathrm{raw}}(a, s; K)$, and (11) follows from (10).

3. If $n_{\mathrm{raw}}$ is not nondecreasing, $n_K \ge n_{\mathrm{raw}}$ holds inductively because $\psi_K(v) \ge n_{\mathrm{raw}}(v)$ whenever $n_K \ge n_{\mathrm{raw}}$ on earlier intervals, and $n_K(v) \ge \psi_K(v)$. $\square$

*Boundary checks:*
- **$k = 2$:** $\mathcal{T}_2 \setminus \{()\} = \{(1)\}$, $U_1 = s$, $n_{\mathrm{raw}}(s) = K - d/s$, $w_{(1)} = a_1 x / s$, $E(s) = q s$; $1 - q a_1 x (K - d/s) = (1 + q d a_1 x / s) - K(q a_1 x) = B_2 - K L_2$.
- **$s = d/K$:** $n_{\mathrm{raw}}(s) = 0$ joins continuously with $n_K = 0$ on $[0, s]$, and $E(s) = q s > 0$.
- **Repeated tree nodes:** Handled by summing over labeled vertices $w \in \mathcal{T}_k \setminus \{()\}$. (And by Theorem 1(3), on $(a, s) \in (0, 1)^k$ no two nodes coincide.)
- Exact rational checks for $k = 2, 3, 4, 5, 6$ (including $K s = d$): [verify_identities.py](verify_identities.py), Check 4.

---

## 3. General-$k$ raw monotonicity condition (generalizing [six-cost/LOCAL.md](../../six-cost/LOCAL.md) eq. (2))

Work more generally on the **ordered contact cone** $1 > Y_1 \ge Y_2 \ge \cdots \ge Y_{k-1} > 0$ with $a \in (0, 1)^{k-1}$, $s := 1 - Y_1 \in (0, 1)$, $c_0 := 0$, $c_i := 1 - P_i Y_i$, $U_i := 1 - P_{i-1} Y_i \in [c_{i-1}, c_i)$, $W_i := a_i Y_i$, $d := M/q = \sum_{i=1}^{k-1} a_i(1/P_i - Y_i)$, $D_i := 1 - Y_i + \sum_{j<i} W_j$ (so $E(U_i) = q D_i$), and $K s \ge d$. (The diagonal is $Y_1 = \cdots = Y_{k-1} = 1 - s = x$.)

For $2 \le i \le k - 1$ and $v \in [c_{i-1}, c_i]$, put $\xi := (v - U_i) / P_{i-1}$ (using $\xi$ to avoid clashing with $x = 1 - s$; note $\xi \in [-(Y_{i-1} - Y_i), W_i]$), and for $1 \le j < i$ define
$$
H_{ij} := \prod_{j < l < i} (1 - a_l) = \frac{P_{i-1}}{P_j}, \qquad
G_{ij}(\xi) := Y_j - H_{ij}(Y_i - \xi) = \frac{v - c_j}{P_j} \ge 0.
$$
Then $D := E(v)/q = D_i + \xi > 0$, $t_j(v) = U_j + P_{j-1} a_j H_{ij}(Y_i - \xi) \in [U_j, c_j]$ (strictly inside $(U_j, c_j)$ for $v \in (c_{i-1}, c_i)$), and on $[c_{i-1}, c_i] \cap [s, U_{k-1}]$ the raw recursion reads
$$
n_{\mathrm{raw}}(v) = K + \frac{1}{D}\left[\sum_{j=1}^{i-1} a_j G_{ij}(\xi) n_{\mathrm{raw}}(t_j(v)) - d\right].
\tag{12}
$$

### Theorem 3 (`[PROVED]`, general-$k$ inductive derivative bound, all $k \ge 2$)

Fix $k \ge 2$, $a \in (0, 1)^{k-1}$, $1 > Y_1 \ge \cdots \ge Y_{k-1} > 0$, and $K > 0$ with $K s \ge d$. For any $I \in \{1, \dots, k - 1\}$, suppose that on every segment $[c_{i-1}, c_i] \cap [s, U_{k-1}]$ with $2 \le i \le I$,
$$
d - K D \sum_{j=1}^{i-1} \frac{H_{ij} a_j^2 G_{ij}(\xi)}{D_j} \ge 0
\qquad \text{for all } v \in [c_{i-1}, c_i] \cap [s, U_{k-1}].
\tag{13}
$$
(Since $D > 0$ and every $G_{ij}(\xi) \ge 0$ is strictly increasing in $\xi$, it suffices to check (13) at the right endpoint $v = \min(c_i, U_{k-1})$, i.e., $\xi = W_i$ for $i < k - 1$ and $\xi = 0$ for $i = k - 1$.) Then $n_{\mathrm{raw}}$ is continuous, nondecreasing, and absolutely continuous on $[s, \min(c_I, U_{k-1})]$, satisfies $n_{\mathrm{raw}}(v) \ge 0$, and obeys the a.e. two-sided derivative bound
$$
0 \le n_{\mathrm{raw}}'(v) \le \frac{K F(v) - q n_{\mathrm{raw}}(v)}{E(v)} \le \frac{K F(v)}{E(v)}
\tag{14}
$$
and the a.e. lower bound
$$
P_{i-1} D^2 n_{\mathrm{raw}}'(v) \ge d - K D \sum_{j=1}^{i-1} \frac{H_{ij} a_j^2 G_{ij}(\xi)}{D_j} \ge 0
\tag{15}
$$
on each open piece $(c_{i-1}, c_i) \cap (s, U_{k-1})$ ($2 \le i \le I$; on $(s, c_1)$, $n_{\mathrm{raw}}'(v) = d / v^2 \in (0, K / v]$).

*Proof.*
Base case $i = 1$: on $[s, c_1]$, $n_{\mathrm{raw}}(v) = K - d/v \ge K - d/s \ge 0$, and $n_{\mathrm{raw}}'(v) = d/v^2 > 0$. Since $d \le K s \le K v$, we have $d/v^2 = (K - n_{\mathrm{raw}}(v))/v = (K F(v) - q n_{\mathrm{raw}}(v))/E(v) \le K F(v)/E(v)$ (as $F(v) = q$ and $E(v) = q v$).

Inductive step ($2 \le i \le I$): assume continuity, monotonicity, absolute continuity, $n_{\mathrm{raw}} \ge 0$, and (14) hold through $c_{i-1}$. The segment (12) joins continuously at $c_{i-1}$ (the $j = i - 1$ term enters with zero coefficient $G_{i, i-1} = 0$) and is absolutely continuous on $[c_{i-1}, \min(c_i, U_{k-1})]$ because every $t_j$ ($j < i$) is affine with nonzero slope $-P_{j-1} a_j H_{ij}$ (so preimages of Lebesgue-null sets are null).

Differentiate (12) with respect to $v$ (using $d\xi / dv = 1/P_{i-1}$, $dD/d\xi = 1$, $dG_{ij}/d\xi = H_{ij}$, $dt_j/d\xi = -P_{j-1} a_j H_{ij}$). Set $n_j := n_{\mathrm{raw}}(t_j(v))$ for $1 \le j < i$, $n_0 := 0$, $\omega_0 := v$, and $\omega_j := a_j G_{ij}(\xi) = f_j(v - c_j)/q$ for $1 \le j < i$. Then $D = \sum_{j=0}^{i-1} \omega_j$, $\omega_j' := d\omega_j/d\xi = P_{i-1} f_j / q$, and $\sum_{j=0}^{i-1} \omega_j' = P_{i-1} F_{i-1} / q = 1$. Hence a.e.:
$$
P_{i-1} D^2 n_{\mathrm{raw}}'(v)
= d + \sum_{j=0}^{i-1} (\omega_j' D - \omega_j) n_j
  - D \sum_{j=1}^{i-1} a_j^2 P_{j-1} H_{ij} G_{ij}(\xi) n_{\mathrm{raw}}'(t_j(v)).
$$
Pair terms in the middle sum:
$$
\sum_{j=0}^{i-1} (\omega_j' D - \omega_j) n_j
= \sum_{0 \le j < l \le i-1} (\omega_j' \omega_l - \omega_l' \omega_j)(n_j - n_l)
= \frac{P_{i-1}}{q^2} \sum_{0 \le j < l \le i-1} f_j f_l (c_l - c_j)(n_l - n_j) \ge 0,
$$
since $c_l > c_j$ and $0 = n_0 \le n_1 \le \cdots \le n_{i-1}$ (because $t_j(v) \in [U_j, c_j) \subseteq [c_{j-1}, c_j)$ and $n_{\mathrm{raw}}$ is nondecreasing and nonnegative on $[s, c_{i-1}]$). For the final sum, $t_j(v) \in (U_j, c_j)$ gives $F(t_j(v)) = F_{j-1} = q / P_{j-1}$ and $E(t_j(v)) \ge E(U_j) = q D_j$, so by the inductive upper bound (14), $0 \le n_{\mathrm{raw}}'(t_j(v)) \le K / (P_{j-1} D_j)$ a.e. Substituting cancels $P_{j-1}$ and yields (15). By (13), $n_{\mathrm{raw}}'(v) \ge 0$ a.e., so $n_{\mathrm{raw}}$ is nondecreasing on $[c_{i-1}, \min(c_i, U_{k-1})]$.

For the upper bound in (14), drop the nonpositive child-derivative terms in $d/d\xi$:
$$
P_{i-1} D n_{\mathrm{raw}}'(v)
\le K - n_{\mathrm{raw}}(v) + \sum_{j=1}^{i-1} a_j H_{ij} n_j.
$$
Since $n_{\mathrm{raw}}$ is now nondecreasing up to $v$ and $t_j(v) < c_{i-1} \le v$, we have $n_j \le n_{\mathrm{raw}}(v)$. Using $\sum_{j=1}^{i-1} a_j H_{ij} = P_{i-1} \sum_{j=1}^{i-1} a_j / P_j = 1 - P_{i-1}$ and $E(v) = q D$, $F(v) = q / P_{i-1}$,
$$
E(v) n_{\mathrm{raw}}'(v) = F(v) P_{i-1} D n_{\mathrm{raw}}'(v)
\le F(v) \big[K - n_{\mathrm{raw}}(v) + (1 - P_{i-1}) n_{\mathrm{raw}}(v)\big]
= K F(v) - q n_{\mathrm{raw}}(v) \le K F(v).
$$
This closes the induction. $\square$

### Corollary 3.1 (`[PROVED]`, diagonal specialization and closed-form sufficient condition, all $k \ge 2$)

On the diagonal $Y_1 = \cdots = Y_{k-1} = 1 - s = x$, we have $U_{k-1} = c_{k-2}$ (for $k \ge 3$; $U_1 = s$ for $k = 2$), so (13) only needs to hold for $2 \le i \le k - 2$ at $v = c_i$ ($\xi = a_i x$):
$$
\Phi_i(a, s; K) := d - K x (s + x p_i) \sum_{j=1}^{i-1} \frac{P_{i-1}}{P_j} a_j^2 \frac{1 - P_i / P_j}{s + x p_{j-1}} \ge 0
\qquad (2 \le i \le k - 2).
\tag{16}
$$
In particular, putting $\alpha := \max_{1 \le j \le k-2} a_j$, the **single closed-form inequality**
$$
K \alpha (1 - s)\big(s + (1 - s) A\big) \le s
\tag{17}
$$
implies $\Phi_i(a, s; K) \ge 0$ for all $2 \le i \le k - 2$, hence guarantees $n_{\mathrm{raw}}$ is nondecreasing on $[s, U_{k-1}]$ (and Theorem 2(2) applies!).

*Proof.* On the diagonal, $D_j = s + x p_{j-1}$, $D(c_i) = s + x p_i$, $H_{ij} = P_{i-1}/P_j \le 1$, and $G_{ij}(a_i x) = x(1 - H_{ij}(1 - a_i)) = x(1 - P_i / P_j)$, yielding (16). For (17), use $1 - P_i / P_j = 1 - \prod_{l=j+1}^i (1 - a_l) \le \sum_{l=j+1}^i a_l = p_i - p_j$, $s + x p_{j-1} \ge s$, $s + x p_i \le s + x A$, $a_j^2 \le \alpha a_j$, and $\sum_{j=1}^{i-1} a_j (p_i - p_j) = \sum_{1 \le j < l \le i} a_j a_l \le \frac{1}{2} p_i^2 \le \frac{1}{2} A^2$. Thus the subtracted term in (16) is at most $K x (s + x A) \alpha A^2 / (2 s)$. On the other hand, $1/q = \prod (1 - a_j)^{-1} \ge e^A \ge 1 + A + A^2/2$, so $d = 1/q - 1 - A + A s \ge A^2/2 + A s > A^2/2$. Under (17), $\Phi_i > (A^2/2)[1 - K \alpha x (s + x A)/s] \ge 0$. $\square$

*(Remark: (17) holds automatically for all sufficiently fine discretizations $\alpha = O(1/k)$ with $s$ bounded away from $0$, recovering the finite-$k$ analogue of [CONTACT.md](../../continuous/rate/CONTACT.md) §2. For coarse $k$ like $k = 5, 6$, (17) is too conservative because it drops $p_{j-1}$, $H_{ij}$, and $A s$, whereas (16) itself is verified on the local boxes in [five-cost/LOCAL.md](../../five-cost/LOCAL.md) and [six-cost/LOCAL.md](../../six-cost/LOCAL.md).)*

### Corollary 3.2 (`[PROVED]`, unconditional raw monotonicity on the diagonal for $k = 2, 3$ and for $k = 4$ with $K \le 8$)

On the open diagonal $(a, s) \in (0, 1)^k$ with $K s \ge d$:
1. For $k = 2$ and $k = 3$ (and **every** $K > 0$), $n_{\mathrm{raw}}$ is strictly increasing on $[s, U_{k-1}]$ (here $U_1 = s$ for $k = 2$, and $U_2 = c_1$ for $k = 3$, so only $n_{\mathrm{raw}}(v) = K - d/v$ is used).
2. For $k = 4$ and **every** $K \in (0, 8]$ (which includes $K_D^{(4)} < 517/100$ and even $K_D^{(2)} < 6.73$), $n_{\mathrm{raw}}$ is strictly increasing on $[s, c_2]$ across the **entire** active diagonal $K s \ge d$, with zero computer search.

*Proof of (2).* On $[s, c_1]$, $n_{\mathrm{raw}}(v) = K - d/v$ is strictly increasing. On $[c_1, c_2]$, put $t := (v - c_1)/(1 - a_1) \in [0, a_2 x]$, $D_t := c_1 + t$, and $T_t := c_1 - a_1 t = s + a_1 x - a_1 t$ (note $T_t \ge s$ and $D_t = E(v)/q$). From (9), $n_{\mathrm{raw}}(v) = K(1 + a_1 t / D_t) - d c_1 / (D_t T_t)$, whose derivative in $t$ (identical to [four-cost/SHARP.md](../../four-cost/SHARP.md) §5) is
$$
\frac{d n_{\mathrm{raw}}}{dt} = \frac{c_1}{D_t^2}\left[K a_1 + d \frac{T_t - a_1 D_t}{T_t^2}\right].
$$
Since $T_t - a_1 D_t = c_1(1 - a_1) - 2 a_1 t$ decreases with $t$, and $T_t > 0$ decreases with $t$, if the bracket is positive at $t = a_2 x$ (where $D_t = E_0 := s + (a_1 + a_2) x$ and $T_t = T := s + a_1(1 - a_2) x$), it is positive for all $t \in [0, a_2 x]$. (If $T - a_1 E_0 \ge 0$, it is trivially positive everywhere.)

If $T - a_1 E_0 < 0$, substitute $d \le K s$ and clear $T^2 > 0$:
$$
K a_1 + d \frac{T - a_1 E_0}{T^2}
\ge \frac{K}{T^2}\big(a_1 T^2 + s T - a_1 s E_0\big).
$$
Set $z := s / x > 0$. Expanding $a_1 T^2 + s T - a_1 s E_0$ and dividing by $x^2$ gives
$$
z^2 + z a_1(1 + a_1)(1 - 2 a_2) + a_1^3(1 - a_2)^2
> z\big(z - a_1(1 + a_1)(2 a_2 - 1)\big).
$$
*(Audit fix: the exact coefficient of $z a_1$ is $(1 + a_1)(1 - 2 a_2) = 1 - 2 a_2 + a_1 - 2 a_1 a_2$, since $T = s + a_1(1 - a_2) x$ and $E_0 = s + (a_1 + a_2) x$ give $a_1(2 s a_1(1-a_2)) + s^2 - a_1 s(a_1 + a_2)x = s^2 + a_1 s x(1 - 2 a_2 + a_1 - 2 a_1 a_2)$, verified identically in `unified-k/verify_unified.py`.)*
It therefore suffices to prove $z \ge a_1(1 + a_1)(2 a_2 - 1)$ whenever $a_2 \in (1/2, 1)$ and $K s \ge d$. Put $q_{12} := (1 - a_1)(1 - a_2) > q$ and $A_{12} := a_1 + a_2 < A$. Since $d = 1/q - 1 - A + A s \ge 1/q_{12} - 1 - A_{12} + A_{12} s$ (as $s < 1$, dropping $a_3$ strictly lowers $d$ because $1/(1 - a_3) - 1 - a_3(1 - s) = a_3(a_3 + s(1 - a_3))/(1 - a_3) > 0$), $K s \ge d$ implies
$$
\Big(K - \Big(\frac{1}{q_{12}} - 1\Big)\Big) z \ge \frac{1}{q_{12}} - 1 - A_{12} > 0,
$$
so in particular $K > 1/q_{12} - 1 \ge a_2 / (1 - a_2)$ and $K - (1/q_{12} - 1) \le K - a_2/(1 - a_2) = (K - (K + 1)a_2)/(1 - a_2)$. On the other hand, by exact algebraic identity (verified in [verify_identities.py](verify_identities.py), Check 6, and `unified-k/verify_unified.py`),
$$
\frac{1}{q_{12}} - 1 - A_{12}
= \frac{a_1^2 + a_2^2(1 - a_1)}{(1 - a_1)(1 - a_2)} + \frac{a_1 a_2}{1 - a_2}
= \frac{a_1^2(1 - a_2) + a_2^2(1 - a_1)}{(1 - a_1)(1 - a_2)} + \frac{a_1(1 + a_1) a_2}{1 - a_2}
> \frac{a_1(1 + a_1) a_2}{1 - a_2}.
$$
Hence
$$
z > \frac{a_1(1 + a_1) a_2}{K - (K + 1) a_2}.
$$
For $0 < K \le 8$ and all $a_2 \in (0, 1)$,
$$
a_2 - (2 a_2 - 1)\big(K - (K + 1) a_2\big) = 2(K + 1) a_2^2 - 3 K a_2 + K \ge 0,
$$
because its discriminant is $9 K^2 - 8 K(K + 1) = K(K - 8) \le 0$ (at $K = 8$ it equals $2(3 a_2 - 2)^2 \ge 0$). Dividing by $K - (K + 1) a_2 > 0$ gives $z > a_1(1 + a_1)(2 a_2 - 1)$, completing the proof. $\square$

### Honest obstructions and open status for raw monotonicity (`[OBSTRUCTION]` / `[OPEN]`)

1. **Exact obstruction at large $K$ (`[PROVED]`):** On the diagonal with $K s \ge d$ and $K = B_k / L_k$ (so $S_{\mathrm{raw}} = 1$), $n_{\mathrm{raw}}'(v)$ is **not** always nonnegative! Take $k = 4$, $a = (4/5, 4/5, 1/10)$, $s = 7/20$ (verified in exact `Fraction` arithmetic in [verify_identities.py](verify_identities.py), Check 6): at $K = B_4/L_4 \approx 74.3165$, we have $K s - d \approx 0.3380 > 0$, yet $K a_1 + d(T - a_1 E_0)/T^2 \approx -22.5040 < 0$, so $n_{\mathrm{raw}}'(c_2-) < 0$.
2. **Failure of the crude bound $\Phi_i \ge 0$ even at $K = 5.17$ (`[NUMERICAL EVIDENCE — NOT PROOF]`):** At $k = 4$, $K = 5.17$, $a = (0.32, 0.20, 0.001)$, $s = 0.07$, we have $K s \ge d$ yet $\Phi_2 \approx -0.424 < 0$ (even though the actual derivative $n_{\mathrm{raw}}'$ stays strictly positive by Corollary 3.2(2)).
3. **Open question for $k \ge 5$ (`[OPEN]`):** Does $n_{\mathrm{raw}}'(v) \ge 0$ hold a.e. on $[s, c_{k-2}]$ throughout the entire active diagonal $K s \ge d$ whenever $K \le K_D^{(k)}$ (or whenever $K = K_D^{(k)}$ and $S_{\mathrm{raw}} = 1$, i.e., at global minimizers of $B_k/L_k$)? *(Numerical sanity checks at $K = 5.17$ for $k = 4, 5, 6, 7, 10$ across $15{,}000+$ random active points near $s = d/K$ found minimum raw slope $\ge 1.15 > 0$, but this is purely numerical evidence, not a proof.)*

---

## 4. General-$k$ primal upper bound $\gamma_k \le \tau_D^{(k)}$ (all $k \ge 2$, arbitrary ties)

### Theorem 4 (`[PROVED]`, valid for all integers $k \ge 2$)

Fix any integer $k \ge 2$ and any $(a, s) \in (0, 1)^k$. Let $C$ be the $k$-cost seller of §0, and let $V$ be the independent buyer placing probability $p_w := w_w / Z_k(a, s) > 0$ on each distinct value $v_w$ ($w \in \mathcal{T}_k$). Then:

1. Under the adverse-welfare tie rule, for **every** deterministic reserve $R \ge 0$ (including endpoints, ties, non-tree reserves, $R = 0$, $R = v_w$, $R = 1$, and $R > 1$),
   $$
   \mathbb{E}[L_C(R, V)]
   = \frac{1}{Z_k(a, s)}\left[E(1)\mathbf{1}_{\{R \ge 1\}} + \sum_{u \in \mathcal{T}_k \setminus \{()\}} w_u E(v_u)\big(\mathbf{1}_{\{R \ge v_u\}} + \mathbf{1}_{\{R \le v_u\}}\big)\right]
   \ge \frac{L_k(a, s)}{Z_k(a, s)},
   \tag{18}
   $$
   with **equality** at $R = 0$ (and in fact at every $R \in [0, 1) \setminus \{v_u : u \ne ()\}$). No non-tree reserve achieves strictly lower loss than $L_k / Z_k$.
2. Therefore $\sup_{R \ge 0} W_R / W^* = B_k(a, s) / (B_k(a, s) + L_k(a, s)) = \tau_D^{(k)}(a, s)$. Taking the infimum over $(a, s) \in (0, 1)^k$ gives
   $$
   \gamma_k \le \tau_D^{(k)} \qquad \forall\, k \ge 2.
   $$
3. For **every** buyer tie rule $\tau_{\mathrm{rule}}$ with well-defined expected payoffs, $\gamma_k \le \gamma_k^{\tau_{\mathrm{rule}}} \le \tau_D^{(k)}$ (where $\gamma_k^{\tau_{\mathrm{rule}}}$ is the corresponding infimum over $|\operatorname{supp}(C)| \le k$ and independent finite-mean buyers $V \ge 0$ with $W^* > 0$). In particular, whenever $\gamma_k = \tau_D^{(k)}$, we also have $\gamma_k^{\tau_{\mathrm{rule}}} = \tau_D^{(k)}$.

*Proof.*
**Part 1.** First verify the pointwise adverse-tie loss identity
$$
L_C(R, v_w) = E(v_w)\mathbf{1}_{\{R \ge v_w\}} + \sum_{j: c_j < v_w} f_j(v_w - c_j)\mathbf{1}_{\{R \le t_j(v_w)\}}
\qquad \forall\, R \ge 0,\;\; \forall\, w \in \mathcal{T}_k.
\tag{19}
$$
Fix $w \in \mathcal{T}_k$ and write $v := v_w \in [s, 1]$.
- If $R \ge v$: every feasible bid $p \ge R$ gives profit $(v - p) F(p) \le 0$. Opt-out achieves profit $0$ with acceptance $0$, so adverse ties select opt-out and $L_C(R, v) = E(v)$. On the right-hand side of (19), every $j$ with $c_j < v$ satisfies $t_j(v) < c_j < v \le R$, so every indicator in the sum vanishes. Both sides equal $E(v)$.
- If $0 \le R < v$: bidding $p = R$ gives profit $(v - R) F(R) \ge (v - R) q > 0$, so opt-out is strictly suboptimal. Any bid strictly between consecutive costs (or $> c_{k-1}$) other than $R$ itself gives the same acceptance probability at a strictly higher price, hence is strictly suboptimal. Thus only $R$ and $\{c_l : R < c_l < v\}$ can maximize profit.
  - Cost $c_0 = 0$ is always traded because $R \ge 0$ implies every feasible bid is $\ge 0$.
  - For positive costs $c_l$ ($1 \le l \le k - 1$), $(v - c_l) F_l = q x - (1 - v) F_l$. Since $1 - v \ge 0$ and $F_1 < F_2 < \cdots < F_{k-1}$, these profits are weakly decreasing in $l \ge 1$ (and for $R = 0$, $c_0$ gives $q v = q x + q s - (1 - v) q > q x - (1 - v) F_1$ because $q s > 0$ and $F_1 > q$).
  - Fix any positive cost $c_j < v$. If $R \ge c_j$, every feasible bid covers $c_j$, so $c_j$ trades (and $R > t_j(v)$ since $t_j(v) < c_j$). If $R < c_{j-1}$, then $c_{j-1} > R$ is feasible and earns $(v - c_{j-1}) F_{j-1} \ge (v - c_j) F_j \ge (v - c_l) F_l$ for all $l \ge j$, with strictly smaller acceptance $F_{j-1} < F_j \le F_l$; hence under adverse ties no bid $\ge c_j$ is chosen, so $c_j$ is missed (and $R < c_{j-1} \le U_j \le t_j(v)$). If $c_{j-1} \le R < c_j$, the bid $R$ has acceptance $F_{j-1}$ and profit $(v - R) F_{j-1}$, while $c_j$ has acceptance $F_j > F_{j-1}$ and weakly dominates all $l > j$ (which have strictly higher acceptance). Hence under adverse ties $c_j$ is missed iff $(v - R) F_{j-1} \ge (v - c_j) F_j$, i.e., $R \le c_j - (f_j / F_{j-1})(v - c_j) = t_j(v)$ (note $t_j(v) \in [U_j, c_j) \subseteq [c_{j-1}, c_j)$, and at $R = t_j(v)$ adverse ties pick $R$). Combining all three cases proves that for $0 \le R < v$, cost $c_j$ is missed iff $R \le t_j(v)$. This proves (19).

Now multiply (19) by $w_w$ and sum over $w \in \mathcal{T}_k$. By Theorem 1(1), the pairs $(w, j)$ with $c_j < v_w$ are in bijection with nonroot vertices $u = (w, j) \in \mathcal{T}_k \setminus \{()\}$, with $t_j(v_w) = v_u$ and $w_w f_j(v_w - c_j) = w_u E(v_u)$ by (5). Re-indexing the double sum by $u$ yields the equality in (18). For every $R \ge 0$ and every $u \ne ()$, $\mathbf{1}_{\{R \ge v_u\}} + \mathbf{1}_{\{R \le v_u\}} \ge 1$ (equal to $1$ if $R \ne v_u$ and $2$ if $R = v_u$), and $E(1)\mathbf{1}_{\{R \ge 1\}} \ge 0$. This gives the inequality in (18). At any $R \in [0, 1) \setminus \{v_u : u \ne ()\}$ (in particular $R = 0$, since $v_u \ge s > 0$ for all $u \ne ()$), $\mathbf{1}_{\{R \ge 1\}} = 0$ and $\mathbf{1}_{\{R \ge v_u\}} + \mathbf{1}_{\{R \le v_u\}} = 1$ for all $u \ne ()$, giving exact equality $L_k(a, s) / Z_k(a, s)$.

**Part 2.** Note $C \ge 0$ has $|\operatorname{supp}(C)| = k$, $V \ge 0$ is bounded (hence $\mathbb{E}[V] < \infty$), and $W^* = (B_k + L_k)/Z_k > 1/Z_k > 0$. By Part 1,
$$
\sup_{R \ge 0} \frac{W_R}{W^*} = 1 - \inf_{R \ge 0} \frac{\mathbb{E}[L_C(R, V)]}{W^*} = 1 - \frac{L_k}{B_k + L_k} = \frac{B_k}{B_k + L_k}.
$$
Taking the infimum over $(a, s) \in (0, 1)^k$ gives $\gamma_k \le \tau_D^{(k)}$.

**Part 3.** Under any profit-maximizing tie rule $\tau_{\mathrm{rule}}$, at any $(R, v)$ an optimal bid with larger acceptance trades additional costs with nonnegative gain (since $p^* \le v$ for every nonnegative-profit bid), so $L_{\tau_{\mathrm{rule}}}(R, v) \le L_C(R, v)$ pointwise, giving $\gamma_k \le \gamma_k^{\tau_{\mathrm{rule}}}$.

For the upper bound (reproving inequality (A) of [finite-support/THEOREM.md](../../finite-support/THEOREM.md) for completeness): fix any $(a, s) \in (0, 1)^k$ and any $\varepsilon \in (0, s)$. Replace $V$ by $V_\varepsilon := V - \varepsilon$ (all values $v_w - \varepsilon > 0$). Fix any $R \ge 0$ and $w \in \mathcal{T}_k$; let $p_1$ (acceptance $F_1$) be the bid/opt-out chosen at $v_w - \varepsilon$ under $\tau_{\mathrm{rule}}$, and $p_2$ (acceptance $F_2$) be the adverse optimizer at $v_w$. By optimality of each at its own value,
$$
(v_w - \varepsilon - p_1) F_1 \ge (v_w - \varepsilon - p_2) F_2, \qquad
(v_w - p_2) F_2 \ge (v_w - p_1) F_1.
$$
Adding these gives $\varepsilon (F_2 - F_1) \ge 0$, so $F_1 \le F_2$ (if $F_1 = F_2$, trade sets coincide). Thus the trade set under $\tau_{\mathrm{rule}}$ at $v_w - \varepsilon$ is a subset of the adverse trade set at $v_w$, and any extra missed cost $c$ satisfies $(v_w - \varepsilon - c)^+ \ge (v_w - c)^+ - \varepsilon$. Summing over the seller probabilities (which total $1$) yields
$$
L_{\tau_{\mathrm{rule}}}(R, v_w - \varepsilon) \ge L_C(R, v_w) - \varepsilon
\qquad \forall\, R \ge 0,\;\; \forall\, w \in \mathcal{T}_k.
$$
(Note: this covers $v_w - \varepsilon \le R \le v_w$ automatically, since staying out corresponds to $F_1 = 0$ and profit $0$.) Taking expectations and using Part 1, $\mathbb{E}[L_{\tau_{\mathrm{rule}}}(R, V_\varepsilon)] \ge L_k / Z_k - \varepsilon$ uniformly in $R \ge 0$, while $0 < M \le W^*_\varepsilon := \mathbb{E}[\max(C, V_\varepsilon)] \le W^* = (B_k + L_k)/Z_k$. Hence for $0 < \varepsilon < \min(s, L_k / Z_k)$,
$$
\sup_{R \ge 0} \frac{W_{\tau_{\mathrm{rule}}, R}(V_\varepsilon)}{W^*_\varepsilon}
\le 1 - \frac{L_k / Z_k - \varepsilon}{W^*_\varepsilon}
\le 1 - \frac{L_k / Z_k - \varepsilon}{W^*}
= \tau_D^{(k)}(a, s) + \frac{\varepsilon Z_k}{B_k + L_k}.
$$
Letting $\varepsilon \downarrow 0$ and then taking the infimum over $(a, s) \in (0, 1)^k$ proves $\gamma_k^{\tau_{\mathrm{rule}}} \le \tau_D^{(k)}$. $\square$

*(Remark: exact rational reserve enumeration in [verify_identities.py](verify_identities.py), Check 5, independently confirms equality at $R = 0$ and strict loss jumps at every $v_u$ ($u \ne ()$) and $R \ge 1$ for sample instances with $k = 2, 3, 4, 5$.)*

---

## 5. Summary table

| Statement | Scope | Status |
|---|---|---|
| Closed-form $h_w, v_w, b_w, g_{u,j}, w_w, L_k, B_k, \tau_D^{(k)}$; $|\mathcal{T}_k| = 1 + 2^{k-2}$; strict distinctness (multiplicity 1) | All $k \ge 2$, $(a, s) \in (0, 1)^k$ | `[PROVED]` |
| Exact telescoping $1 - S_{\mathrm{raw}} = B_k - K L_k$ (and $S = S_{\mathrm{raw}}$ under $K s \ge d$ & monotonicity) | All $k \ge 2$ (incl. $k = 2$, $K s = d$, repeated labeled nodes) | `[PROVED]` |
| General-$k$ inductive derivative bounds (14)–(15) and sufficient condition (13) / (16) / (17) | All $k \ge 2$, ordered contact cone & diagonal | `[PROVED]` |
| Unconditional raw monotonicity on $K s \ge d$ for $k = 2, 3$ (all $K > 0$) and $k = 4$ (all $0 < K \le 8$) | $k = 2, 3, 4$ | `[PROVED]` (computer-free) |
| Counterexample to raw monotonicity at tree's own $K = B_4/L_4 \approx 74.32$ on $K s \ge d$ | $k = 4$, large $K$ | `[OBSTRUCTION / COUNTEREXAMPLE]` (exact rational) |
| Universal raw monotonicity on $K s \ge d$ at $K \le K_D^{(k)}$ (or $S_{\mathrm{raw}} = 1$) | $k \ge 5$ | `[OPEN]` (positive in sampled tests at $K=5.17$, $k \le 10$) |
| Primal upper bound $\gamma_k \le \gamma_k^{\tau_{\mathrm{rule}}} \le \tau_D^{(k)}$ (all $R \ge 0$, all tie rules) | All $k \ge 2$ | `[PROVED]` |
