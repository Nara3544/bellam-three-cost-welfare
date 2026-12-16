# A strict last-hazard refinement of the true threshold-tree family

Use the notation of [TRUE-RADIAL](TRUE-RADIAL.md). This is an exact family result and uses no computer search. The activation hypothesis at the comparison level is important to the proof below.

## 1. Statement and normalization

Let $m\ge1$, $a_j\in(0,1)$, $p_i=\sum_{j\le i}a_j$, $P_i=\prod_{j\le i}(1-a_j)$, $p_0=0$, $P_0=1$, $q=P_m$, $r=(1-x)/x>0$. At a comparison odds level $\kappa>0$ put
$$
 d=(1+r)(1/q-1)-p_m,\qquad D=d/\kappa,\qquad
 T_\kappa=(1+r)/q+dH-\kappa G .
$$
Here $G=(1+r)L/q$ and $H$ is the nonroot tree weight, so $T_\kappa=(1+r)(B-\kappa L)/q$. The **activation** hypothesis is $D\le r$, equivalently $M/\kappa\le E(1-x)$. In particular $D>0$.

Replace the last hazard $b=a_m$ by **any two** $u,v\in(0,1)$ satisfying
$$
 b = u+(1-u)v .
$$
All earlier hazards and $r$ are unchanged. Thus $q$ and the largest cost are unchanged, the last seller atom splits into two positive masses and the benchmark buyer is recomputed from the new tree. The new parameter is $d_{\rm new}=d-uv$. Then
$$
 T_{\kappa,\rm new}\le T_\kappa-uvH_{\rm new}<T_\kappa .
                                                               \tag{1}
$$
Consequently if $\kappa=B/L$ of the old tree and the activation hypothesis holds, the **actual best-reserve welfare ratio** of the new tree is strictly lower. In fact for any fixed comparison level all further last-hazard splits preserve activation at that level and keep decreasing $T_\kappa$. This last assertion does not assume activation at the new, lower odds.

## 2. A two-sided slope estimate, without a running maximum

For $0\le i\le m-1$, $0\le t<1$ define the extended raw subtree coefficient $n_i(t)$ at coordinate $b'=p_i+t$ by
$$
 g_j=a_j[1-(P_i/P_j)(1-t)],\qquad
 s_j=a_j-g_j=a_j(P_i/P_j)(1-t),\quad 1\le j\le i,
$$
$$
 Q=r+p_i+t,\qquad
 Q n_i(t)=Q-D+\sum_{j\le i}g_j n_{j-1}(s_j).                  \tag{2}
$$
For $t$ in its physical step this is the ordinary recursion: the child coordinate is $p_j-g_j=p_{j-1}+s_j$. For larger $t$ the expression simply specifies the same prefix with a hypothetical next hazard at least $t$. The recursion is finite with positive denominators and differentiable on $0<t<1$; it is continuous at zero. At $t=0$, $g_i=0$ and the two representations of the preceding endpoint agree.

Claim:
$$
 0\le n_i(t)\le1+p_i,\qquad
 -\frac{n_i(t)}{1-t}\ \le\ n_i'(t)\ \le\ \frac{n_i(t)}{t}
 \qquad (0<t<1).                                             \tag{3}
$$
The sign of $n_i'$ itself need not be positive. To prove (3) write $h_j=g_j'=a_jP_i/P_j$, $s_j=(1-t)h_j$. The identities
$$
 \sum_{j\le i}h_j(1+p_{j-1})=p_i,\qquad
 \sum_{j\le i}g_j(1+p_{j-1})=p_i t+\sum_{j\le i}a_jp_{j-1}
$$
follow by telescoping $h_j(1+p_{j-1})=P_i(p_j/P_j-p_{j-1}/P_{j-1})$ and by $g_j=a_j-(1-t)h_j$. Work by induction, allowing the sums below to be empty. Since $D\le r$, $Q n_i\ge p_i+t$. The induction upper bound gives
$$
 Q n_i\le Q+p_i t+\sum_{j\le i}a_jp_{j-1}
       \le Q+p_i(t+p_i)\le Q(1+p_i).
$$
Set $C_i=Qn_i$ and write $n_j^{\rm c}$ and $(n_j^{\rm c})'$ for $n_{j-1}$ and its derivative at $s_j$. Then
$$
 C_i'=1+\sum_{j\le i}h_j[n_j^{\rm c}-g_j(n_j^{\rm c})'] .
$$
For the upper bound, $g_j\ge t h_j$, $0\le g_j=a_j-s_j<1-s_j$ and the child lower derivative estimate give
$$
 \begin{aligned}
 tC_i'&\le t+\sum_{j\le i}g_j n_j^{\rm c}
          +t\sum_{j\le i}h_j\frac{g_j}{1-s_j}n_j^{\rm c}\\
 &\le t+\sum_{j\le i}g_j n_j^{\rm c}+t p_i
 \le C_i .
 \end{aligned}
$$
This is stronger than $t n_i'\le n_i$. For the lower bound, using the child upper derivative estimate and $(1-t)h_j=s_j$, we get
$$
 (1-t)C_i'+C_i
 \ \ge\ 1-t+Q-D+\sum_{j\le i}s_j n_j^{\rm c}
 \ \ge\ 1+p_i\ \ge\ (1-t)n_i .
$$
This is exactly $n_i'(t)\ge-n_i(t)/(1-t)$. Both induction estimates include the empty case, proving (3). Integrating the lower estimate gives
$$
 n_i(u)\ge(1-u)n_i(0)\qquad(0<u<1).                         \tag{4}
$$
In fact $n_i(t)/(1-t)$ is strictly increasing since $(1-t)n_i<1+p_i$ in the open interval.

## 3. Telescoping through the actual tree

For any hazard vector at this same $D$, the quantity $G-DH$ can be evaluated by summing the root edge gains times the raw coefficients:
$$
 G-DH=\sum_{j=1}^m a_j n_{j-1}(0).                           \tag{5}
$$
Indeed a unit incoming numerator gain at coordinate $p_i+t$ contributes 1 to $G$, $1/Q$ to $H$, and forwards $g_j/Q$ units of gain to the child of rank $j$. This is (2) divided by $Q$. Equation (5) is an arithmetic identity, not a claim that these raw values solve a clipped prefix optimization.

Let $i=m-1$. In (5) all terms except the last remain unchanged after splitting, while the last term $b n_i(0)$ becomes $u n_i(0)+v n_i(u)$. The latter endpoint uses the old prefix and $t=u$, since the newly added hazard $u$ has zero outgoing gain at its endpoint. Therefore
$$
 (G_{\rm new}-D H_{\rm new})-(G-DH)
 =v[n_i(u)-(1-u)n_i(0)]\ge0 .
$$
Multiplying by $-\kappa$ and accounting for the additional change $d_{\rm new}-d=-uv$ gives (1). In particular, at an activated tree's own odds level,
$$
 \frac{B_{\rm new}}{L_{\rm new}}\le
 \frac{B}{L}-\frac{uvH_{\rm new}}{G_{\rm new}} .
$$

This refinement changes the buyer as well as the seller. It is a result inside the threshold-tree family, not an unconditional classification of optimizers or a pointwise improvement for a fixed buyer. The proof does not assert the same conclusion in the absence of the activation hypothesis.
