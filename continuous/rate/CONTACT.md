# No skipped seller nodes at large finite optima

**Theorem.** In the true-welfare adverse-tie model of [the coefficient proof](LIMIT.md), there exists an integer $k_0$ such that for every $k\ge k_0$, every attaining seller, and **every** one-high attaining buyer selected as in [ADJACENT §2](../ADJACENT.md), the following holds. Scale the high value to the fixed $H$ of the unrestricted optimizer with seller top 1. At each genuine seller atom $c$ the high bid profit $(H-c)F_k(c)$ equals its maximum over prices at least $c$. Moreover the smallest strictly positive cost tends uniformly to the switch $a$. This is non-effective; in particular it does **not** assert $k_0\le5$.

A strict downward drop between consecutive contact profits is still allowed by this theorem. A separate argument is needed to exclude it. We use LIMIT §§1, 2, 4 and 6 for qualitative convergence, hole geometry and a strict limiting inequality; the first-order coefficient itself is unnecessary.

## 1. Notation and the initial gap

Argue along any sequence of such attaining pairs with $k\to\infty$. Write $F_k$ for the original seller and $M_k=\delta_H+Q_k$ in high-atom units for the original buyer, $g_k=\gamma_k$, $\lambda_k=1-g_k$, and $R_0=10H/11$. The seller top and every low value are at most $R_0$. By LIMIT, $g_k\to g=\Gamma$, $Q_k\Rightarrow Q$ with uniform convergence of low CDFs to this atomless limit, and $F_k\Rightarrow F$, where $F(s)=(H-1)/(H-\max\{a,s\})$ up to 1, then 1. Write $p=F(0)$, $d(s)=H-s$, $N$ for the continuous limiting prefix, and $\ell\in(0,a)$ for its activation.

For clarity the original smallest cost equals zero. Otherwise subtract that positive cost from all seller costs and buyer values, flooring buyer values at zero. Reserves below the old minimum were equivalent to that minimum; all new reserves correspond to old ones by translation. Actual lost gains are unchanged while every first-best welfare falls by the positive cost. The new benchmark is positive by the positive loss, contradicting worst optimality.

In fact the second cost is bounded below uniformly along the sequence. If $b_k$ is the least buyer value then $E_{F_k}(b_k)\ge\lambda_k m_{F_k}/g_k$ where $E_X(v)=\int_0^v X$, $m_X=H-E_X(H)$ for any seller here. Indeed every positive-mass buyer type is tight under the original pointwise feasible law by averaging; potential loss bounds actual loss. Hence $b_k$ is bounded below by a positive constant and $F_k(b_k-)>0$. By [SUPPORT §3](../SUPPORT.md), collapsing every cost strictly below $b_k$ to zero preserves worst optimality: the pointwise comparison there uses only attainment against the given buyer, and this replacement does not increase support. By [ADJACENT](../ADJACENT.md), the original seller has exactly $k$ costs and no attaining seller can have fewer. Thus no positive original cost is below $b_k$. Consequently $F_k(0)\to p$, $F_k\to F$ uniformly on $[0,H]$, and the largest positive-price atom mass tends to zero.

With $G_k(s)=\max_{t\ge s}(H-t)F_k(t)/(H-s)$ for $0\le s<H$, the holes $F_k<G_k$ have uniformly vanishing diameters, by LIMIT §4. They are away from zero for large $k$: no positive costs occur in a common initial segment, a hole must end at an atom, and a hole containing zero cannot have vanishing length. Every positive atom belongs to one cell $(l,r]$ of a hole: $G_k$ is continuous away from zero and an upward jump of $F_k$ has a left neighborhood of strict inequality. Both endpoints are contacts, even for touching cells. Throughout a hole $G_k(s)=B/(H-s)$ with $B=(H-r)F_k(r)=(H-l)F_k(l)$, and the original high buyer accepts through $r$ at every interior reserve.

## 2. Comparison with an alternative contact seller

Consider a sequence of comparison sellers $X=X_k$ on $[0,R_0]$, with at most $k$ costs, an atom at zero and $X\to F$ uniformly. Require that all its node profits are nonincreasing in the price order, including zero. Write its positive nodes as $z_i$ with masses $u_i$, preceding CDF levels $P_{i-1}=X(z_i-)$ and $z_0=0$. For $z_i<v\le H$ the missed-cost threshold is
$$
 t_i(v)=z_i-(v-z_i)u_i/P_{i-1}\ \in[z_{i-1},z_i).                 \tag{1}
$$
Indeed the node profits for $v$ are the high profits minus $(H-v)$ times the CDF and thus nonincreasing. The node $z_i$ is a best bid covering this rank when $R<z_i$; the preceding node weakly beats it at earlier reserves, and comparing the reserve itself on $[z_{i-1},z_i)$ gives (1). Ties favor lesser acceptance. Threshold endpoints carry zero mass under continuous prefixes.

Let $P$ denote the canonical prefix of $X$ at **target $g_k$** through $H$, and $\ell_X$ its activation. By [CANONICAL](../CANONICAL.md), $P(H)\le1$: otherwise some buyer defeats $g_k$ for this at-most-$k$ seller, impossible. The probability law $dP$ through $H$ padded to one at $H$ gives expected loss at most $\lambda_k$ times first best for each $v\le H$, including $v=H$ where the pad means shutdown. It is not necessary to use that law on values above $H$.

We will use that $P\to N$ uniformly, and that on the common active range $P'\to N'$ in essential sup norm (extend $N'$ below $\ell$ continuously by its active value there). In particular $P$ is uniformly Lipschitz and for all large $k$ has a uniformly positive a.e. derivative above activation. Here is a proof independent of mesh ratios. We have $\ell_X\to\ell$ and $\alpha=\max_{i\ge1}u_i/P_{i-1}=o(1)$. First solve the raw equation with prefix zero through $\ell_X$, namely for $v\ge\ell_X$,
$$
 E_X(v)P(v)=g_k E_X(v)-\lambda_k m_X+
       \sum_{z_i<v}u_i(v-z_i)P(t_i(v)).                            \tag{2}
$$
The sup contraction factor is at most $1-X(0)$ by the always trading zero atom and $E_X(v)\le v$. The kernel is continuous on continuous inputs; the zero extension joins continuously at $\ell_X$. The Picard iterates are uniformly bounded and uniformly Lipschitz, since $E_X$ is bounded away from zero on the active domain and the new Lipschitz constant is at most a fixed constant plus $\alpha$ times the old one. This follows by differentiating between nodes; each new summand enters with zero weight. Testing the limiting $N$ in this raw equation gives a uniform $o(1)$ residual by (1), the uniform convergence of $X$ to $F$ and $\ell_X\to\ell$ (use $N=0$ below $\ell$, with at most an $o(1)$ mismatch between activations). The integral against $dX$ with integrand $(v-c)^+N(c)$ converges uniformly by bounded variation of the integrand uniformly in $v$. Thus the raw fixed points converge uniformly to $N$. For a.e. active $v$,
$$
 E_X P'=(g_k-P)X+
 \sum_{z_i<v}u_i\{P(t_i(v))-(v-z_i)(u_i/P_{i-1})P'(t_i(v))\}.
$$
The affine maps in active summands have nonzero slope, so preimages of exceptional sets are null. The derivative terms on the right sum to $O(\alpha)$, and the rest converge uniformly to the corresponding limiting expression, using (1) and uniform CDF convergence also for integrals of $N$ truncated at $v$. This gives the asserted derivative convergence by [POSTING §1](../POSTING.md), including one-sided limits at activation. Hence the raw prefix increases above activation for large $k$, so is the canonical prefix by the running-maximum criterion.

For an arbitrary seller $Y$ here, define its aggregate correction for trading more than at the reserve itself,
$$
 \mathcal R_Y(P)=\sum_{c>0}\Pr_Y(C=c)\int_{v>c}
 (v-c)[P(c)-P(t_{v,Y}(c))]\,dM_k(v)
$$
with the actual missed-cost cutoff of CANONICAL. Put
$$
 \begin{split}
 w_k(s)&=\int(v-s)^+\,dM_k(v),\quad Y_k(s)=Q_k((s,R_0]),\\
 D_{k,P}(s)&=\lambda_k Q_k([0,R_0])+
                  \int_{(s,R_0]}(g_k-P(v))\,dQ_k(v),\\
 J_{k,P}(s)&=(1+Y_k(s))P(s)+D_{k,P}(s)-w_k(s)P'(s)
 \end{split}
$$
with $P'=0$ before activation. On closed intervals strictly above $\ell$, $J_{k,P}\to J$ in essential sup, and on $[0,R_0]$ convergence holds in $L^1$ by the uniform bounds and shrinking activation mismatch. The limiting notation is that of LIMIT.

The exact comparison is
$$
 0\ \ge\ \int_0^{R_0}(X-F_k)J_{k,P}\,ds+
       \mathcal R_{F_k}(P)-\mathcal R_X(P).                         \tag{3}
$$
Indeed against the **fixed original** $M_k$ the aggregate loss less $\lambda_k$ times the benchmark is nonnegative for $F_k$ under every probability law on reserves, whereas it is nonpositive for $X$ under the chosen law. To compute new minus old, first pretend all open buyers post at their reserve. Writing $\phi=X-F_k$, $U(v)=\int_0^v\phi$, the change for each low type is
$$
 (g_k-P(v))U(v)+\lambda_k U(H)
       +\int_{(0,v]}(v-c)P(c)\,d\phi(c);
$$
this includes the benchmark change $U(v)-U(H)$. The high buyer's benchmark does not change, and the high posting contribution is the same Stieltjes term plus $(1-P(H))U(H)$ due to the pad at $H$. To avoid that additional signed term, **instead pad at a common price $R_0$ and retain $dP$ only below $R_0$**. All low buyers are at most $R_0$ (at equality they shut down), and the high buyer trades efficiently at every reserve in $[R_0,H)$. Moving the $H$ pad to $R_0$ only improves high welfare. Thus the same signs hold and now the high posting contribution is just the Stieltjes term. Fubini and integration by parts of $\int w_k P\,d\phi$ have zero boundary terms by $P(0)=0$ and $\phi(R_0)=0$. Actual bids subtract precisely the respective corrections, proving (3). In particular no differentiability with respect to a seller parameter or a buyer measure is asserted.

## 3. A same-budget contact competitor

Fix any threshold $\tau\in(\ell,a)$. For each hole $(l,r)$ with $l<\tau$, delete all of its positive atoms and transfer their mass to zero. These are called low holes. For the remaining holes, write $c_1<\cdots<c_n=r$ for the original atoms in $(l,r]$, $u_i$ for their masses, $P_0=F_k(l)$, and $P_i=F_k(c_i)$. Preserve those masses and replace the prices within the hole by
$$
 z_i=H-B/P_i,\qquad z_0=l,\qquad h_i=z_i-z_{i-1}.
$$
Then $l<z_1<\cdots<z_n=r$, $z_i\le c_i$, and every new node in the cell has high profit $B$. Across cells these profits are nonincreasing, since $B$ is the suffix maximum. At zero the new CDF is at least the left-end level of the first remaining cell (in fact equal), so the zero profit is at least the first remaining high profit. Thus this seller is contact in the sense of §2. It has at most $k$ costs, and uniformly converges to $F$: the low holes end below $\tau+o(1)<a$, so their total positive mass tends to zero; every retained mass moves a uniformly vanishing distance and $F$ is continuous on $[0,H]$ from the right at zero. This proves all the hypotheses on $X$ used in §2.

Once the prefix $P$ of this competitor is fixed, the right side of (3) is additive over transported atoms. A mass $u$ moved from $c$ to $z\le c$ contributes $u\int_z^c J_{k,P}$ to the integral, even if moved to zero. The original and new corrections each use their own seller and associated cutoffs; no common-cutoff assumption is made.

For any deleted atom $c$ the total contribution is at least $u\int_0^c J_{k,P}$, since its new correction vanishes. On $[0,a]$ the limiting $F=p$ is constant. By [POSTING §§3–4](../POSTING.md), $K(t)=\int_0^t F(s)J(s)\,ds$ is strictly positive for $0<t<a$. Thus this contribution is bounded below by a fixed positive constant times $u$ for all large $k$, using $L^1$ convergence, the common positive lower bound on positive costs and $c\le\tau+o(1)<a$. This treats even an entire hole crossing activation.

## 4. A strict local estimate even for a tiny skipped atom

In a retained hole let $L=r-l$, $d_l=H-l$, $A_i=c_i-z_i\ge0$, and set
$$
 A_*=\sum_i u_i A_i,\qquad S_*=\sum_i u_i(z_{i-1}-l).
$$
Here $A_*\le(1+O(L))S_*$ uniformly. Indeed
$$
 A_*\le\sum_{i<j}u_i h_j,\qquad
 S_*=\sum_{i<j}h_i u_j,\qquad
 u_i/h_i=B/[(H-z_{i-1})(H-z_i)].
$$
The last ratio is nondecreasing in $i$, so in fact $A_*\le S_*$ exactly. The cell has $S_*=0$ exactly when it is a singleton; then $A_*=0$ as well. All estimates below are relative to these quantities, not to $L^2$.

The integral term in (3) for this cell is $J(l)A_*+o(1) A_*$ by uniform convergence on the active band and vanishing diameters. For the high buyer the original cutoff is at most $l$, and the new one equals $z_{i-1}$ by (1) and the cell identity. Consequently the original minus new high correction, per unit mass of this atom, is at least
$$
 (H-c_i)\{P(c_i)-P(z_i)+P(z_{i-1})-P(l)\}
       -A_i [P(z_i)-P(z_{i-1})].
$$
The summed bound is $d_l N'(l)(A_*+S_*)-o(1)(A_*+S_*)$, since active derivatives converge uniformly in essential sup, the limiting derivative is continuous and the subtracted term is $O(L)A_*$ after weighting.

For the low correction the possible loss is only $o(1) A_*$. Here is the estimate including tiny atoms and nearby buyer types. Put $\beta_i=u_i/P_{i-1}$, so that $\beta_i=O(L)$ (the two endpoint levels differ by $O(L)$ and the first is bounded below). For $c_i<v\le H$, the original missed cutoff is at most $c_i-(v-c_i)\beta_i$: a missing price must weakly beat bidding $c_i$ while accepting at most $P_{i-1}$. An empty missed set also obeys this inequality because
$$
 c_i-(v-c_i)\beta_i=z_i-(v-z_i)\beta_i+(1+\beta_i)A_i\ge z_{i-1}.
$$
For prices $x\in[z_i,c_i]$ consider
$$
 T(x)=(v-x)^+\{P(x)-P(x-(v-x)^+\beta_i)\}.
$$
Its value at $z_i$ is the new correction per unit mass and its value at $c_i$ lower bounds the old one, also when $v\le c_i$. All active arguments in this formula lie in $[l,r]$. This function is absolutely continuous, including through $x=v$; where $x<v$ its derivative is
$$
 -[P(x)-P(x-(v-x)\beta_i)]
 +(v-x)\{P'(x)-(1+\beta_i)P'(x-(v-x)\beta_i)\}.
$$
It is uniformly $o(1)$ in essential sup by the active derivative convergence, continuity of $N'$ and $\beta_i=O(L)$. The affine argument has positive slope, so null derivative exceptions do not affect the bound. For $x>v$ the derivative is zero. Thus the original minus new low contribution is at least $-o(1)A_*$ after integrating and summing, even for an atom of $Q_k$ at an endpoint.

The full cell contribution to (3) is therefore at least
$$
 [J(l)+d_l N'(l)]A_*+d_l N'(l)S_* -o(1)S_* .
$$
Since $0\le A_*\le S_*$, it is bounded below by a fixed positive constant times $S_*$ for all large $k$. Indeed both $d_lN'(l)$ and $J(l)+2d_lN'(l)$ are uniformly positive by LIMIT §6 on $[\tau,R_0]$. This bound remains valid for singleton holes: their contribution is nonnegative, without any error independent of $S_*$.

## 5. Conclusion

Equation (3) is incompatible with any deleted atom or any retained cell with two or more atoms, however small their masses. Hence along the arbitrary sequence, for all sufficiently large $k$ each hole is a singleton and every node is a high-profit contact (zero included since there is no initial hole). No positive atom lies below $\tau$. The threshold $\tau$ can be fixed arbitrarily close to $a$ from below; weak convergence to a law with positive density just right of $a$ gives the reverse bound on the first positive price. This proves the asserted convergence.

Taking just one fixed $\tau\in(\ell,a)$ already proves eventual contact. If no common $k_0$ existed, one could choose a sequence of increasing $k$ and violating attaining pairs, contradicting the proof. The same subsequence argument gives uniformity for the first price. No quantitative threshold follows. ∎
