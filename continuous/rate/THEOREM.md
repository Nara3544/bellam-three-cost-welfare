# No internal high-profit drops: eventual exact staircase structure

**Theorem.** In the model and scale of [CONTACT](CONTACT.md), there exists an integer $k_1$ such that for every $k\ge k_1$, every attaining seller, and every one-high attaining buyer selected as in [ADJACENT §2](../ADJACENT.md), the seller has exactly $k$ nodes
$$
 0=c_0<c_1<\cdots<c_n=T_k,\qquad n=k-1,
$$
and the CDF satisfies
$$
 (H-c_i)F_k(c_i)=H-T_k\qquad(1\le i\le n).
$$
The zero node has a *strictly larger* high profit. Thus the seller is exactly an equal-revenue staircase, not merely close to one. In this scale $T_k\to1$ and $a_k:=H-(H-T_k)/F_k(0)\to a$, with $0<a_k<c_1$ for large $k$. Neither the integer $k_1$ nor the stationary mesh for each finite $k$ is specified by this proof. In particular this is not a claim for $k=5$, or an assertion that the equal-loss **buyer** benchmark is sharp.

## 1. Preparation

Apply [CONTACT](CONTACT.md) first, retaining its notation throughout, including comparison (3) with a prefix of the *alternative* seller but the *original* one-high buyer. All original node profits $B_i=(H-c_i)P_i$, $P_i=F_k(c_i)$, are nonincreasing for sufficiently large $k$. The masses $u_i=P_i-P_{i-1}$ for $i\ge1$ have $\max_i u_i=o(1)$, and $P_0\to p>0$. The first positive node tends to $a>\ell$, and $F_k\to F$ uniformly on $[0,H]$. For any contact seller on these nodes the correction of node $i\ge1$ with prefix $P$ in CONTACT is
$$
 u_i\int T_P(c_i,v,\beta_i)\,dM_k(v),\qquad
 \beta_i=u_i/P_{i-1},\quad
 T_P(x,v,\beta)=(v-x)^+\{P(x)-P(x-(v-x)^+\beta)\}.
 \tag{1}
$$
This follows from CONTACT (1), including $v=x$ by zero gain. Here $P$ without an index denotes the comparison reserve prefix, not a CDF height. The zero node has zero correction.

The limiting functions $E,N,J,K$ satisfy:
1. $E^2J$ is continuous and strictly increasing on $[\ell,R_0]$, using the active derivative at $\ell$;
2. $K(a)=0$, $K<0$ on $(a,1)$ and $J(a)<0$;
3. If $y\ge a$ and $J(y)=0$, then $K(y)<0$.

For the first two claims up to price 1 use [POSTING §4](../POSTING.md), with $K(x)=\int_0^x FJ$. Above 1 the same definitions extend with $F=1$, $w=H-s$, $Y=0$, $D=\lambda Q([0,1])$, and $N''=-2N'/E$. Hence $(E^2J)'=2E(N+D+E N')>0$ there, with no jump at 1. Since $K$ is negative immediately to the right of $a$, strict increase of $E^2J$ forces $J(a)<0$. Any zero $y\ge a$ therefore satisfies $y>a$ and $J<0$ on $[a,y)$, proving the third claim regardless of whether $y\le1$.

## 2. Two independent node motions

Suppose the theorem's equality fails arbitrarily far out. Choose a sequence of violating optimizers with $k\to\infty$ and for each select a drop $B_{j-1}>B_j$ with $2\le j\le n$. Pass to a subsequence with
$$
 c_{j-1}\to x,\qquad c_j\to y,\qquad a\le x\le y\le R_0.
$$
The first motion, at **fixed** $k$, is to move $c_{j-1}$ right by $t>0$, holding all masses fixed. Choose
$$
 0<t<\min\{1/k,\ (c_j-c_{j-1})/2,\ (B_{j-1}-B_j)/(2P_{j-1})\}.
$$
The new profit of $j-1$ decreases by $tP_{j-1}$, keeping the strict comparison with $j$ and preserving the comparison with $j-2$ even if tied. The second motion, separately from the original seller, moves $c_j$ left by $t$, using the same upper bound with $P_j$ instead of $P_{j-1}$. Its profit increases by $tP_j$, leaving all constraints intact, including a possible tie with $j+1$ before the motion. Neither motion moves a price outside $[0,R_0]$ or creates a zero mass. This includes $j=2$ or $j=n$. There is no uniform lower bound on $t$ required.

For either motion let $i$ be the moved index, $\sigma=+1$ for the first and $-1$ for the second, and $X$ the resulting alternative. For **every** such choice of $t$ at each $k$, $X\to F$ uniformly. Thus the bounds of CONTACT §2 apply uniformly over these choices (otherwise take a violating subsequence of choices). In particular on a fixed interval $[a-\epsilon,R_0]$ with $a-\epsilon>\ell$, $P'\to N'$ and $J_{k,P}\to J$ in essential sup, where $P$ is always chosen for $X$ at target $g_k$. This gives
$$
 \int(X-F_k)J_{k,P}
     =-\sigma u_i t\,[J(c_i)+o(1)].
 \tag{2}
$$
Indeed the CDF difference is the signed constant $-\sigma u_i$ on the swept interval, up to endpoints, and $J$ is continuous there. The term $D_{k,P}$ inside $J_{k,P}$ includes the full benchmark change; the original buyer measure is not varied.

For the corrections in CONTACT (3) all other indices have *identical* price, mass and preceding CDF level, hence cancel exactly by (1) with the same $P$. At the moved node the slope $\beta_i$ is unchanged. On the swept interval in $x'$, $T_P(x',v,\beta_i)$ is absolutely continuous; below $v$ its a.e. derivative is
$$
 -[P(x')-P(x'-(v-x')\beta_i)]
 +(v-x')\{P'(x')-(1+\beta_i)P'(x'-(v-x')\beta_i)\}.
$$
The arguments are inside $[a-\epsilon,R_0]$ for large $k$, since $x'\ge c_1-o(1)$ and $\beta_i=o(1)$. Their difference is uniformly $o(1)$; $P'$ is uniformly close in essential sup to the continuous $N'$. The derivative is therefore $o(1)$ uniformly in essential sup, with null exceptional sets allowed to depend on $v$ because the inner affine slope is positive. Above $v$ the derivative is zero, and at $x'=v$ the two formulas join continuously. Integrating first over $x'$ and then against the uniformly bounded $M_k$ gives
$$
 |\mathcal R_{F_k}(P)-\mathcal R_X(P)|=o(1)u_i t .                    \tag{3}
$$
This uses no lower bound on the moved mass, no upper bound on the number of nearby buyer atoms, and no derivative of $P$ with respect to $t$. In particular an atom crossing the moved node is included.

Substitute (2)–(3) in CONTACT (3), divide by the positive $u_i t$ for each fixed $k$, and take the subsequential limits. The first and second motions give respectively
$$
 J(x)\ge0,\qquad J(y)\le0.
$$
The strict increase of $E^2J$ forces $x=y$ and $J(y)=0$. In particular $K(y)<0$ by §1.

## 3. A feasible one-sided rescaling contradicts the drop

At each fixed $k$ start again at the original seller. Choose
$$
 0<t<\min\{1/k,\ 1/2,\ (B_{j-1}-B_j)/(2B_{j-1})\}.
$$
Replace $P_i$ by $(1-t)P_i$ for all $0\le i<j$ and leave all remaining CDF heights and all prices unchanged. Each early mass scales by $1-t$, mass $u_j$ increases by $tP_{j-1}$, and the later masses do not change. In particular the atom at zero stays positive and all masses remain positive. All early profits scale by the same positive constant, preserving even exact ties; the drop at $j$ stays strict. This is an admissible at-most-$k$ contact alternative $X$ on the same interval. Again its canonical prefix $P$ has the uniform estimates in CONTACT §2 for every such choice of $t$.

Now $X-F_k=-tF_k$ below $c_j$, and zero at and above $c_j$. Thus
$$
 \int(X-F_k)J_{k,P}=-t\int_0^{c_j} F_k(s)J_{k,P}(s)\,ds
                  =-t\{K(y)+o(1)\}.                                 \tag{4}
$$
The limit uses uniform convergence of $F_k$, $L^1$ convergence of $J_{k,P}$ including activation, and $c_j\to y$. This is the full posting and first-best comparison, not just a movement of masses holding the benchmark fixed.

Using (1) with the same prefix for both corrections, indices $i>j$ cancel. At $1\le i<j$ the ratio $\beta_i$ is unchanged, so the aggregate correction difference from these indices is at most
$$
 Ct\sum_{1\le i<j}u_i\beta_i=o(t)
$$
by uniform Lipschitz continuity of $P$, bounded total buyer mass, bounded price range, and $\max_i\beta_i\to0$. At $j$ the ratio becomes $\widetilde\beta_j=(\beta_j+t)/(1-t)$. Its change is $O(t)$ and its new value is $O(\beta_j+t)$. For each $v$, the correction per unit mass is bounded by $C\widetilde\beta_j$ at the new ratio and changes by at most $C|\widetilde\beta_j-\beta_j|$, again by Lipschitz continuity. The correction difference at this node is at most
$$
 C\{t(\beta_j+t)+u_j t\}=o(t)
$$
after integration. The constants are uniform because $P_0$ stays bounded away from zero. No gap-size bound is invoked.

By CONTACT (3), (4) and these corrections, $0\ge -t(K(y)+o(1))$; divide at each fixed $k$ by $t>0$ and pass to the subsequence. This yields $K(y)\ge0$, a contradiction. Thus an unbounded sequence of violations cannot exist, proving the claimed eventual equality of **all positive-node** high profits.

## 4. Endpoints and meaning

For a fixed $s\in(a,1)$ there are positive nodes approaching $s$ by weak convergence and the positive density on either side. Their common high profit therefore tends to $(H-s)F(s)=H-1$, since $F_k\to F$ uniformly and $F$ is continuous there. The final node has CDF 1, hence $H-T_k\to H-1$ and $T_k\to1$. At the zero node $HF_k(0)\to Hp>H-1$ since $a>0$. Thus there is a strict initial drop for all sufficiently large $k$. The formula for $a_k$ now gives $a_k\to a>0$, and $F_k(c_1)>F_k(0)$ gives $c_1>a_k$. At positive nodes and at $a_k$ the CDF equals $(H-T_k)/(H-s)$. Its successive differences are exactly the masses obtained by rounding each continuous equal-revenue cell to its right endpoint, with the initial atom at zero retained. ∎

This is a statement about optimal **sellers**, not a claim that any prescribed finite buyer is worst. In particular the buyer may require a branching construction rather than one low buyer per seller node. All limits in the proof follow uses of exact finite comparisons; neither infinitesimal feasibility at a limiting tie nor a uniform lower bound on perturbation size is needed.
