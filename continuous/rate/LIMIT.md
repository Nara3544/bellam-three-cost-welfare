# The unrestricted leading coefficient for finite seller support

## Statement and prerequisites

Use independent nonnegative finite-mean laws, true welfare, adverse buyer ties (smallest acceptance, opt-out at zero profit), and seller acceptance at equality. Let $\gamma_k$ be the worst best-reserve ratio for at most $k$ seller costs; $\Gamma$ is the ratio without that restriction. In the notation of the [equal-revenue mesh note](ER-MESH.md), the exact asymptotic is
$$
 \boxed{\displaystyle
 \lim_{k\to\infty} k(\gamma_k-\Gamma)
 = C_{\rm ER}=\frac{1}{2B}\left(\int_a^1\sqrt{A(s)}\,ds\right)^2 .}
$$
The coefficient is strictly positive. This formula uses the unique continuous minimizer and a bounded-interval quadrature of its functions. It does **not** assert that a finite optimizer is an equal-revenue staircase. In particular, it is not a formula for the exact values at each finite $k$.

We use the [finite attaining high-root construction](../ADJACENT.md), [normalized compactness bounds](../RATE.md), [canonical reserve criterion](../CANONICAL.md), [posting prefix and low buyer formulas](../POSTING.md), and [unique continuous extremizer](../global/README.md). The matching upper bound is the staircase construction in [ER-MESH.md](ER-MESH.md), §§1–4. The proof below establishes the lower bound for **arbitrary finite extremizers**, without any imposed mesh or seller-support shape.

## 1. A fixed normalization and two converging laws

Use the continuous extremizer with highest seller cost $1$, high value $H$, and switch $a$. Put $g=\Gamma$, $\lambda=1-g$ and use $H$ as a *fixed* normalization for all finite high buyers as well. For each $k\ge2$ choose an attaining seller $F_k$ and the one-high attaining buyer from ADJACENT §2, rescaling all prices by the same positive factor so that the buyer's high value is exactly $H$. Write $T_k$ for the seller top and $M_k=\delta_H+Q_k$ for the buyer in units of one high atom. All lows are in $[0,T_k]$. By RATE §1, $T_k\le R_0:=(1-1/11)H<H$ and the unnormalized buyer masses are bounded. The unrestricted upper bound from ER-MESH gives $\gamma_k\to g$.

On this compact domain every weakly convergent subsequence of the probability laws has an attaining unrestricted limit: the benchmark is continuous and bounded away from zero by the high mass, and the adverse loss is upper semicontinuous at each fixed reserve, as in RATE §2. The limit buyer has its highest value exactly $H$ since the high mass is bounded below and the low support is uniformly separated. Therefore the unique-pair classification fixes the limit **including scale**. Thus
$$
 F_k\Rightarrow F,\qquad Q_k\Rightarrow Q,\qquad
 B_k:=\int\mathbf E_{F_k}\max(C,v)\,dM_k(v)\ \longrightarrow\ B,
$$
where $F(s)=(H-1)/(H-\max(a,s))$ on $[0,1]$, $F=1$ above 1, and $M=\delta_H+Q$ is the continuous optimum in high-unit normalization. The low measure $Q$ has a bounded density supported on $[a,1]$, and the CDFs of $Q_k$ converge uniformly. No convergence rate for the marginals, convergence of $T_k$, or absence of vanishing outlier atoms is presumed.

## 2. A physical suffix fill and its admissible reserve law

On $[0,H)$ define
$$
 G_k(s)=\frac{\max_{s\le t\le H}(H-t)F_k(t)}{H-s};
$$
extend by one above the top and by zero on negative prices. As in RATE §3, $G_k$ is a CDF, $F_k\le G_k$, $G_k=1$ above $T_k$, and $G_k$ is uniformly Lipschitz on $[0,H]$ with $G_k(0)\ge 1/11$. Its high profit is nonincreasing, so under this seller every type $v\le H$ posts at the reserve while open. On any $[\epsilon,R_0]$, $F_k$ converges uniformly to $F$, which already has nonincreasing high profit. This gives uniform convergence of $G_k$ to $F$ there and then on $[0,H]$ by the common right Lipschitz bound at zero. The gap $\int_0^H(G_k-F_k)$ therefore vanishes by dominated convergence, even if $F_k(0)$ itself does not converge.

Use the canonical posting prefix $N_k$ for $G_k$ at target $g$ (not at $\gamma_k$) up through $H$. Write $E_k(v)=\int_0^v G_k$, $m_k=H-E_k(H)$ **for the fill**, and $E_k(\ell_k)=\lambda m_k/g$. These means and activation points converge to the continuous values $m,\ell$ with $0<\ell<a$. The prefix is zero through activation, and for $v\ge\ell_k$ solves
$$
 E_k(v)N_k(v)=gE_k(v)-\lambda m_k+
                 \int_{(0,v]}(v-c)N_k(c)\,dG_k(c).                  \tag{1}
$$
By POSTING §1 the solution is strictly increasing above activation and hence is the canonical one. This applies all the way through $H$ by extending the posting CDF with value 1. Crucially $N_k(H)\le1$: the unrestricted theorem guarantees at least $g$ for the filled seller against **every** buyer, so canonical necessity applies on this same horizon. These assertions apply also to any other posting seller used below, for the same high value $H$.

Here $N_k\to N$ uniformly, and $N_k'\to N'$ uniformly on common active intervals (using right derivatives at activation); the active derivatives are bounded above and bounded away from zero and uniformly Lipschitz. To see this directly, with $f_k=G_k'$ away from zero, the posting equation gives
$$
 E_k(v)^2 N_k'(v)=g E_k(\ell_k)G_k(\ell_k)+g\int_{\ell_k}^v E_k(s) f_k(s)\,ds .
$$
The integral equals $E_k(v)G_k(v)-E_k(\ell_k)G_k(\ell_k)-\int_{\ell_k}^v G_k^2$. This proves all the assertions by uniform convergence, uniform Lipschitz bounds and the positive lower bound on $E_k$ in the active domain. In what follows any active limiting derivative at a point just below $\ell$ is interpreted as its right-hand value at $\ell$, by continuous extension from the active side.

## 3. An exact integrated inequality without a quantitative stability assumption

Use $dN_k$ on $[0,T_k)$ padded at $T_k$ to total mass one. For $v\le T_k$ the filled loss under this law is at most $\lambda(m_k+E_k(v))$: equality holds from activation onwards and below it the inequality is $E_k(v)\le\lambda(m_k+E_k(v))$. At $v=H$ the pad trades efficiently; the resulting slack is exactly $(1-N_k(H))E_k(H)$ by (1). All buyer types are included, even an atom at $T_k$, whose shutdown at equality is counted.

For $s\in[0,R_0]$ set
$$
\begin{split}
 d(s)&=H-s,\quad b_k=Q_k([0,R_0]),\quad Y_k(s)=Q_k((s,R_0]),\\
 w_k(s)&=\int(v-s)^+\,dM_k(v),\qquad
 Z_{L,k}(s)=\int((v-s)^+)^2\,dQ_k(v),\\
 D_k(s)&=\lambda b_k+\int_{(s,R_0]}(g-N_k(v))\,dQ_k(v),\\
 J_k(s)&=(1+Y_k(s))N_k(s)+D_k(s)-w_k(s)N_k'(s).
\end{split}
$$
Off the active interval take $N_k'=0$. The first two lines and $D_k$ converge uniformly to their unsubscripted analogues, by uniform CDF convergence, continuity and the prefix bounds; the same holds for $J_k$ on the active side only. $D_k\ge0$ since it is $\lambda Q_k([0,s])+\int_{(s,R_0]}(1-N_k(v))\,dQ_k(v)$.

Let $t_{v,k}(c)$ be the cutoff for missing cost $c$ under the **original** $F_k$, in the sense of CANONICAL §1. Let $u_c$ be the atom mass there, and set
$$
 \mathcal R_k=\sum_{c>0} u_c\int_{v>c}(v-c)
             [N_k(c)-N_k(t_{v,k}(c))]\,dM_k(v)\ \ge0 .
$$
Endpoints of cutoffs do not matter under $dN_k$, and the pad never misses a traded rank while open for $H$. The atom at zero has zero difference. We claim
$$
 (\gamma_k-g) B_k\ \ge\ (1-N_k(H))E_k(H)
       +\int_0^{R_0}(G_k-F_k)(s)J_k(s)\,ds+\mathcal R_k .             \tag{2}
$$
Indeed, against $F_k,M_k$ the loss under any law is at least $(1-\gamma_k)B_k$. First replace the filled seller by $F_k$ while pretending all open types post. With $\phi=F_k-G_k$ and $U(v)=\int_0^v\phi$, the change in loss minus $\lambda$ times the change in first best is, for a low $v$,
$$
 (g-N_k(v))U(v)+\lambda U(H)+
 \int_{(0,v]}(v-c)N_k(c)\,d\phi(c).
$$
For $H$ it is just the Stieltjes integral with $v=H$: there is no shutdown loss and its benchmark is unchanged. Integrating over the buyer measure, Fubini and integration by parts in $\int w_k N_k\,d\phi$ give $\int\phi J_k$ with zero boundary terms ($N_k(0)=0$, $\phi(R_0)=0$). Replacing the fictitious posting actions by the actual least optimal bids subtracts exactly $\mathcal R_k$ from the loss. This proves (2) with the stated signs.

As $J_k$ is uniformly bounded, the gap area tends to zero and $\gamma_k\to g$, (2) implies $\mathcal R_k\to0$. This qualitative consequence will control the hole diameters before any asymptotic expansion.

## 4. Hole geometry and the one activation crossing

Suppress the index on $F_k,G_k,N_k$ only when decorated with a tilde below: $\widetilde F=F_k,\widetilde G=G_k,\widetilde N=N_k$. The unadorned $F,N$ still refer to the continuous limiting pair.

The holes $\{\widetilde F<\widetilde G\}$ are finitely many open intervals (possibly a first one including zero). On each $(l,r)$ the filled profit is constant and
$$
 \widetilde G'=\widetilde G/d .
$$
The right endpoint is a contact and the least optimal high bid throughout the open hole is $r$. This follows directly from the suffix maximum: a maximizer is a contact and there is none strictly between the reserve and $r$. On the complement, $\widetilde G'=0$ a.e. since it agrees there with the step function $\widetilde F$. Finite decomposition also follows directly by maximizing over the reserve itself and all later atoms. For a positive-length hole with a left contact the atoms attached to it are those in $(l,r]$, including the right endpoint and excluding the left, even for touching holes.

**All hole lengths tend uniformly to zero.** If not, pass to a subsequence of endpoints and take a fixed closed interval $[u,v]$ of positive length strictly inside the limiting hole, with $u>0$. The common lower bound $\widetilde G'\ge 1/(11H)$ there forces $F$ strictly increasing on that interval, so it lies in $[a,1]$. But every cost in $[u,v]$ has $t_{H,k}(c)\le l$, since the high trades through $r$ at every interior reserve in the hole. Thus $\widetilde N(c)-\widetilde N(t_{H,k}(c))$ is bounded below by a strictly positive constant on a smaller interior interval, whose original seller mass stays positive by weak convergence. This contradicts $\mathcal R_k\to0$ in (2). This proof does not require the individual holes to consist of a single atom.

All holes with $r\le\ell_k$ contribute nonnegatively to (2): there $J_k=D_k\ge0$. There is at most one hole $l<\ell_k<r$. We show that its possible negative contribution is absorbed by the slack in (2), **before** dropping that slack. For large $k$ such a hole has $l$ bounded away from zero, endpoints tending to $\ell$, and length $L=r-l=o(1)$. Its gap area is $O(L^2)$ as $\widetilde F\ge\widetilde G(l)$ there and $\widetilde G$ is uniformly Lipschitz. Thus its signed integral in (2) is bounded below by $-O(L^2)$.

Flatten the fill up to $r$: set $G^+(s)=\widetilde G(r)$ on $0\le s<r$ and retain $\widetilde G$ for $s\ge r$. This remains a posting CDF with nonincreasing high profit. Write $U(v)=\int_0^v(G^+-\widetilde G)$ and $u=U(H)$. Then $u\to0$ since $\widetilde G\to F$ uniformly and $F$ is constant through $\ell<a$. Also $u\ge l(\widetilde G(r)-\widetilde G(l))\ge c_0 L$ for some fixed $c_0>0$. The new activation is at or before $\ell_k$, by the gain in $E$ and reduction in mean. Denote its prefix by $N^+$; (1) applies with $E^+=E_k+U$, $m^+=m_k-u$ and $N^+(H)\le1$ by the same unrestricted guarantee. For $e=N^+-\widetilde N$ and $v\ge\ell_k$ subtraction gives
$$
 E^+(v)e(v)= (g-\widetilde N(v))U(v)+\lambda u
 -\int_{(0,r]}(v-c)^+\widetilde N(c)\,d\widetilde G(c)
 +\int_{(0,v]}(v-c)e(c)\,dG^+(c).
$$
The deleted integral is $O(L^2)$ uniformly since $\widetilde N=0$ through $\ell_k$, its active derivative is bounded, and $\widetilde G$ has bounded density. The other two forcing terms together are at least $\min\{\lambda,1-\widetilde N(v)\}u\ge0$. The integral operator divided by $E^+(v)$ has sup norm at most $1-1/11$, because the omitted zero atom has mass at least $1/11$ and $E^+(v)\le v$. Also $e\ge0$ before $\ell_k$ and $E^+(v)$ is bounded below for $v\ge\ell_k$. Taking the negative part gives $e\ge-O(L^2)$ everywhere. On any fixed nontrivial compact interval $I\subset(a,1)$ the first two forcing terms are at least $c_1u$ by the strict increase of the limiting prefix up to $N(H)=1$. Hence $e\ge c_2u-O(L^2)$ there. The $G^+$-mass of $I$ has a strictly positive limit, so evaluating at $H$ yields
$$
 1-\widetilde N(H)\ge e(H)\ge c_3u-O(L^2)\ge c_4 L
$$
for large $k$, with all $c_i>0$ independent of $k$. This dominates the possible $O(L^2)$ crossing debit. When an endpoint equals $\ell_k$, assign the hole to the inactive or active side as appropriate; no crossing debit is needed.

## 5. Local debit for arbitrary active holes

Take one hole $(l,r)$ with $l\ge\ell_k$, $L=r-l$. For each original atom $c_i\in(l,r]$ write $x_i=c_i-l$, $u_i$ for its mass, and set
$$
 \bar f=\frac{\widetilde G(r)-\widetilde G(l)}{L},\quad
 \delta_i=u_i/\bar f,\qquad
 V=\sum_i\delta_i x_i,\quad W=\sum_i\delta_i^2 .
$$
The atoms are ordered increasingly. Both endpoints are contacts and all $\bar f$ are uniformly bounded above and away from zero. In particular $\sum_i\delta_i=L$ and $W\le L^2$. With $d_l=H-l$ we have $\bar f=\widetilde G(l)/d_l+O(L)$; the same approximation holds for the fill density uniformly in the hole. All $O$ bounds in this section are uniform over holes, irrespective of the number, spacing and mass ratios of the atoms inside them. Uniform $o(1)$ terms tend to zero with $k$.

For each $i$, $\widetilde F(c_i)\le\widetilde G(c_i)$ implies
$$
 \sum_{j\le i}\delta_j\le (1+O(L))x_i.
$$
Consequently
$$
 \tfrac12(L^2+W)-O(L^3)\le V\le L^2,\qquad
 \int_l^r(\widetilde G-\widetilde F)
       =\bar f(V-L^2/2)+O(L^3).                                     \tag{3}
$$
For the first inequality multiply by $\delta_i$ and sum, using $\sum_i\delta_i\sum_{j\le i}\delta_j=(L^2+W)/2$. The integral identity follows by integrating the linear first-order approximation to $\widetilde G$ and the exact original steps. Uniform convergence of $J_k$ on the active side to continuous limiting data implies that its weighted gap integral on the hole is
$$
 \bar f J_k(l)(V-L^2/2)+o(1)L^2 .
$$
Here and below take the active right derivative at activation and evaluate $Y_k,D_k$ with the displayed open-left interval convention. Even atoms in the low buyer measure cause no uniformity problem, because its CDF converges uniformly to a continuous one.

The high part of $\mathcal R_k$ for these atoms is at least
$$
 \bar f\,d_l N_k'(l)V-O(L^3)                                         \tag{4}
$$
since $t_{H,k}(c_i)\le l$, and $N_k'$ is uniformly Lipschitz on the active side.

For a low $v>c_i$ the following missed-cutoff bound requires **no** adjacent-bid hypothesis:
$$
 c_i-t_{v,k}(c_i)\ \ge\
 \min\!\left\{x_i,\frac{(v-c_i)u_i}{\widetilde F(c_i-)}\right\}.        \tag{5}
$$
Indeed any price $p<c_i$ that can weakly beat buying at $c_i$ has
$(v-p)\widetilde F(c_i-)\ge(v-c_i)\widetilde F(c_i)$. If the cutoff is at or below $l$ use the first alternative. The denominator is at least $\widetilde G(l)>0$. Since $\widetilde F(c_i-)=\widetilde G(l)+O(L)$, $x_i\ge(1-O(L))\delta_i$ and $(v-c_i)/d_l\le1$, the right side is at least $(1-O(L))(v-c_i)\delta_i/d_l$. Only the last part of the cutoff interval, contained in $[l,c_i]$, is used. The derivative there is at least $N_k'(l)-O(L)$. Multiplying by $u_i(v-c_i)$, integrating and summing gives a low contribution at least
$$
 \bar f\,N_k'(l)\frac{Z_{L,k}(l)}{d_l}W-O(L^3),                       \tag{6}
$$
as the squared positive parts are uniformly Lipschitz in the cost and the low mass is bounded.

Combining (3)–(6), the signed term plus cutoff term on the hole is bounded below by
$$
 \bar f\left[J_k(l)(V-L^2/2)+d_l N_k'(l)V
         +N_k'(l)\frac{Z_{L,k}(l)}{d_l} W\right]-o(1)L^2.             \tag{7}
$$

## 6. The coercive surplus and summation

On the limiting active range $\ell\le s\le R_0$, we have
$$
 w(s)/(H-s)\le1/p<2,\qquad p=(H-1)/(H-a)>\tfrac12 .
$$
For $s\ge1$ this is immediate. For $s<1$ insert $w(t)=(H-t)\psi(t)$ into the low-buyer identity of POSTING §2. With $\psi(s)=w(s)/(H-s)$ and $(H-t)f(t)=F(t)$ on $[a,1]$, this gives
$$
 \psi(s)=1+\int_{\max(a,s)}^1
             \frac{t-s}{H-s}\,\frac{F(t)}{E(t)}\psi(t)\,dt
 \le1+\int_{\max(a,s)}^1\frac{F(t)}{Hp}\psi(t)\,dt .
$$
We used $E(t)\ge pt$ and $(t-s)/(H-s)\le t/H$. Backward Grönwall bounds $\psi$ by
$\exp(\int_a^1 F/(Hp))=\exp((H-a)\log(1/p)/H)\le1/p$. The strict bound $p>1/2$ follows already from $H>2$ in FAMILY.

Thus the active quantities $d_l N_k'(l)$ and
$$
 J_k(l)+2d_l N_k'(l)=(1+Y_k(l))N_k(l)+D_k(l)
                           +(2d_l-w_k(l))N_k'(l)
$$
are uniformly bounded below by positive constants for large $k$, using uniform convergence and the active derivatives. Put
$$
 C_k(l)=J_k(l)/2+d_lN_k'(l)+N_k'(l) Z_{L,k}(l)/d_l .
$$
In (7) the bracket minus $C_k(l)W$ is
$$
 J_k(l)(V-(L^2+W)/2)+d_lN_k'(l)(V-W).
$$
It is affine in $V$. At $(L^2+W)/2$ it equals $d_l N_k'(l)(L^2-W)/2$ and at $L^2$ it equals $(J_k(l)/2+d_l N_k'(l))(L^2-W)$. By (3) this proves the lower bound
$$
 \bar f C_k(l) W+c_5(L^2-W)-o(1)L^2
$$
for the original hole contribution, with $c_5>0$ uniform. In particular $\bar f C_k(l)$ itself is uniformly positive. Absorbing the entire small error using this positivity on $W$ and the surplus on $L^2-W$ gives at least $(1-o(1))\bar f C_k(l)W$ uniformly, and a positive constant times $L^2$. This absorption is why a bound on the number of original atoms per hole is unnecessary.

From (2), §4 and the last estimate, discarding nonnegative terms,
$$
 (\gamma_k-g) B_k
   \ge (1-o(1))\sum_{\text{active holes}}\bar f C_k(l)
                          \sum_{c_i\in(l,r]}\delta_i^2.              \tag{8}
$$
There are at most $k$ atoms in this sum, since the half-open cells are disjoint. Cauchy–Schwarz and $\sum_i\delta_i=L$ give
$$
 k(\gamma_k-g) B_k
 \ge(1-o(1))\left(\sum_{\text{active holes}}
                        L\sqrt{\bar f C_k(l)}\right)^2.
$$
To identify the limit define on the active range
$$
 C(s)=J(s)/2+d(s)N'(s)+N'(s)Z_L(s)/d(s),\qquad
 q(s)=\sqrt{(F(s)/d(s))\,C(s)} .
$$
Extend $q$ constantly below $\ell$ for the integral argument. It is positive and continuous through $a,1$ and on the active range. By uniform convergence and vanishing hole diameters, the sum inside the square differs by $o(1)$ from $\int_{\mathcal H_k}q(s)\,ds$, where $\mathcal H_k$ is the union of active holes. On all holes the fill density is $G_k/d$ a.e., and on the rest of $(0,R_0)$ it is zero a.e. The crossing hole has vanishing length. Hence
$$
 \int_{\mathcal H_k}q(s)\,ds
 = \int_{[\ell_k,R_0]} q(s)d(s)G_k(s)^{-1}\,dG_k(s)+o(1)
 \longrightarrow
 \int_a^1 q(s)\,ds .
$$
Indeed the integrands converge uniformly, the laws converge weakly, neither limiting endpoint is an atom and the limiting density on $(a,1)$ is $F/d$. Finally $Z_2(s)=d(s)^2+Z_L(s)$ and $A(s)=2f(s)C(s)$ in ER-MESH. This yields
$$
 \liminf_{k\to\infty} k(\gamma_k-g)\ge
 \frac{1}{2B}\left(\int_a^1\sqrt{A(s)}\,ds\right)^2 .
$$
Together with the staircase upper bound this proves the formula. ∎

The argument uses neither a prescribed convergence rate of the extremizing marginals nor a quantization rule for the optimal finite seller. The actual inverse cutoffs and the strict surplus for nonadjacent jumps both matter; keeping only the high-type correction would omit $Z_L$.
