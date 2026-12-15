# Local equal revenue at the upper endpoint of a worst seller

## Scope

Work in the independent nonnegative finite-mean true-welfare model, with acceptance at equality and adverse (least-acceptance) buyer ties, including opt-out at zero profit. Write $\gamma=\Gamma$ for the unrestricted worst best-reserve guarantee and $\lambda=1-\gamma$ for the corresponding loss. Use the [canonical theorem](CANONICAL.md), [density](DENSITY.md), [support](SUPPORT.md), [exact tree](TREE.md), and [terminal posting result](TERMINAL.md). The only numerical input is $\lambda\ge 0.19$, for example by Bellam [Theorem 5](https://arxiv.org/html/2612.03036v2#S5), which gives $\Gamma\le0.8016$.

**Theorem.** For any compact globally minimizing pair with a single separated high value as in the support theorem, let $T>0$ be the largest seller cost and $H>T$ the high value. There is $s_0<T$ such that
$$
 (H-r)F(r)=H-T\qquad(s_0\le r\le T).
$$
In particular, on a terminal interval the high type is indifferent between all feasible prices up to $T$, not merely posting the reserve. This does not identify the full extremizer, extend the equality through interior gaps, or change the numerical guarantee.

Scale $T=1$. Write $m=\mathbb E C$, $E(v)=\mathbb E(v-C)^+$, $W(v)=m+E(v)$, $N$ for the canonical prefix at loss $\lambda$, $n=N(1)<1$, and $E(\ell)=\lambda m/\gamma$. In particular $0<m<1$. The seller $F$ and high value $H$ throughout this note are fixed from the original pair. The padded canonical minimax law has positive mass $1-n$ at 1. The original worst buyer makes that law tight in expectation, hence tight on its positive high atom. In particular the binding high type satisfies $S_N(H)=\lambda H$. Thus the alternative low buyer from the exact tree is available **at this same $F,H$**, without moving any seller or high atom. This is the substitution used to establish terminal posting. The terminal theorem gives $a_*<1$ so that $P(r)=(H-r)F(r)$ is nonincreasing and positive on $[a_*,1]$ after increasing $a_*$ if needed. Here $F$ is Lipschitz: for $a_*\le r<t\le1$, $0\le F(t)-F(r)\le F(r)(t-r)/(H-t)$. We have $\ell<1$ because $S_N(H)>0$ requires $N(1)>0$. By increasing $a_*<1$ we henceforth take $a_*>\ell$.

## 1. A reserve density bound using actual trade gains

For a.e. $u\in(\ell,1)$,
$$
       0\le N'(u)\le \frac{m}{uE(u)}. \tag{1}
$$
To see this, put $Y_R(u)$ equal to the adverse optimal acceptance. On $R<u<v$, acceptance is nondecreasing in buyer value by the affine optimality inequalities. New gains therefore exceed old gains by at least $(v-u)Y_R(u)$: old trades remain and all extra trades have nonnegative gains. For newly open $u\le R<v$, all costs below $u$ trade whenever gains are positive. Thus
$$
 S_N(v)-S_N(u)
 \le N(v)[E(v)-E(u)]-(v-u)\int_{R<u}Y_R(u)\,dN(R).
$$
At an active record $u$, $N(u)=\Psi(u)=\gamma-\lambda m/E(u)+S_N(u)/E(u)$. If $N(v)>N(u)$, apply the last inequality with $v$ replaced by a maximizing $w\in(u,v]$ and use
$$
 E(w)(N(v)-N(u))
   \le [N(w)+\gamma-N(u)](E(w)-E(u))
       -(w-u)\int_{R<u}Y_R(u)\,dN(R).
$$
At any differentiability point where $N'(u)>0$, $u$ is active (an inactive point has a constant right neighborhood by upper semicontinuity). Divide the inequality by $w-u$, use $0<w-u\le v-u$, and take $v\downarrow u$ to obtain
$$
 E(u)N'(u)\le\gamma F(u)-\int_{R<u}Y_R(u)\,dN(R).
$$
The right derivative of $E$ is $F$. Moreover
$$
 u\int_{R<u}Y_R(u)dN(R)\ge E(u)N(u)-S_N(u)=\gamma E(u)-\lambda m,
$$
since the left side bounds achieved gains and the last equality is activation. So $uE(u)N'(u)\le\gamma(uF(u)-E(u))+\lambda m\le m$, proving (1); at points of zero derivative it holds trivially. This uses no differentiability of maximizing bids.

## 2. Frozen tree and a one-sided seller variation

Use the exact tree for high root $H$ of unnormalized mass one. Write $M$ for the sum of its active low-state budget measures and $K$ for the transition kernel as in [TREE](TREE.md); $M=M_0+MK$, with $M_0$ the first-generation budget. The earliest recorded maximizer at state $x$ is $u(x)\le x$, and $N(x)=N(u(x))$. Denote the inserted **buyer** measure by $Q=u_\#(M(dx)/E(u(x)))$ on $[0,1]$ and its total mass by $q_0$. Both $M$ and $Q$ are finite by the geometric budget bound. The buyer with one high unit and low measure $Q$ is worst. The canonical reserve distribution up to 1 padded with an atom of mass $1-n>0$ at 1 is pointwise feasible for all these types. Averaging against this worst buyer shows aggregate loss at reserve 1 equals $\lambda$ times its benchmark. There the high trades efficiently and the low types shut down, giving
$$
 \int[\gamma E(v)-\lambda m]\,dQ(v)=\lambda H,\qquad
 q_0\ge\frac{\lambda H}{\gamma-m},\qquad \gamma-m>0. \tag{2}
$$
At every $R<1$ with $dN$-mass, $R\ge\ell$ and the high can bid 1. Its actual achieved gains are at least $H-1+E(R)$ (profit plus the seller-side surplus up to the actual bid). Therefore
$$
 \lambda H=S_N(H)\le n(1-m-E(\ell))=n\frac{\gamma-m}{\gamma}.
$$
Together with (2) this yields
$$
     n+\lambda q_0\ge\frac{\lambda H}{\gamma-m},\qquad
     H\le\frac{\gamma-m}{\gamma\lambda}. \tag{3}
$$

Fix $a\in[a_*,1)$ and let $\widehat F$ be a CDF agreeing with $F$ off $(a,1)$ and with $(H-r)\widehat F(r)$ nonincreasing on $[a,1]$. Put $\phi=\widehat F-F$ and $F_\epsilon=F+\epsilon\phi$ for $0<\epsilon<1$. The function $\phi$ is Lipschitz, with $\phi(a)=\phi(1)=0$. Let $A(v)=\int_0^v\phi(s)\,ds$, $D=A(1)$, extending $\phi$ by zero. Then $m_\epsilon=m-\epsilon D$ and $E_\epsilon(v)=E(v)+\epsilon A(v)$.

For every $v\le1$ and also $v=H$, the least optimal price, when there is positive profit, is unchanged by this perturbation. Indeed, for $v<H$ on the modified interval the positive-profit expression $(v-p)F_\epsilon(p)$ is a positive nonincreasing $(H-p)F_\epsilon(p)$ times a strictly decreasing factor $(v-p)/(H-p)$; for $v=H$ the expression itself is nonincreasing. Thus at $R\in[a,1]$ with $R<v$ these types bid $R$; for $R<a$ any feasible high-tail bid can be matched or beaten at $a$ whenever it has positive profit, and earlier prices did not change. At $R\ge1$ no changed price is feasible. The same statements hold for the old law; opt-out cases are unchanged. Hence the missed-cost cutoffs $T_v(c)$ agree whenever used below (the changed region has strictly positive CDF and all active levels have positive gains), and $T_v(c)=c$ for $a<c<v$ with $c\le1$.

Let $N_\epsilon$ denote the new canonical prefix at the **same** target $\lambda$. It passes for every seller at the global target, so $0\le N_\epsilon\le1$ and $S_{N_\epsilon,F_\epsilon}(H)\le\lambda H$. Indeed, the raw expression at \(H\) gives \(N_\epsilon(H)\ge 1+(S_{N_\epsilon,F_\epsilon}(H)-\lambda H)/E_\epsilon(H)\); a positive excess would fail the exact canonical test. Moreover $N_\epsilon\to N$ uniformly on $[0,1]$: choose $\ell_0<\ell$ with $E(\ell_0)=\lambda m/(2\gamma)>0$. For sufficiently small $\epsilon$ all prefixes vanish through $\ell_0$, and the canonical map with raw supremum starting at $\ell_0$ is unchanged on this cone (a raw value below the true cutoff is nonpositive when evaluated at the actual fixed point). These maps have common contraction bound at most $1-E(\ell_0)/2<1$ because $E_\epsilon(1)\le1$, $E_\epsilon(\ell_0)=E(\ell_0)$, and no active differences enter below $\ell_0$. Applied to the old $N$, their outputs converge uniformly (including the test values $u\in[\ell_0,a]$ whose bid kernels are entirely unchanged), since denominators on $[\ell_0,1]$ are bounded below, cutoffs agree, and the CDF perturbation has total variation $O(\epsilon)$ as a signed measure. The contraction estimate gives the claimed convergence.

For any continuous candidate $J$ the change in shade at a fixed $J$, divided by $\epsilon$, equals
$$
 B_J(v)=\int_{(a,\min(v,1)]}(v-c)J(c)\,d\phi(c)
$$
(with zero for $v\le a$). Write $\delta N=N_\epsilon-N$. At an active old state $x$ with $u=u(x)$, the new raw test at the same $u$ gives exactly
$$
 \delta N(x)\ge (K\delta N)(x)
  +\frac{\epsilon}{E(u)}
   \big[\lambda D+(\gamma-N_\epsilon(x))A(u)+B_{N_\epsilon}(u)\big]. \tag{4}
$$
Indeed, subtract old raw equality after multiplying the new inequality by $E_\epsilon(u)$; the unchanged-law shade difference is linear in $\delta N$, and at every discarded inactive child $\delta N\ge0$. The same high-root subtraction gives
$$
 0\ge S_{N_\epsilon,F_\epsilon}(H)-S_{N,F}(H)
 \ge \int\delta N\,dM_0+\epsilon B_{N_\epsilon}(H).
$$
Integrate (4) against $M$ and use $M-MK=M_0$. Divide by $\epsilon$ and pass to the limit using uniform convergence, bounded variation of $\phi$, finite budgets and the uniform positive lower bound on active $E(u)$. This gives the rigorous one-sided inequality
$$
 0\ge B_N(H)+\int[\lambda D+(\gamma-N(v))A(v)+B_N(v)]\,dQ(v). \tag{5}
$$
This freezes the old active tree as a comparator, not as an assumption that records or optimal buyers vary smoothly.

Integrating $B_N$ by parts and using Fubini, (5) is
$$
 0\ge\int_a^1\phi(s)J(s)\,ds,\qquad
 J(s)=N(s)+\lambda q_0+
 \int_{(s,1]}[\gamma-N(v)+N(s)]\,dQ(v)
 -N'(s)\Big(H-s+\int_{(s,1]}(v-s)\,dQ(v)\Big).
 \tag{6}
$$
All terms are integrable since $N$ is Lipschitz on this prefix. No seller density outside the terminal interval is needed.

## 3. Strict positivity enforces the equal-revenue tail

For $s$ sufficiently near 1 the integrand $\gamma-N(v)+N(s)$ is positive for every $v\in(s,1]$, by continuity of $N$. Also $\int_{(s,1]}(v-s)\,dQ(v)\le (1-s)q_0$. Thus (1) gives
$$
 \operatorname*{ess\,liminf}_{s\uparrow 1}J(s)
 \ge n+\lambda q_0-\frac{m(H-1)}{1-m}.
$$
This is strictly positive. Indeed (3) implies
$$
 \frac{(1-m)(\gamma-m)}{H}
 \left[n+\lambda q_0-\frac{m(H-1)}{1-m}\right]
 \ge \lambda(1-m)-m(\gamma^2-m)
 =m^2-(\gamma^2+\lambda)m+\lambda>0.
$$
For the last step, $\gamma^2+\lambda=1-\lambda+\lambda^2$; for $0.19\le\lambda\le1/4$ its square is at most $0.8461^2<4(0.19)$, and for $1/4<\lambda<1$ its square is at most 1 and strictly below $4\lambda$.

Now choose $a<1$ in that terminal positive region. If $P(a)>H-1$, take
$$
 \widehat F(r)=\min(1,P(a)/(H-r))\quad (a\le r\le1),
$$
unchanged elsewhere. The endpoints match, the profile is nondecreasing, and the new high profit is $\min(H-r,P(a))$, nonincreasing as required. Moreover $\phi\ge0$ everywhere and is strictly positive on an interval just below 1 because $F(r)<1$ for every $r<1$. Equation (6) is then violated. Consequently $P(a)=H-1$ for every $a$ sufficiently close to 1. Undoing the scaling proves the theorem. ∎
