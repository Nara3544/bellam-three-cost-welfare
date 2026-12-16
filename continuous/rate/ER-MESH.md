# A leading finite-seller coefficient for equal-revenue staircases

**Scope.** This is a follow-up to the unrestricted proof, not an additional premise of it. It determines the exact first-order error in a restricted discretization class, and therefore a one-sided bound for the unrestricted finite-support problem. It does **not** identify the leading error for arbitrary finite sellers. Use independent nonnegative finite-mean laws, true welfare, adverse buyer ties, opt-out at zero profit, and seller acceptance at equality. The dependencies are the canonical prefix criterion, compactness of normalized minimizing sequences, the unrestricted classification and uniqueness, and the parameter enclosure in FAMILY. No additional finite verification or numerical assumption is used.

For a seller $F$, write $\gamma(F)$ for the infimum over all independent buyers of the optimized welfare ratio, with deterministic reserve chosen for the pair. Write $\gamma_k$ for its infimum over at most $k$ seller costs. Denote by $\gamma_k^{\rm ER}$ that same infimum restricted to **equal-revenue staircases**, defined as follows. Choose $0<a<T<H$ and nodes
$$
 a=c_0<c_1<\dots<c_n=T.
$$
Start with the continuous family CDF
$$
 F(s)=\frac{H-T}{H-\max(a,s)}\quad(0\le s\le T),
$$
and put its mass in $(c_{i-1},c_i]$ at $c_i$, retaining the mass $p=F(0)$ at zero. Write $F_n$ for this staircase: its $n+1$ possible costs are $0,c_1,\dots,c_n$, and $a$ is **not** another atom. Here $n+1\le k$ and both the parameters and the partition are free. This is a restriction on sellers only; the worst buyer for the staircase need not be the sampled continuous-family buyer.

**Theorem.** With the coefficient defined below at the uniquely minimizing continuous parameters,
$$
 \lim_{k\to\infty} k(\gamma_k^{\rm ER}-\Gamma)=C_{\rm ER},\qquad
 \limsup_{k\to\infty} k(\gamma_k-\Gamma)\le C_{\rm ER}.
$$
The result for the staircase subclass includes meshes of arbitrary aspect ratio. In particular it is not just a heuristic spacing rule.

## 1. The coefficient

Normalize $T=1$, leaving $H,a$ variable near the two-parameter minimum in FAMILY. Work with unnormalized buying measure $M=\delta_H+Q$, where $Q$ is the continuous flat-loss lower buyer for the continuous seller $F$ (not $F_n$). Set
$$
 \begin{split}
 E(v)&=\int_0^v F(s)\,ds,\quad m=T-E(T),\quad f(s)=F'(s)\quad(a<s<T),\\
 b&=Q([a,T]),\qquad B=\int (m+E(v))\,dM(v),\\
 w(s)&=\int(v-s)^+\,dM(v),\quad Z_2(s)=\int((v-s)^+)^2\,dM(v).
 \end{split}
$$
Use the one-sided continuous extension of $f$ to both endpoints. Thus $Q$ has density $wf/E$ on $(a,T)$ and no atoms. Let $g=\rho(H,a)$ be the continuous flat-loss family's ratio, $\lambda=1-g$, and $N$ its active posting prefix defined in §2. For $a\le s\le T$ put
$$
 \begin{split}
 D(s)&=\lambda b+\int_{(s,T]}(g-N(v))\,dQ(v),\\
 J(s)&=(1+Q((s,T]))N(s)+D(s)-w(s)N'(s),\\
 A(s)&=f(s)\left[J(s)+\frac{2N'(s)Z_2(s)}{H-s}\right].
 \end{split}
 \tag{1}
$$
In these units the coefficient is
$$
 C_{\rm ER}=\frac1{2B}\left(\int_a^T\sqrt{A(s)}\,ds\right)^2
 \tag{2}
$$
at the minimizing pair $H,a$. The derivative term with $Z_2$ is essential: it comes from the exact missed-price cutoffs for **all** types up through $H$. Merely expanding a forced-posting discretization would omit that term.

Write $\Delta_i=c_i-c_{i-1}$, $h=\max_i\Delta_i$, $\eta=\sum_i\Delta_i^2$. We will show, uniformly in a fixed sufficiently small neighborhood of the minimizing parameters as $h\to0$,
$$
 \gamma(F_n)=g+\frac1{2B}\sum_i A(c_i)\Delta_i^2+O(h\eta).
 \tag{3}
$$

## 2. Continuous and discrete active prefixes, including the high test

For trial target $q$ near $\Gamma$ write $N_q$ for the solution on $[a,H]$ of
$$
 E(v)N_q(v)=qE(v)-(1-q)m+
  \int_a^T(v-s)^+ N_q(s) f(s)\,ds .
 \tag{4}
$$
The kernel, after division by $E(v)$, has sup norm at most $1-p<1$ since the unshaded zero atom contributes $pv$ and $E(v)\le v$. Thus this is a contraction, with the solution affine in $q$. On $0<v<a$ take the nonnegative part of $q-(1-q)m/(pv)$, and set the prefix to zero at zero. At the minimizing parameters $N_\Gamma(a)>0$ and $N_\Gamma(a)<1-\Gamma$: the first is the strict activation of POSTING, and the second follows e.g. from $p\in(.56,.57)$, $a<.14$, $\Gamma<.802$ and $m>1/4$. Indeed $m=1-pa-(H-1)\log(1/p)>1-.57\cdot.14-1.12\cdot.59>1/4$ by FAMILY, since the cubic Taylor lower sum for $\exp(.59)$ exceeds $25/14$. Both strict inequalities persist near those parameters and target. On $[a,H]$, $N_q'$ is continuous and Lipschitz and is bounded below by a uniform positive constant: differentiate (4) to obtain $(E^2 N_q')'=q E f$ with $f=0$ above $T$ and $N_q'(a)=(1-q)m/(pa^2)>0$.

The continuous identity
$$
 N_q(H)=1+(q-g) B/E(H)
 \tag{5}
$$
follows by integrating the raw loss equalities against $M$. Namely use the derivative of $N_q$ below $H$ and a possibly signed pad $1-N_q(H)$ at $H$. All values in $M$ have expected loss $(1-q)(m+E(v))$ by (4); the low values and the high post every open reserve. The aggregate loss for every deterministic reserve $R<H$ is $(1-g)B$ by flat loss; at $H$ the high also shuts down so it increases by $E(H)$. Comparing gives (5). In particular $N=N_g$ has $N(H)=1$, $0<N(s)<1$ on $[a,T]$.

For the discretization let $m_n=\mathbf E C_n$, $E_n(v)=\mathbf E(v-C_n)^+$ and $u_i=F(c_i)-F(c_{i-1})$. For $c_i<v\le H$ the missed-cost cutoff of atom $c_i$ is exactly
$$
 t_i(v)=c_i-\frac{\Delta_i(v-c_i)}{H-c_i}\ \in[c_{i-1},c_i).
 \tag{6}
$$
Indeed the high-parameter envelope $(H-c_i)F(c_i)$ is constant at positive nodes; so for $v\le H$ the best offer at or above $c_i$ is $c_i$ itself. On $[c_{i-1},c_i)$ the profit at the reserve crosses that offer when $(v-R)F(c_{i-1})=(v-c_i)F(c_i)$, giving (6). The earlier node $c_{i-1}$ weakly beats $c_i$ at all such $v$, also when $i=1$ and $c_0=a$ is simply a feasible offer. Thus earlier reserves miss $c_i$ too. At the cutoff itself the adverse tie misses the atom; only continuous prefix integrals are used here, so its endpoint is harmless. If $v=c_i$ its weight is zero and there is no derivative requirement at that value. At $v=H$ all $t_i(H)=c_{i-1}$, including the first.

Accordingly on $[a,H]$ consider the continuous raw solution
$$
 E_n(v)N_{n,q}(v)=q E_n(v)-(1-q)m_n+
       \sum_{c_i<v}u_i(v-c_i)N_{n,q}(t_i(v)).
 \tag{7}
$$
The contraction bound is again $1-p$. The term for a new node vanishes at its entry, so the solution is continuous. Extend it below $a$ by the same clipped formula as before with $m_n$ in place of $m$.

We record the uniform estimates
$$
 \|N_{n,q}-N_q\|_\infty=O(\eta),\qquad
 \|N_{n,q}'-N_q'\|_{L^\infty([a,H])}=O(h).
 \tag{8}
$$
For the first, $0\le m_n-m\le\sum_i u_i\Delta_i=O(\eta)$ and $0\le E-E_n\le m_n-m$. In (7) evaluated at $N_q$, compare each cell to its integral in (4) by the uniform Lipschitz bound on $N_q$ and on the positive-part weights, noting that both $s$ and $t_i(v)$ lie in the same cell when $c_i<v$. Each error is $O(u_i\Delta_i)$, including a cell cut by $v$. Divide by $E_n\ge pa$ and use contraction. For the second, first the fixed point is uniformly Lipschitz: in the Picard iteration starting from zero the sup norms stay bounded, and the next Lipschitz constant is at most a uniform constant plus $h/(H-T)$ times the old one. This follows by differentiating inside each node interval using $|t_i'|\le h/(H-T)$ and the normalized kernel mass at most one. The iterates are continuous across the finitely many nodes, and composition preserves the a.e. derivative formula since the active affine maps have nonzero slope. Passing to uniform limits suffices for Lipschitz regularity. Differentiating (7) away from nodes now gives
$$
 E_n N_{n,q}'=(q-N_{n,q})F_n+
 \sum_{c_i<v}u_i\left[N_{n,q}(t_i)-(v-c_i)\frac{\Delta_i}{H-c_i}N_{n,q}'(t_i)\right].
$$
The terms containing $N_{n,q}'$ on the right are $O(h)$. The others differ by $O(h)$ from the corresponding differentiated (4), by the first estimate, $\|F_n-F\|_\infty=O(h)$ and a possible incomplete cell of mass $O(h)$. This proves (8).

Thus for fine meshes the solution is strictly increasing above activation, and agrees with the canonical prefix through $H$ by the actual cutoff formula and the running maximum. Since (7) is affine in $q$, (5) and (8) imply that $N_{n,q}(H)=1$ has one root $q_n$ in that neighborhood and its slope in $q$ is $B/E(H)+O(\eta)$ (apply (8) at two distinct fixed target values). At this root, the probability $dN_{n,q_n}$ below $H$ meets every type up through $H$. For $v>H$ all reserves in $[a,H)$ trade every seller rank: the node profits are then strictly increasing through $T$, and $(v-a)p<v-T$. The only possible missing ranks come from $R<a$, so the expected loss fraction is at most $N_{n,q_n}(a)<1-q_n$, by the strict margin above. Conversely a slightly larger $q$ fails the canonical test at $H$ and hence is impossible even with a buyer-dependent deterministic reserve by CANONICAL. Consequently
$$
 \gamma(F_n)=q_n .
 \tag{9}
$$
This step is why a finite set of high-type test points or an assumption of raw monotonicity is unnecessary.

## 3. First variation by inverse low-buyer weights

Define the residual of the continuous prefix $N=N_g$ in the discrete equation, in unnormalized units, by
$$
 U(v)=g E_n(v)-\lambda m_n+
       \sum_{c_i<v} u_i(v-c_i)N(t_i(v))-E_n(v)N(v),
           \qquad a\le v\le H .
$$
For $e=N_{n,g}-N$, equation (7) yields
$$
 E_n(v)e(v)-\sum_{c_i<v}u_i(v-c_i)e(t_i(v))=U(v).
$$
By (8), $\|e\|_\infty=O(\eta)$, $\|e'\|_\infty=O(h)$. Thus replacing the left side by $E(v)e(v)-\int_a^T(v-s)^+e(s)f(s)\,ds$ introduces $O(h\eta)$ uniformly: indeed the same cell calculation as in (8) costs $O((\|e\|_\infty+\|e'\|_\infty)\eta)$, and $\eta\le(T-a)h$. Integrate against $M$ and use $E\,dQ=w\,dF$ on $(a,T)$ to cancel the entire low part of the continuous left side. This gives
$$
 E(H)e(H)=\int U\,dM+O(h\eta),\qquad
 q_n-g=-\frac1B\int U\,dM+O(h\eta)
 \tag{10}
$$
by the affine-root estimate.

For this residual split (6) off from posting. First evaluate all the discrete prefixes at $c_i$ rather than at $t_i(v)$, and let $\phi=F_n-F$. Subtracting equation (4) and integrating against $M$, the result is exactly
$$
 \int_a^T \phi(s)\left[\lambda(1+b)+
       \int_{(s,H]}(g-N(v))\,dM(v)\right]ds+
                  \int_{(a,T]} w(s)N(s)\,d\phi(s)
        =\int_a^T\phi(s)J(s)\,ds .
$$
Here $m_n-m=-\int\phi$, the high term $g-N(H)=-\lambda$ cancels $\lambda$, and Stieltjes integration by parts uses $\phi(a)=\phi(T)=0$ and $w'=-(1+Q((s,T]))$ on $[a,T]$. The possible discrete atom at $T$ is included in the Stieltjes integral. Since $J,f$ are uniformly Lipschitz,
$$
 \int_a^T\phi J=-\tfrac12\sum_i f(c_i)J(c_i)\Delta_i^2+O(h\eta)
$$
by integrating $\phi(s)=F(c_{i-1})-F(s)$ on each cell. The omitted cutoff term is
$$
 \begin{split}
 &\sum_i u_i\int_{(c_i,H]}(v-c_i)[N(t_i(v))-N(c_i)]\,dM(v)\\
 &\qquad=-\sum_i f(c_i)\frac{N'(c_i)Z_2(c_i)}{H-c_i}\Delta_i^2+O(h\eta).
 \end{split}
$$
This uses (6), $u_i=f(c_i)\Delta_i+O(\Delta_i^2)$ and the Lipschitz derivative of $N$ up to the two endpoints. The high atom contributes $(H-c_i)^2$ inside $Z_2$. Formula (3) follows.

## 4. Strict positivity and optimal node spacing

For $s\in[a,T]$ set $Y=Q((s,T])$, $d=H-s$ and $z=(v-s)/d$ for $v>s$. Then
$$
 2Z_2/d-w=d\left(1+\int_{v>s}(2z^2-z)\,dQ(v)\right)\ge d(1-Y/8).
$$
In particular $b<8$ suffices for strict positivity of this term. To see this uniformly, in the coordinates $b_0=a/(H-a)$, $h_0=b_0+\log(1/p)$ of FAMILY the low mass satisfies
$$
 1+b=W(b_0,h_0)\le1+(1+h_0)\log(h_0/b_0).
$$
Here $b_0>.06$, $h_0<.7$ by the same coarse parameter bounds as in §2, so $h_0/b_0<12$ and $\log(h_0/b_0)<3$. Therefore $b<5.1$. Furthermore $D(s)=\lambda Q([a,s])+\int_{(s,T]}(1-N(v))\,dQ(v)\ge0$. Formula (1) now shows
$$
 A(s)=f(s)\left[(1+Y)N(s)+D(s)+N'(s)(2Z_2/d-w)\right]>0
$$
uniformly. All coefficient bounds used above are uniform: for $F$ and $N$ this follows directly from the formulas and (4), and for $Q,w$ from the bounded-coefficient system $w''=wf/E$ with terminal data $w(T)=H-T,\ w'(T)=-1$. The coefficients and integrals vary continuously with parameters (rescale the interval to $[0,1]$ and apply continuous dependence or the integral equations).

For fixed parameters, Cauchy–Schwarz gives
$$
 \sum_i A(c_i)\Delta_i^2\ge
 \frac1n\left(\sum_i\sqrt{A(c_i)}\Delta_i\right)^2
 =\frac1n\left(\int_a^T\sqrt{A(s)}\,ds+O(\eta)\right)^2.
$$
At the minimizing parameters, choose nodes giving equal mass to each interval under $\sqrt{A(s)}\,ds$. Then $h=O(1/n)$ since $A$ is bounded below, and $\sqrt{A(c_i)}\Delta_i=n^{-1}\int_a^T\sqrt A+O(n^{-2})$. Equation (3) therefore gives $\Gamma+C_{\rm ER}/n+O(n^{-2})$, proving the limsup by $n=k-1$.

## 5. No better asymptotic coefficient within this staircase class

It suffices to consider a sequence of such sellers with $\gamma(F_n)-\Gamma=O(1/k)$, $n+1\le k$. Choose buyers within $o(1/k)$ of each seller's infimum (no buyer support restriction is needed). Normalize by the sum of the two means. By ATTAINMENT and uniqueness of the normalized adverse minimizer, every subsequence has a further subsequence with these sellers converging weakly to the classified continuous seller $F_*$, whose parameters are now denoted by $a_*,T_*,H_*$. We show that the staircase's defining parameters in the **same normalization** converge to these parameters. Until this is established we do not assume that the highest finite cost converges to the highest limiting cost.

Choose two distinct $s_1,s_2\in(a_*,T_*)$. For $j=1,2$, there are positive nodes $v_{j,n}\to s_j$ by strictly positive limiting density in every neighborhood of $s_j$. Their CDF heights $F_n(v_{j,n})$ tend to $F_*(s_j)$ by continuity and weak convergence. Since $(H_n-v_{j,n})F_n(v_{j,n})=H_n-T_n$, the two distinct limiting heights determine the two parameters by linear equations, giving $H_n\to H_*$ and $T_n\to T_*$. For any fixed $0<s<a_*$, if $a_n\le s$ then $F_n(s)\le (H_n-T_n)/(H_n-s)$ by rounding to the right. On a subsequence this would give a limiting height strictly below $F_*(s)=p_*$, impossible. Thus eventually $a_n>s$ and $p_n=F_n(s)\to p_*$. The relation $p_n=(H_n-T_n)/(H_n-a_n)$ gives $a_n\to a_*$. Finally the largest node gap tends to zero; otherwise an open subinterval strictly inside $(a_*,T_*)$ would have zero mass along a subsequence, again impossible.

We can now normalize $T_n=1$ and use (3) uniformly. Since the continuous ratio $g$ is at least $\Gamma$, and the quadratic coefficient is bounded below strictly, the assumed $O(1/k)$ gap implies $\eta=O(1/k)$ and $O(h\eta)=o(1/k)$. The lower estimate in §4, $n\le k-1$ and continuity of (2) give
$$
 \liminf_{k\to\infty} k(\gamma_k^{\rm ER}-\Gamma)\ge C_{\rm ER}
$$
by taking arbitrarily close approximants to the staircase infimum. This proves the theorem. ∎

**Remaining obstruction for unrestricted finite supports.** For an arbitrary staircase the missed-cost thresholds can involve nonadjacent jumps, or can move in the opposite direction when the high-parameter profits at successive nodes are not equal. Even convergence of a minimizing sequence to this unique continuous seller does not justify the same first-order expansion. One would still need to bound those terms sharply enough to match (2), or exhibit a different staircase beating it.
