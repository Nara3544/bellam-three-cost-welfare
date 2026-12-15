# The all-posting minimax value equals Bellam's two-parameter minimum

This is a **restricted** sharp variational statement. It does not settle whether the unrestricted true optimum lies in this class. Use the notation and the elementary calculations (3)–(7) of the companion one-switch proof, not its hypothesis of *unrestricted* global optimality.

**Theorem.** Normalize the upper buyer bound to $H=1$. Allow arbitrary independent seller and buyer laws on $[0,1]$, with positive first-best benchmark, requiring only that $(1-s)F(s)$ be nonincreasing on $[0,1]$. Equivalently, whenever the seller has some mass below 1, every buyer through value 1 posts the reserve while open (in the adverse tie convention). Let $\gamma_{\rm post}$ be the infimum over these pairs of the supremal deterministic-reserve welfare ratio. Then
$$
 \gamma_{\rm post}=\min_{h>1,\ 0<u<1}\rho_{\rm Bellam}(h,u),
$$
where $\rho_{\rm Bellam}$ is the exact family of [Bellam v2, §5, Step 6](https://arxiv.org/html/2612.03036v2#S5). The minimum exists. Every minimizing seller has the one-switch form with $0<\ell<a<T<1$, where $\ell$ is defined at the restricted target. No claim is made as to the exact numerical minimizer.

The same infimum results if the seller may have arbitrary finite-mean nonnegative costs and the displayed monotonicity holds through 1: conditioning on costs strictly below 1 multiplies the CDF below 1 by a positive constant, preserves monotonicity and all active decisions there, and removes only ranks with zero missed gains but positive benchmark. This can only worsen the welfare ratio. If no costs are below 1 the ratio is one. Finite positive buyer upper bounds other than 1 are covered by scaling.

## 1. Attainment inside the restricted class

Put $\lambda=1-\gamma_{\rm post}$, so a minimizing pair maximizes the infimum over reserves of normalized missed gains. This supremum is positive: take $F(s)=1/[2(1-s)]$ through $T=1/2$ and one thereafter, with buyer equally likely $1/4$ or 1. For reserves at most $1/4$ the high misses the costs above $1/4$; for larger reserves the low is shut out, both giving uniform positive lower bounds.

The admissible seller laws on $[0,1]$ are weakly closed: pass the profit inequalities at continuity points of a limiting CDF and use right continuity, with the endpoint 1 automatic. If $F(0)=0$ then the seller is identically 1 and has no losses. Otherwise the monotonicity implies posting through 1, and Lipschitz continuity of $F$ on every $[0,t]$ with $t<1$. In particular no seller atom lies in $(0,1)$.

Take a maximizing sequence of pairs and a common weakly convergent subsequence by compactness (product laws converge to the independent product). The benchmark $D=\mathbf E\max(C,V)$ is continuous. If it vanished along the sequence then $m=\mathbf E C\to0$; for any $0<d<1$,
$$
 F(0)\ge(1-d)F(d)\ge(1-d)(1-m/d).
$$
This forces $F(0)\to1$. But the loss at reserve zero is at most $(1-F(0))\mathbf EV$ by independence, so its ratio would tend to zero, a contradiction. Thus the limiting benchmark is positive.

At each $R\in(0,1)$ the exact loss integrand equals
$$
 (v-c)^+\mathbf1_{\{v\le R\}\cup\{c>R\}} .
$$
Its upper semicontinuous majorant replacing $c>R$ by $c\ge R$ agrees almost surely for the limiting product law since the seller has no atom at $R$. Portmanteau therefore makes its expectation upper semicontinuous along this sequence. Taking the infimum over these $R$ is enough: $R\downarrow0$ yields the loss at zero by bounded convergence and $R\ge1$ shuts everyone out. The infimum remains upper semicontinuous, so the limiting pair attains the positive maximum. Its seller is neither identically zero nor identically one, so $m>0$ and the attained ratio is positive (welfare always includes at least $m$). In particular $0<\lambda,\gamma_{\rm post}<1$.

## 2. The top cutoff and separation are admissible here

Let $T>0$ be the attained seller's essential maximum, possibly 1 for now. For $0<U<T$ condition on $C\le U$; $0<F(U)<1$ and the new law is admissible since its profit is the old profit divided by $F(U)$ through $U$, followed by $1-s$. All open buyers still post exactly the reserve, so retained seller ranks have precisely the same missed gains at every reserve in original probability units. Deleting the rest removes at most
$$
 d_U=\mathbf E[(V-C)^+\mathbf1_{\{C>U\}}]
$$
in losses and exactly $D_U=\mathbf E[\max(C,V)\mathbf1_{\{C>U\}}]$ in benchmark. The retained benchmark is positive since the attained loss is positive and $V$ is independent of $C$. Restricted optimality therefore requires $d_U\ge\lambda D_U$, otherwise every reserve would lose strictly more than the restricted maximum as a fraction of the conditioned benchmark. As $d_U\le\Pr(C>U)\mathbf E(V-U)^+$ and $D_U\ge U\Pr(C>U)$, letting $U\uparrow T$ gives
$$
 \mathbf E(V-T)^+\ge\lambda T>0 .
$$
Thus $T<1$ and the minimizing buyer has positive mass above $T$; no assertion that it already has an atom at 1 is necessary.

## 3. Restricted feasibility with no appeal to an unrestricted guarantee

For **any** admissible seller with $0<T<1$, define $\gamma=\gamma_{\rm post}$, $E,m,\ell$ as in the companion note, and define $N$ by zero until $\ell$ and its ODE (4) thereafter up to $T$, if $\ell<T$. Its strict increase and the raw equation (3) follow algebraically without assuming feasibility. Write $S_N(v)=\int_{0<c<v}(v-c)N(c)\,dF(c)$, using $N$ only on the cost support. We first claim
$$
 S_N(1)\le\lambda .
 \tag{8}
$$

If $\ell\ge T$ this is immediate. Otherwise take the companion note's density (5) with $H=1$ and one unit at 1. By its direct deterministic-reserve computation this buyer has constant minimum loss on $[\ell,T]$, even if this seller was not minimizing. Evaluate that constant against the **signed** measure
$$
 \mu=dN|_{[\ell,T)}+(1-N(T))\delta_T.
$$
This step integrates a constant against a mass-one measure; it is not an assertion of a feasible randomized mechanism. For every low in the density, (3) still gives averaged loss $\lambda(m+E(v))$ by linearity, and the high contributes $S_N(1)$. If (8) failed, the constant minimum would exceed the restricted maximum fraction of first best. This buyer supported in $[0,1]$ is admissible, contradiction.

In fact $N(T)<1$. When $\ell<T$, extend (4) to 1 by $F=1,f=0$ beyond $T$; the extension increases strictly because $(E^2N')'=\gamma E f$ and $E^2N'(\ell+)>0$. Equation (3) at 1 then gives
$$
 E(1)(N(1)-1)=S_N(1)-\lambda\le0
$$
since $E(1)=1-m$. If $\ell\ge T$, $N(T)=0$ already. The padded law $\mu$ is now a genuine probability. It passes every buyer $v\le T$ by (3), with low values at or below activation using $\gamma E(v)\le\lambda m$. For $v>T$ the pad is efficient and the loss fraction is
$$
 \frac{S_N(v)}v=\int_{0<c\le T}(1-c/v)N(c)\,dF(c)\le S_N(1)\le\lambda .
$$
For the attained seller this last bound must be tight at 1, since the minimizing buyer has positive mass above $T$ and all reserves lose at least the target on average against that buyer. In particular $S_N(1)=\lambda>0$, $\ell<T$, and high values strictly between $T$ and 1 have strict slack (the integral increases strictly since $S_N(1)>0$ and $N(0)=0$). Thus any minimizing buyer must actually use a positive atom at 1 with no other value above $T$.

## 4. Apply the one-switch proof at the restricted target

For the attained seller take the explicit buyer of the companion proof, §2, with $H=1$; its minimum loss is exactly the target by (8) with equality. Every perturbed seller of §3 there is still admissible and has the same $0<T<1$, so the preceding argument supplies the required **probability** comparing law at this same restricted target for each perturbation. All the remaining equations (6)–(7) and the one-switch conclusion are unchanged. The seller must have the shape (1), and its constructed buyer is Bellam's flat-loss buyer with parameters $h=1/T,u=a/T$. Conversely every such Bellam instance after scaling belongs to the restricted class. This proves equality with an attained minimum of the stated two-parameter family. ∎
