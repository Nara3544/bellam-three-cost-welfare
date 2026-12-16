# Second-order coefficient and displacement of the finite-support optimum

This note concerns the true-welfare guarantee over **all** sellers with at most $k$ costs and unrestricted independent buyers. It uses the exact eventual staircase theorem and the uniform optimal-mesh estimates of [MARGINAL](MARGINAL.md), with the underlying [ER-MESH](ER-MESH.md) equations, [LIMIT](LIMIT.md) and [FAMILY](../global/FAMILY.md). There is no new computational assumption. The coefficient is specified by continuous integrals and a two-dimensional Hessian, not by fitting small support counts.

## 1. The result and the scale

Use $n=k-1$ positive nodes. For the top-normalized continuous staircase parameters $\theta=(H,a)$, let $g_\theta$ be the continuous family's ratio, $\theta_*$ its minimizing pair, $\Gamma=g_{\theta_*}$, and $C_\theta=I_\theta^2/(2B_\theta)$ the coefficient from MARGINAL. Set
$$
 \mathsf M=\nabla^2g_{\theta_*},\qquad b_*=\nabla C_{\theta_*},\qquad C=C_{\theta_*}.
$$
The matrix $\mathsf M$ is positive definite. We will define a scalar $D_\theta$ in §3, requiring no optimization. Then
$$
 \boxed{\displaystyle
 \gamma_{n+1}=\Gamma+\frac Cn+
 \frac{D_{\theta_*}-\tfrac12 b_*^{\mathsf T}\mathsf M^{-1}b_*}{n^2}
 +o(n^{-2}).}                                               \tag{1}
$$
In the $k$ rather than $k-1$ convention, the coefficient of $k^{-2}$ is therefore $C+D_{\theta_*}-\frac12 b_*^{\mathsf T}\mathsf M^{-1}b_*$. For any attaining sequence, normalized as in MARGINAL, we also have
$$
 n(\theta_n-\theta_*)\longrightarrow -\mathsf M^{-1}b_*,
 \qquad n^2\sum_{i=1}^n(\nu_i-I_{\theta_n}/n)^2\longrightarrow0 .           \tag{2}
$$
In particular a fixed continuous optimum and equal loads achieve the correct first-order coefficient, but the second-order optimum must allow the two continuous parameters to move.

The smoothness needed here slightly strengthens the Lipschitz fact in MARGINAL §2: $g_\theta$ is smooth and $C_\theta$ is continuously differentiable in a neighborhood of $\theta_*$. Indeed after the change $s=a+(1-a)y$ to a common interval, the bounded first-order systems there have smooth coefficient matrices, inhomogeneous terms and initial or terminal data. Their solutions are smooth in the parameters, as is seen by differentiating the integral equations (the difference quotients converge by the same Grönwall bound). All endpoint limits below are taken from inside $[a,1]$, where these solutions are smooth in the price as well. The square root of $A$ is smooth there since $A$ is bounded away from zero. The positive definiteness follows from FAMILY §4 by the coordinate change and positive multiplier at a zero with zero gradient, as in the quadratic growth proof of MARGINAL.

## 2. Notation and a class of meshes

In the remainder suppress the subscript $\theta$ when working at one mesh's own parameters. The continuous CDF is $F(s)=(H-1)/(H-\max(a,s))$ on $[0,1]$, and one above. Write $f=F'$ on the active interval $[a,1]$, $E(v)=\int_0^v F(s)\,ds$, $m=1-E(1)$, $M=\delta_H+Q$ the unnormalized flat-loss buyer, $B=\int(m+E(v))\,dM(v)$, and $N=N_g$ the continuous active prefix. Use
$$
 \lambda=1-g,\quad w(s)=\int(v-s)^+dM(v),\qquad
 Z_j(s)=\int ((v-s)^+)^j\,dM(v),\qquad
 T(s)=M((s,H]).
$$
In particular $w=Z_1$; the density of $Q$ is $wf/E$ on $[a,1]$. Use the functions $J,A$ from ER-MESH (1), so that
$$
 J=T N+\lambda Q([a,1])+\int_{(s,1]}(g-N(v))\,dQ(v)-wN',
 \qquad A=f[J+2N'Z_2/(H-s)].
$$
Here $q=\sqrt A$, $I=\int_a^1 q$, $d(s)=I/q(s)$, $P(s)=f(s)d(s)$; $d$ is a spacing function, not a seller mean. Define
$$
 \xi(v)=-\tfrac12\int_a^{\min(1,v)}P(s)\,ds,\qquad
 \mu=-\xi(H).
$$
For functions on $[a,H]$ use the true continuous operator
$$
 L Y(v)=E(v)Y(v)-\int_a^1(v-s)^+Y(s) f(s)\,ds .
$$
The discrete version $L_n$ uses $E_n$, masses $u_i=\int_{c_{i-1}}^{c_i}f$, and $Y(t_i(v))$ at the true cutoff $t_i(v)=c_i-\Delta_i(v-c_i)/(H-c_i)$ for $v>c_i$ as in ER-MESH (7). Write $m_n=1-E_n(1)$.

We work uniformly along sequences with $\theta\to\theta_*$ and
$$
 \varepsilon_n:=\max_i|n\nu_i/I-1|\to0,\qquad
 \nu_i=\int_{c_{i-1}}^{c_i}q(s)\,ds.                        \tag{3}
$$
This covers all attaining sequences by MARGINAL and also any equal-load competitors at converging parameters. Let $\Delta_i=c_i-c_{i-1}$, $h=\max\Delta_i$. Then $h=O(1/n)$ and $n\Delta_i=d(c_i)+o(1)$ uniformly. In formulas involving the discrete ratio $\rho_n=\gamma(F_n)$ at the mesh under study, (3) and ER-MESH (3) imply $n(\rho_n-g)=C_\theta+o(1)$.

## 3. Formula for the coefficient at fixed parameters

The following formulas use ordinary one-variable integrations and a bounded linear integral equation. First put
$$
 U_1(v)=(g-N(v))\xi(v)-\lambda\mu+
 \int_a^{\min(1,v)}P(s)\left[
   \frac{(v-s)N'(s)-N(s)}2-\frac{(v-s)^2N'(s)}{H-s}\right]ds .
$$
Let $Y$ be the unique solution on $[a,H]$ of
$$
 L Y=U_1+C_\theta(E+m).                                    \tag{4}
$$
The kernel after division by $E$ has sup norm at most $1-F(0)$, uniformly less than one. Thus (4) uniquely specifies a continuous, piecewise smooth function. It has separate one-sided derivatives at 1 if necessary. Put
$$
 \omega(s)=gP(s)/E(s),\qquad \mathcal B_1=\int(\xi(v)+\mu)\,dM(v).
$$

The first contribution is
$$
 \begin{aligned}
 \mathcal U_2=\int_a^1 d(s)^2\left[
   \frac{f'J}3+\frac{fJ'}6+
   \frac{f'N' Z_2}{2(H-s)}
   +\frac{fN'' Z_3}{2(H-s)^2}
   -\frac{A'}4
 \right](s)\,ds .                                          \tag{5}
 \end{aligned}
$$
The second contribution uses the following two terms:
$$
 \begin{aligned}
 \mathcal K_2&=\int_a^1 P(s)\left[
     \frac{wY'-T Y}2-\frac{Y' Z_2}{H-s}
     +\frac{\omega}2\left(\frac{Z_2}{H-s}
                  -\frac{Z_3}{(H-s)^2}-\frac w6\right)
       \right](s)\,ds ,\\
 \mathcal L_2&=\int \xi(v)Y(v)\,dM(v)-\mathcal K_2 .
 \end{aligned}                                             \tag{6}
$$
Finally
$$
 \boxed{\displaystyle D_\theta=
       \frac{-\mathcal U_2+\mathcal L_2-C_\theta\mathcal B_1}{B}.}           \tag{7}
$$
All these quantities are continuous in the parameters, by the same fixed-interval argument as in §1, splitting the interval at 1 for (4). The term proportional to $\omega$ is a cell-scale correction: it is generally not valid to replace the discrete prefix error by a smooth macroscopic function inside the cutoff operator when computing the second-order coefficient.

## 4. A root identity and the smooth residual

Use $e=N_{n,\rho_n}-N$, so $e(H)=0$, and let
$$
 U_n=g E_n-\lambda m_n-L_nN,\qquad
 \widetilde B_n=\int(E_n+m_n)\,dM .
$$
This is the unnormalized first best against the **continuous** buyer; no claim of optimality for this particular buyer against $F_n$ is made. By subtraction and adjoint cancellation,
$$
 L_n e=U_n+(\rho_n-g)(E_n+m_n),\qquad
 (\rho_n-g)\widetilde B_n=-\int U_n\,dM+\int(L_n-L)e\,dM,    \tag{8}
$$
since $\int Le\,dM=E(H)e(H)=0$. In particular no numerical search for a second-order root is needed.

Uniformly on $[a,H]$,
$$
 n(E_n-E)=\xi+o(1),\qquad n(m_n-m)=\mu+o(1),\qquad
 n U_n=U_1+o(1).                                           \tag{9}
$$
For $E_n-E$ a complete cell contributes $-f(c_i)\Delta_i^2/2+O(\Delta_i^3)$ and a partial cell contributes $O(h^2)$. For the gain term in $U_n$, expanding a full cell about $s=c_i$ gives coefficient
$$
 f(s)\left[\frac{(v-s)N'(s)-N(s)}2-\frac{(v-s)^2N'(s)}{H-s}\right]
$$
at order $\Delta_i^2$, with uniform $O(\Delta_i^3)$ remainder and $O(h^2)$ for the single partial cell. Riemann summation using $n\Delta_i=d(c_i)+o(1)$ proves (9) and hence $\widetilde B_n=B+\mathcal B_1/n+o(1/n)$.

For the **integrated** smooth residual, retain the exact cell loads at order two:
$$
 \int U_n\,dM=-\frac12\sum_i\nu_i^2+\frac{\mathcal U_2}{n^2}
                 +o(n^{-2}).                              \tag{10}
$$
Indeed by ER-MESH §3 the posting part on a cell $[s-\Delta,s]$ equals
$\int_{s-\Delta}^s(F(s-\Delta)-F(y))J(y)\,dy$. Its order-two and order-three terms are $-fJ\Delta^2/2+(f'J/3+fJ'/6)\Delta^3$ at the right endpoint. In the cutoff part expand $u_i=f\Delta-f'\Delta^2/2+O(\Delta^3)$ and $N(t_i)-N(s)=-N'\Delta(v-s)/(H-s)+N''\Delta^2(v-s)^2/[2(H-s)^2]+O(\Delta^3)$ when $v>s$. The order-three terms are $[f'N'Z_2/(2(H-s))+fN''Z_3/(2(H-s)^2)]\Delta^3$. The combined order-two term is $-A\Delta^2/2$. Since $\nu_i^2=A\Delta^2-A'\Delta^3/2+O(\Delta^4)$, rewriting that term costs $-A'\Delta^3/4$. The total fourth-order remainder is $O(n^{-3})$, and $n^2\sum_i\Delta_i^3$ times any smooth cell coefficient converges in the sense of Riemann sums with density $d^2$, giving (5) and (10).

## 5. The within-cell derivative and the nonsmooth correction

By (8), (9), the uniform inverse bound, and $\|e\|_{\rm Lip}=O(1/n)$ from ER-MESH (8), we have
$$
 \|ne-Y\|_\infty=o(1).
$$
Indeed $L_ne-Le=O(h\|e\|_{\rm Lip})=O(n^{-2})$ uniformly. We need more information than this sup-norm limit. For $v\in(c_{i-1},c_i)$ let $\alpha(v)=(v-c_{i-1})/\Delta_i$. We claim
$$
 n e'(v)=Y'(v)-\omega(v)\,(\alpha(v)-1/2)+o(1)              \tag{11}
$$
uniformly in essential sup on $[a,1]$. We give the derivative calculation to justify the nonzero oscillation.

On that interval
$$
 n(F_n-F)(v)=-P(v)\alpha(v)+o(1).
$$
Write $\mathcal T_n N(v)=\sum_{c_i<v}u_i(v-c_i) N(t_i(v))$ and use $\mathcal T$ for its continuous analogue. Differentiation a.e. gives
$$
 n(\mathcal T_n N-\mathcal T N)'(v)=
 -P(v)N(v)\alpha(v)
 +\int_a^v P(s)\left(\frac{N'(s)}2-\frac{2(v-s)N'(s)}{H-s}\right)ds+o(1).
$$
The partial cell contributes the first term, and each full cell follows by expanding $N(t_i)+(v-c_i)t_i' N'(t_i)$ against the integral of $N$. All errors are uniform as in (9). In the derivative of $U_n=(g-N)(E_n-E)-\lambda(m_n-m)+(\mathcal T_n-\mathcal T)N$, the boundary terms combine to $-gP(v)\alpha(v)$. The corresponding terms in $U_1'$ are $-gP(v)/2$, from $\xi'=-P/2$ and the upper integration limit. Thus
$$
 n U_n'=U_1'-gP(\alpha-1/2)+o(1).
$$

Differentiate (8) a.e. On the left, $E_n n e'$ is the unknown leading term; the other terms converge uniformly in essential sup to
$F Y-\int_a^v Y(s)f(s)\,ds$.
In detail $F_n ne\to FY$, the sum of $u_i ne(t_i)$ is an ordinary Riemann approximation to that integral by uniform convergence and continuity, and the derivative terms with $t_i'$ are $O(h)$ because $ne'$ is uniformly bounded. On the right the additional term tends to $C_\theta F$. Comparing with the differentiated (4) and using $E_n=E+O(1/n)$ proves (11).

Fix a cell with right endpoint $s$ and width $\Delta$. For $0\le z\le1$ integrate (11) on $[s-z\Delta,s]$:
$$
 e(s-z\Delta)=e(s)+\frac{\Delta}{n}
 \left[-zY'(s)+\frac{\omega(s)}2 z(1-z)\right]+o(\Delta/n). \tag{12}
$$
The error is uniform in $z$ and all cells, using the left derivative at $s=1$. In particular, the oscillating slope has zero average over a full cell, but its primitive inside the cell does not vanish.

We now evaluate
$$
 n^2\int(L_n-L)e\,dM=\mathcal L_2+o(1).                    \tag{13}
$$
The diagonal multiplication part follows from (9) and $ne\to Y$. For the kernel part compare, cell by cell,
$$
 u_i\int_{(s,H]} (v-s)e(t_i(v))\,dM(v)
 \quad\hbox{with}\quad
 \int_{s-\Delta}^s f(y) w(y)e(y)\,dy .
$$
The constant $e(s)$ contributes $f(s)w'(s)e(s)\Delta^2/2+O(\Delta^3/n)$ to the discrete minus continuous difference, and $w'=-T$. For the nonconstant part use (12) with $z=(v-s)/(H-s)$ in the discrete term and average $z\in[0,1]$ in the continuous term. The resulting coefficient of $f(s)\Delta^2/n$ is
$$
 \frac{-TY+wY'}2-\frac{Y'Z_2}{H-s}
       +\frac{\omega}2
         \left(\frac{Z_2}{H-s}-\frac{Z_3}{(H-s)^2}-\frac{w}{6}\right),
$$
including the constant contribution just computed. We used $\int_0^1 z(1-z)\,dz=1/6$. The uniform per-cell error is $o(\Delta^2/n)$, and $n\Delta_i=d(c_i)+o(1)$. This proves (6) and (13).

Substituting (10) and (13) in (8) and expanding the positive denominator yields the fixed-parameter second-order formula
$$
 \rho_n=
 g_\theta+\frac{C_\theta}{n}
 +\frac1{2B_\theta}\sum_i(\nu_i-I_\theta/n)^2
 +\frac{D_\theta}{n^2}+o(n^{-2}).                          \tag{14}
$$
In using the denominator correction, $\sum_i\nu_i^2=I_\theta^2/n+o(1/n)$ suffices by (3); the displayed variance itself has **not** been dropped. This difference is important when optimizing the mesh.

## 6. Optimizing both the mesh and the continuous parameters

For a globally attaining mesh, let $z_n=n(\theta_n-\theta_*)$. The sequence $z_n$ is bounded by MARGINAL, and (3) holds. Taylor expansion of (14) gives
$$
 \begin{aligned}
 n^2(\gamma_{n+1}-\Gamma-C/n)
  ={}&D_{\theta_*}+\tfrac12 z_n^{\mathsf T}\mathsf M z_n+b_*^{\mathsf T}z_n\\
     &+\frac{n^2}{2B_{\theta_n}}\sum_i(\nu_i-I_{\theta_n}/n)^2+o(1).
 \end{aligned}                                              \tag{15}
$$
The nonnegative variance term is retained with its actual coefficient. The strictly convex quadratic has unique minimum at $z_*=-\mathsf M^{-1}b_*$. Conversely choose parameters $\theta_*+z_*/n$ and exactly equal loads there. These are feasible for all sufficiently large $n$ and satisfy (3). Their expansion (14) equals the proposed upper bound with the minimized quadratic and zero variance. Optimality forces both the squared-distance penalty $\tfrac12(z_n-z_*)^{\mathsf T}\mathsf M(z_n-z_*)$ and the nonnegative variance contribution in (15) to tend to zero. This proves (1)–(2) for every optimizing sequence and hence uniformly over all such choices.

No sign or numerical enclosure of the new coefficient is needed for this limit identity. The argument uses no hypothesis about uniqueness of a finite optimal mesh and gives no explicit support count after which the staircase reduction holds.
