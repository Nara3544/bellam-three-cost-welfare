# Sharp one-step improvement and uniform spacing of every extremizing mesh

**Scope.** These are asymptotic statements for the unrestricted **finite-seller** true-welfare guarantee, with no imposed buyer-support cap. We use the established [eventual staircase theorem](THEOREM.md), [uniform active-prefix expansion](ER-MESH.md), [continuous minimum](../global/FAMILY.md), and [first-order coefficient](LIMIT.md). The starting point is the equal-load comparison in [OPTIMAL-MESH](OPTIMAL-MESH.md). No effective threshold or second-order limiting coefficient is asserted. All additional arguments here are analytic.

## 1. Statement

Let $\Gamma$ be the unrestricted sharp ratio, $\gamma_k$ the sharp ratio at at most $k$ seller costs, and $C>0$ the leading coefficient in LIMIT. With $n=k-1$ we have
$$
 \boxed{\displaystyle
 \gamma_k=\Gamma+\frac{C}{k}+O(k^{-2}),\qquad
 \gamma_k-\gamma_{k+1}=\frac{C}{k^2}+O(k^{-5/2}).}              \tag{1}
$$
The second statement cannot be obtained simply by differencing the first.

Normalize the top cost of any attaining seller to 1. For sufficiently large $n$ it has continuous-family parameters $\theta_n=(H_n,a_n)$ and a mesh
$$
 a_n=c_0<c_1<\cdots<c_n=1
$$
with masses from rounding the continuous seller to right endpoints and retaining the separate mass at zero. The initial switch $a_n$ is **not** an additional cost. Write $\theta_*=(H_*,a_*)$ for the unique continuous minimizer. In the notation of ER-MESH (1)–(3) put
$$
 q_\theta(s)=\sqrt{A_\theta(s)},\qquad
 I_\theta=\int_{a}^{1}q_\theta(s)\,ds,\qquad
 B_\theta=\text{unnormalized continuous first best},\qquad
 C_\theta=\frac{I_\theta^2}{2B_\theta},\qquad
 \nu_i=\int_{c_{i-1}}^{c_i}q_{\theta_n}(s)\,ds .
$$
Thus $C_{\theta_*}=C$. Then
$$
 \boxed{\displaystyle
 \|\theta_n-\theta_*\|=O(n^{-1}),\qquad
 \max_{1\le i\le n}\left|\frac{n\nu_i}{I_{\theta_n}}-1\right|
   =O\!\left(\frac{\log n}{\sqrt n}\right).}                 \tag{2}
$$
In particular **every** interval has width comparable to $1/n$, including the first and last. More precisely,
$$
 c_i-c_{i-1}=\frac{I_{\theta_n}}{n q_{\theta_n}(c_i)}
       \left(1+O\!\left(\frac{\log n}{\sqrt n}\right)\right)
$$
uniformly in $i$ and the choice of attaining seller. The discrepancy in (2) concerns the individual cell loads, not just a mean-square average or normalized node CDF.

## 2. Preliminary control and the parameter rate

All implicit constants below can be chosen uniformly on a fixed sufficiently small compact parameter neighborhood of $\theta_*$. By the convergence in ER-MESH §5 and eventual rigidity, the parameters of all optimizing sellers lie there for large $n$, and their largest cell width tends to zero. The quantities $B_\theta,I_\theta,q_\theta(s)$ are bounded above and below by positive constants on the relevant domains; $q_\theta$ is uniformly Lipschitz in $s$. Denote the continuous ratio by $g(\theta)$.

We record two parameter facts to make the use of rates explicit.

* **Quadratic growth.** Locally $g(\theta)-\Gamma\ge c\|\theta-\theta_*\|^2$ for some $c>0$. Indeed in the coordinates of FAMILY, $(b,h)$, the function $F_{\Gamma/(1-\Gamma)}=N-\Gamma U/(1-\Gamma)$ vanishes with zero gradient at the minimizing pair and has Hessian strictly above the identity in the certified box. The identity $g-\Gamma=(1-\Gamma)F_{\Gamma/(1-\Gamma)}/(N+U)$, the local bound on $N+U$, and the smooth local inverse change of variables transfer the estimate to $(H,a)$.
* **Coefficient dependence.** $C_\theta$ is locally Lipschitz in $\theta$. To see this, rescale $s=a+(1-a)y$ to the common interval $0\le y\le1$. The continuous CDF $F$, density $f$ on the active side, integrated CDF $E$, reciprocal $1/E$, and seller mean are smooth in the parameters there (use $E(a)=F(0)a>0$). The continuous prefix $N$ in ER-MESH (4) has $(E^2N')'=gEf$, with smooth initial data at $a$; $g$ is smooth by FAMILY. For $w$ use $w''=wf/E$ and terminal data at 1. Both bounded first-order systems and their endpoint data are uniformly Lipschitz in the parameters. Subtracting their integral equations and applying Grönwall gives this property also for $N,N',w,w'$ on the rescaled interval. The density of $Q$ is $wf/E$. The expressions for $Z_2,B,D,J,A$ now have the same property by integration, including the separate moving high atom $H$ in $Z_2,B$. Taking a positive square root, integrating and dividing by $B$ preserve it.

For a mesh let $h=\max_i\Delta_i$, $\eta=\sum_i\Delta_i^2$, $\Delta_i=c_i-c_{i-1}$. By ER-MESH (3) and the uniform Lipschitz bound,
$$
 \gamma(F_n)=g(\theta)+\frac{1}{2B_\theta}\sum_i\nu_i^2+O(h\eta) .         \tag{3}
$$
For an optimizing mesh, $\eta=O(1/n)$ by the known first-order rate and positivity as in OPTIMAL-MESH. At the **same** parameters the competitor with $n$ equal loads has $h=O(1/n)$ and $\eta=O(1/n)$, hence ratio $g(\theta)+C_\theta/n+O(n^{-2})$. By optimality,
$$
 V_n:=\sum_i(\nu_i-I_\theta/n)^2=O(h/n+n^{-2}) .
$$
Since $q_{\min}h\le I_\theta/n+\sqrt{V_n}$, the inequality $h^2\le c_1(h/n+n^{-2})$ implies $h=O(1/n)$ and then $V_n=O(n^{-2})$. This also recalls the part of OPTIMAL-MESH needed in what follows.

Compare instead with the equal-load competitor at $\theta_*$. Equation (3), optimality, the nonnegative variance and the parameter facts give
$$
 c\|\theta_n-\theta_*\|^2
 \le g(\theta_n)-\Gamma
 \le (C-C_{\theta_n})/n+O(n^{-2})
 \le c_2\|\theta_n-\theta_*\|/n+O(n^{-2}).
$$
Thus $\|\theta_n-\theta_*\|=O(1/n)$, $g(\theta_n)-\Gamma=O(n^{-2})$ and $C_{\theta_n}=C+O(1/n)$. Substitution in (3) proves the first part of (1), since $1/n-1/k=O(k^{-2})$.

## 3. The local mesh comparison

The essential refinement of (3) is to charge its error only to cells that actually change. Let $\mathcal P,\mathcal P'$ be two fine meshes at the **same** $\theta$, with common upper bound $h$ for cell widths. Mark every cell in either mesh that is not also a cell of the other, and let
$$
 \delta=\sum_{\text{marked cells in both meshes}}\Delta_i^2 .
$$
Cells have fixed endpoints as ordered subintervals; unmarked cells need not have the same indices. Write $\rho_\mathcal P=\gamma(F_\mathcal P)$. We claim, uniformly,
$$
 \boxed{\displaystyle
 \rho_{\mathcal P'}-\rho_\mathcal P
  =\frac{1}{2B_\theta}
       \left(\sum_{i\in\mathcal P'}\nu_i^2-\sum_{i\in\mathcal P}\nu_i^2\right)
       +O(h\delta).}                                        \tag{4}
$$
In particular there is no error charge proportional to $\sum_{\rm unmarked}\Delta_i^2$.

### 3.1 Raw prefix operators

Use $z$ for a trial **ratio** near $\Gamma$, to distinguish it from $q_\theta$. Use the money units, true cutoffs and active-prefix equations of ER-MESH §§2–3. Work on the common interval $[a,H]$. Let
$$
 L_\mathcal P f(v)=E_\mathcal P(v) f(v)-
     \sum_{c_i<v} u_i(v-c_i) f(t_i(v)),\qquad
 b_{\mathcal P,z}=z E_\mathcal P-(1-z)m_\mathcal P ,
$$
where $u_i=F(c_i)-F(c_{i-1})$, $t_i(v)=c_i-\Delta_i(v-c_i)/(H-c_i)$. Here $f$ is a test function; in this section write $f_0=F'$ for the continuous seller density. The zero-cost atom is included in $E_\mathcal P$, not in the sum. Write $L,b_z$ for the continuous analogues, replacing the sum by $\int_a^1(v-s)^+f(s)f_0(s)\,ds$. Thus $N_{\mathcal P,z}=L_\mathcal P^{-1} b_{\mathcal P,z}$ and $N_z=L^{-1}b_z$.

By ER-MESH (8)–(9), all these prefixes are uniformly Lipschitz, $\|N_{\mathcal P,z}-N_z\|_\infty=O(h)$, and the difference of their a.e. derivatives has $L^\infty$ norm $O(h)$. These facts are uniform in $z$ in a fixed neighborhood. The raw prefixes are affine in $z$ there. The inverse in sup norm has uniformly bounded norm by $E_\mathcal P\ge F(0)a>0$ and the contraction. The endpoint slope in $z$ is $B_\theta/E(H)+O(h)$ and $\rho_\mathcal P$ is the unique root of $N_{\mathcal P,z}(H)=1$ near $\Gamma$.

For a Lipschitz function $f$, write $\|f\|_{\rm Lip}=\|f\|_\infty+\|f'\|_\infty$. For an absolutely continuous $f$, write $\|f\|_{\rm AC}=\|f\|_\infty+\|f'\|_1$, with derivatives taken a.e. Then
$$
 \begin{aligned}
 \|(L_{\mathcal P'}-L_\mathcal P)f\|_{\rm AC}
       &\le c_3\delta\|f\|_{\rm Lip},\\
 \|b_{\mathcal P',z}-b_{\mathcal P,z}\|_{\rm AC}
       &\le c_3\delta,\\
 \|(L_\mathcal P-L)f\|_\infty
       &\le c_4 h\|f\|_{\rm AC}.                              \tag{5}
 \end{aligned}
$$
For the first two inequalities compare only marked cells against the continuous integral on their union; unmarked cells cancel, as their endpoints, weights and cutoff maps coincide. Each cell incurs sup-norm error $O(\Delta_i^2\|f\|_{\rm Lip})$ from rounding and shifting inside the cell. For the differentiated sum, the term from the moving gain is the difference between $u_i\mathbf1_{v>c_i} f(t_i(v))$ and the integral of $\mathbf1_{v>s} f(s)f_0(s)$ over that cell. On the partial cell the error is $O(\Delta_i\|f\|_\infty)$ over length $\Delta_i$; above the cell it is $O(\Delta_i^2\|f'\|_\infty)$. The cutoff-derivative term is $O(u_i\Delta_i\|f'\|_\infty)$ since $H-c_i$ is bounded away from zero. The same estimates with test function one control $E_\mathcal P$, and the mean changes by $O(\delta)$. This proves the first two inequalities by the product rule. For the last inequality on **all** cells, bound differences of the test function inside a cell by $\int_{c_{i-1}}^{c_i}|f'|$. Each oscillation is multiplied by at most a constant times $\Delta_i\le h$, and the gain-rounding error is bounded by a constant times $\sum_i\Delta_i^2\|f\|_\infty$. This proves (5).

### 3.2 Control of a prefix difference in the integrated derivative norm

Take $z=\rho_\mathcal P=g+O(h)$ and set $e=N_{\mathcal P',z}-N_{\mathcal P,z}$. By subtraction,
$$
 L_{\mathcal P'}e
 = b_{\mathcal P',z}-b_{\mathcal P,z}
     -(L_{\mathcal P'}-L_\mathcal P)N_{\mathcal P,z}
 =:U .
$$
By (5), $\|U\|_{\rm AC}=O(\delta)$, and uniform sup inversion gives $\|e\|_\infty=O(\delta)$. Differentiating the displayed equation a.e. bounds
$$
 \|e'\|_1\le c_5(\|U'\|_1+\|e\|_\infty)+
 c_6\sum_{i\in\mathcal P'}u_i
     \int_{c_i}^{H}|e'(t_i(v))|\, |t_i'|\,dv .
$$
All nondifferentiated gains were bounded on the compact domain; the displayed integral retains the exact derivative factor. For each $i$ the affine map $t_i$ takes $[c_i,H]$ bijectively onto $[c_{i-1},c_i]$ in reverse order. Hence the final sum is at most $\max_i u_i\,\|e'\|_1=O(h)\|e'\|_1$. Absorb it on the left for small $h$. We have proved $\|e\|_{\rm AC}=O(\delta)$ even if the changed block is much shorter than the full mesh. The last inequality of (5) gives
$$
 Le=U+O(h\delta)
 = U_g+O(h\delta),\qquad
 U_g=b_{\mathcal P',g}-b_{\mathcal P,g}
          -(L_{\mathcal P'}-L_\mathcal P)N_g .                \tag{6}
$$
The final replacement uses $\|N_{\mathcal P,z}-N_g\|_{\rm Lip}=O(h)$, the first inequality of (5), and the affine dependence of the $b$-difference on $z$ with slope $O(\delta)$ in sup norm.

### 3.3 Continuous adjoint cancellation

Integrating (6) against the continuous unnormalized buyer $M=\delta_H+Q$ cancels the low part of $Le$ exactly by $E\,dQ=w\,dF$ on $(a,1)$. Thus
$$
 E(H)e(H)=\int U_g\,dM+O(h\delta),\qquad
 \rho_{\mathcal P'}-\rho_\mathcal P
   =-\frac1{B_\theta}\int U_g\,dM+O(h\delta).
$$
For the second identity use the affine endpoint slope in §3.1, $N_{\mathcal P,z}(H)=1$ and $e(H)=O(\delta)$. The integral is the difference of the two residuals of ER-MESH §3. Their posting formula $\int\phi J$ and separate cutoff sums are additive by cells, so all unchanged cells cancel **before** estimating errors. On each marked cell the posting Taylor approximation contributes $-f_0(c_i)J(c_i)\Delta_i^2/2+O(\Delta_i^3)$ and the cutoff correction contributes $-f_0(c_i)N_g'(c_i)Z_2(c_i)\Delta_i^2/(H-c_i)+O(\Delta_i^3)$. The sum is $-A_\theta(c_i)\Delta_i^2/2+O(\Delta_i^3)=-\nu_i^2/2+O(\Delta_i^3)$. The total absolute remainder is $O(h\delta)$. This proves (4).

## 4. Uniform cell regularity by nested blocks

Fix any contiguous block of $l$ cells of an optimizing $n$-cell mesh, with total load $M_l$ and block average $\overline\nu=M_l/l$. Replace the block by $l$ equal-load cells, keeping the endpoints, the remaining cells and the parameters fixed. By §2, $M_l=O(l/n)$, so the new mesh has $h=O(1/n)$ and $\delta=O(l/n^2)$. By (4) and optimality of the original,
$$
 \sum_{\text{block}}(\nu_i-\overline\nu)^2
     =\sum_{\text{block}}\nu_i^2-M_l^2/l
     =O(l/n^3).                                              \tag{7}
$$
This holds **simultaneously** for all block lengths and locations.

Start with all $n$ cells and repeatedly bisect the current index block as evenly as possible, retaining the child containing a prescribed cell. For a parent of length $l\ge2$ the child length is at least $l/3$. By Cauchy–Schwarz and (7), the child average differs from the parent average by $O(n^{-3/2})$. After $O(\log n)$ levels this gives $\nu_i=I_{\theta_n}/n+O(n^{-3/2}\log n)$ for every $i$, proving (2). The width estimate follows from $\nu_i=q_{\theta_n}(c_i)\Delta_i+O(\Delta_i^2)$ and $q_\theta$ bounded away from zero.

## 5. One additional cell

Write $d_n=\gamma_{n+1}$ for the optimum with $n$ positive nodes. For a lower bound on $d_n-d_{n+1}$, partition an optimizing $n$-cell mesh into contiguous blocks with lengths between $l=\lfloor\sqrt n\rfloor$ and $2l$ by merging a possible terminal short block with its predecessor. One block of length $j$ has average load at least $I_{\theta_n}/n$. Replace that block by $j+1$ equal-load cells. The local error in (4) is $O(j/n^3)$ as before. Since the initial sum of squares on the block is at least $M_j^2/j$, optimality for the new count gives
$$
 d_n-d_{n+1}
 \ge \frac{M_j^2}{2B_{\theta_n}j(j+1)}-O(j/n^3)
 \ge \frac{C_{\theta_n}}{n^2}\frac{j}{j+1}-O(j/n^3).
$$
For the reverse bound begin with an optimizing $(n+1)$-cell mesh and partition it in the same way using the same $l$. Choose a block of length $j$ of average load **at most** $I_{\theta_{n+1}}/(n+1)$, and replace it by $j-1$ equal-load cells. Here $j\ge2$ for large $n$, so the comparison mesh still has $h=O(1/n)$. The old sum of squares is at least $M_j^2/j$, giving
$$
 d_n-d_{n+1}
 \le \frac{M_j^2}{2B_{\theta_{n+1}}j(j-1)}+O(j/n^3)
 \le \frac{C_{\theta_{n+1}}}{(n+1)^2}\frac{j}{j-1}+O(j/n^3).
$$
As $j$ is comparable to $\sqrt n$ and $C_{\theta_n},C_{\theta_{n+1}}=C+O(1/n)$, the two bounds give $d_n-d_{n+1}=C/n^2+O(n^{-5/2})$. Replacing $n=k-1$ by $k$ in the leading denominator costs $O(k^{-3})$. This proves the second part of (1).

These results do not require differentiating an optimizing partition, assuming uniqueness at finite support, calculating a new numerical constant, or interchanging the large-$k$ limit with a derivative. In particular the local $O(h\delta)$ comparison, not a subtraction of two global asymptotic remainders, controls the marginal change.
