# A complete asymptotic expansion for the unrestricted finite-support guarantee

**Result.** In the setting of [EVENTUAL-UNIQUENESS](EVENTUAL-UNIQUENESS.md) there are constants $a_j$ such that, for every fixed integer $p\ge1$,
$$
 \boxed{\displaystyle
 \gamma_k=\Gamma+\sum_{j=1}^p \frac{a_j}{k^j}+O_p(k^{-p-1}).}            \tag{1}
$$
Here $a_1=C>0$ and, by [SECOND-ORDER](SECOND-ORDER.md),
$a_2=C+D_{\theta_*}-\tfrac12 b_*^\mathsf T\mathsf M^{-1}b_*$. In particular, for **every fixed** integer $r\ge1$,
$$
 \sum_{\ell=0}^r(-1)^\ell {r\choose\ell}\gamma_{k+\ell}
 =\frac{r!\,C}{k^{r+1}}+
 \frac{(r+1)!\,(a_2-rC/2)}{k^{r+2}}+O_r(k^{-r-3}).                       \tag{2}
$$
The left side is strictly positive for all sufficiently large $k$ depending on $r$. In particular the sequence is eventually strictly convex and its one-step improvement eventually strictly decreases. These are not assertions of alternating signs for every $r$ at a common finite $k$, of convergence of the series, or of an effective onset.

We also obtain expansions of the optimizing parameters and mesh to every fixed order. The construction is recursive: the finite optimizer itself is not used as input to the calculation of any expansion coefficient.

## 1. The smooth mesh ansatz and one marked rank

We use the notation and factorization of EVENTUAL-UNIQUENESS, writing $h=1/n$, $n=k-1$, $t_i=ih$, $\Psi_\theta=\Phi_\theta^{-1}$. Consider a prescribed path $\theta(h)$ polynomial in $h$, with $\theta(0)=\theta_*$, and
$$
 X_h(t)=t+\sum_{j=1}^m h^j\psi_j(t),\qquad
 \psi_j\in C^\infty[0,1],\qquad \psi_j(0)=\psi_j(1)=0.
$$
Here $X_h$ specifies the cumulative normalized load, not the price. Put
$$
 x_i=X_h(t_i)-X_h(t_i-h),\qquad c_i=\Psi_{\theta(h)}(X_h(t_i)).
$$
For all sufficiently small positive $h$ this is a real mesh in the convex corridor. We claim that its exact value $G_n$, the two parameter derivatives at fixed loads, and the projected load derivatives
$$
 P_n=\nabla_\theta G_n,\qquad
 Z_{n,l}=\partial_{e_l-\bar x}G_n,\qquad
 \bar x=(1/n,\ldots,1/n),                                                 \tag{3}
$$
all have expansions in nonnegative integer powers of $h$ through arbitrary order with next-power remainder. The coefficients for $Z_{n,l}$ are smooth functions of $b=t_l$ and the remainders uniform in $1\le l\le n$. There are no special endpoint corrections outside these smooth coefficient functions.

To obtain the individual derivatives, fix one marked rank $l$ and perturb $x$ by $\tau(e_l-\bar x)$, also allowing $\theta(h)$ to be displaced by a constant vector $\delta$. The displaced cumulative load at a node is exactly
$$
 X_h(t_i)-\tau t_i+\tau\mathbf1_{\{i\ge l\}} .
$$
By EVENTUAL-UNIQUENESS §2 this defines a holomorphic continuation of the fixed-rank formulas for $|\tau|+\|\delta\|<\epsilon_0$, uniformly in $n,l$, since the load perturbation costs at most $2|\tau|$ in the $\ell^1$ norm. In particular we are **not** varying one physical width by a fixed real amount while requiring the resulting mesh still to be increasing.

Use the following two smooth price tracks with $\vartheta=\theta(h)+\delta$:
$$
 r^-(t)=\Psi_{\vartheta}(X_h(t)-\tau t),\qquad
 r^+(t)=\Psi_{\vartheta}(X_h(t)+\tau(1-t)).
$$
For ordinary ranks strictly before or strictly after the mark, the cell has respective endpoints $r^\pm(t_i-h),r^\pm(t_i)$ on a single track. Its width and probability are $h$ times smooth functions with bounded derivatives of every fixed order. At the mark the endpoints are $r^-(b-h),r^+(b)$, so its width need not be $O(h)$. Keep this one row and its contribution to all later rows **exactly**, with no small-width assumption at the mark. All price arguments are in the uniform complex domains of EVENTUAL-UNIQUENESS. For Taylor formulas at the endpoints the smooth input functions can be extended a little beyond their interval, or one can take one-sided jets there. The actual marked inputs always satisfy $h\le b\le1$.

## 2. Quadrature on the ordinary tracks

We detail why the claim in §1 holds for the exact recurrence. Each ordinary-row contribution comes with a probability of the form $h\,u(t_j,h)$. The elementary quadrature fact we need is that the sums
$$
 h\sum_{u<t_j<v}\varphi(t_j)
$$
for grid endpoints $u,v$ with $v-u\ge h$ have expansions starting with $\int_u^v\varphi(t)\,dt$, followed by powers of $h$ with coefficients linear in endpoint derivatives. The error after order $p$ is uniformly $O_p(h^{p+1})$ for families with bounded derivatives through order $p+1$. This is the Euler–Maclaurin formula, or follows directly by Taylor-expanding each cell integral at its right end and applying the same calculation recursively to the sums of derivatives. Include the endpoint $v$ by adding $h\varphi(v)$. The right-closed sum formula applies also to $u=v$, with zero integral and zero endpoint differences. The uniform bounds do not require a positive lower bound on the interval length.

In particular the ordinary contributions in each row use only the following grid intervals:

* A pre-mark row at $t$ sums over $(0,t)$.
* The mark sums over $(0,b)$.
* A post-mark row at $t$ sums over $(0,b)$ and $(b,t)$, plus the single exact mark.
* The high row sums over $(0,b)$ and $(b,1]$, plus the mark.

This includes $l=1$ and $l=n$. For example at $l=n$ the right-closed final interval is empty. The formulas extend smoothly to $b=0,1$ from their respective sides. In applying the open-interval expansion where the model sum has no terms because its endpoints differ by one grid step, both the integral and endpoint corrections must still be kept. We never use an open-interval rule on two coincident grid endpoints.

For a fixed nearby trial target $\alpha$, expand the active equation itself, before taking any root. In the notation of EVENTUAL-UNIQUENESS, a cell row at rank $i$, variable $\zeta$, evaluates at $v=c_i+\Delta_i\zeta$ and has equation
$$
 E_{n,i}(v) B_i(\zeta)=\alpha E_{n,i}(v)-(1-\alpha)m_n+
 \sum_{j<i}u_j(v-c_j) B_j\left(-\frac{v-c_j}{H-c_j}\right).              \tag{4}
$$
Here $H$ is the first component of $\vartheta$ and $B_i$ denotes the discrete prefix, not the continuous first best. The high row uses $v=H$ and all ranks. The scalar $m_n$ and row denominators have the desired expansions immediately by quadrature of the tracks, including the mark separately. Their leading denominators are nonzero uniformly: at $\tau=\delta=0$ these are the positive continuous active $E$ and its high value, and the track expressions vary continuously on compact domains. We work on fixed sufficiently small closed complex parameter disks throughout.

## 3. Coefficient recursion for the row functions

Seek expansions with smooth coefficient functions on the triangles $0\le t\le b\le1$ and $0\le b\le t\le1$ for the two ordinary tracks, a separate sequence of functions of $b,\zeta$ at the mark, and one scalar sequence depending on $b$ at the high row. The coefficients are holomorphic in the auxiliary perturbations and in $\zeta$ on a fixed disk. The following is the triangular order for each coefficient degree $p\ge0$:

1. Solve the pre-mark ordinary equations.
2. Evaluate the marked equation with the pre-mark solution.
3. Solve the post-mark ordinary equations using the first two results.
4. Evaluate the high row.

To justify step 1 or 3, assume all lower-order coefficients already known, with bounded derivatives of each fixed order. Substitute those terms together with an unknown $h^p B_p^\pm(t,\zeta)$ in (4), and use §2. Terms at order $p$ involving the new unknown on its own track can only come from the leading denominator and the leading integral: every quadrature correction, shift of a child argument from its $h=0$ value, or higher-order weight multiplies a further power of $h$. At $h=0$ an ordinary current cell has zero width, so the current evaluation price is independent of $\zeta$. Consequently the equation has the form
$$
 B_p^\pm(t,\zeta)=D_p(t,\zeta)+
 \int_{u}^t K(t,s) B_p^\pm(s,\chi(t,s))\,ds,\qquad
 u=0\ \text{or}\ b,                                                      \tag{5}
$$
where all coefficients may depend on $b,\delta,\tau$. The known term includes all already solved rows of other tracks. The kernel and child argument are smooth, bounded, and **independent of the current** $\zeta$. This is true also of the leading denominator, which has been divided out. For the single marked row its leading width may be nonzero, but that row requires no integral equation with itself.

Subtract (5) at $\zeta=0$ from (5) at arbitrary $\zeta$. The difference is exactly $D_p(t,\zeta)-D_p(t,0)$. Hence one scalar Volterra equation for $B_p^\pm(t,0)$ suffices, with smooth known forcing. Its successive integral iterates are bounded by a constant times $K_0^j(t-u)^j/j!$ with $K_0$ a uniform kernel bound, giving uniqueness and a uniform bound. Smooth dependence on $t,b$ follows by differentiating the integral equation, including the moving lower endpoint in the post-mark case; induction gives bounded derivatives of every fixed order up to the triangle boundaries. Equivalently one can parametrize each iterated integral on the unit ordered simplex. Holomorphic dependence on the auxiliary variables follows by the same convergent iteration. For all child substitutions use the fixed disks of EVENTUAL-UNIQUENESS §2.2: the child argument stays strictly inside the row disk, so Cauchy bounds justify every fixed-order child-argument expansion. All these facts persist at degree zero, when there are no earlier degrees.

For completeness, these are genuine asymptotic expansions, not just formal series. Substitute the truncated coefficient solutions through degree $p$ into every discrete equation (4). Taylor expansion with uniform remainders and the quadrature bound of §2 give row residuals $O_p(h^{p+1})$, uniformly in the mark, current row, disk variable and small complex perturbations. Sums of errors remain of that order since the total absolute weights are bounded. The row-error inequality is exactly the discrete Grönwall inequality of EVENTUAL-UNIQUENESS §2.2 with forcing $O_p(h^{p+1})$, including the possible single larger marked weight. It bounds the actual row errors and the high-row error by $O_p(h^{p+1})$.

The high-row result is affine in $\alpha$. Its slope is bounded away from zero on the chosen disks by EVENTUAL-UNIQUENESS §2.3; equivalently continue the nonzero limiting slope at zero perturbations. Solving the high equation $B_H=1$ therefore preserves expansions to every fixed order. At $\tau=0$ the value is independent of the choice of mark; we may take $b=1$ for this scalar expansion and its parameter derivatives. Cauchy differentiation on the fixed perturbation disks preserves the remainder orders and proves all assertions of §1.

## 4. Killing the stationarity residuals order by order

At the continuous optimum and the uniform mesh, EVENTUAL-UNIQUENESS §3 gives $P_n=O(h)$ and $\max_l|Z_{n,l}|=O(h^2)$. Choose parameter corrections $\theta_j$ and cumulative-load corrections $\psi_j$ successively. Suppose after including orders $1$ through $j-1$ the residuals satisfy
$$
 P_n=h^j p_j+O(h^{j+1}),\qquad
 Z_{n,l}=h^{j+1}z_j(t_l)+O(h^{j+2}).                                    \tag{6}
$$
This holds at $j=1$ by §§1–3. Since $\sum_l Z_{n,l}=0$ exactly, we have $\int_0^1 z_j(t)\,dt=0$ by taking a Riemann limit.

Add $\theta_j h^j$ to the parameter path and $\psi_j h^j$ to the cumulative normalized load. The changes in individual loads are $h^{j+1}\psi_j'(t_i)+O(h^{j+2})$, with exact sum zero. Then the coefficients displayed in (6) change by
$$
 \mathsf M\theta_j,\qquad 2C\,\psi_j'(t_l),                               \tag{7}
$$
respectively. We justify that there are no missing cross terms. For $g_\theta+C_\theta\sum x_i^2$ this follows directly: $x_i=h+O(h^2)$, $\sum x_i^2=O(h)$, and the projected derivative equals $2C_\theta(x_l-h)$. In particular the perturbation of $C_\theta$ enters the projected equation only at order $h^{j+2}$. For the factored remainder of EVENTUAL-UNIQUENESS (3), each coefficient changes by $O(h^j)$, as does its directional derivative in any direction of bounded $\ell^1$ cost, by uniform Cauchy bounds and the perturbation's total cost $O(h^j)$. Each weight in the sums has relative change $O(h^j)$ since $x_i=h+O(h^2)$. The sum of the absolute weights is $O(h^2)$. The absolute sum of derivatives of the weights in direction $e_l-\bar x$ is also $O(h^2)$, and the sum of the absolute changes of those derivatives is $O(h^{j+2})$ by applying the same relative estimate term by term to the differentiated monomials. Thus the changes of either remainder gradient are $O(h^{j+2})$.

Since $\mathsf M$ is invertible and $C>0$, choose
$$
 \theta_j=-\mathsf M^{-1}p_j,\qquad
 \psi_j(t)=-\frac1{2C}\int_0^t z_j(s)\,ds .
$$
This satisfies both endpoint constraints and annihilates both leading residuals. The resulting path is still of the prescribed smooth form; applying §§1–3 again gives (6) with $j$ increased by one. In this induction a smooth coefficient forced to vanish on a sequence of refining grids with uniform next-power bound vanishes identically: take grid points tending to each fixed $t\in[0,1]$. This also proves compatibility of the coefficients as additional orders are computed.

## 5. From the trial paths to the exact optimum

After corrections through order $m$, the projected gradient has Euclidean norm
$$
 O(h^{m+1})+O(\sqrt n\,h^{m+2})=O(h^{m+1}).
$$
The trial point and the global minimizing point lie in (1) of EVENTUAL-UNIQUENESS for all sufficiently large $n$, with the latter an interior stationary point. Uniform strong convexity bounds their distance by a fixed multiple of the trial gradient norm and the value gap by a fixed multiple of its square. Hence the trial value expansions are expansions of the true optimum to any prescribed order by taking $m$ large enough. In particular the parameters have the full expansion with coefficients $\theta_j$ and, uniformly in $l$,
$$
 \sum_{i\le l} x_i^{\rm opt}
   = t_l+\sum_{j=1}^p h^j\psi_j(t_l)+O_p(h^{p+1}).
$$
For the latter statement use corrections through $m=p+1$, since taking partial sums costs at most $\sqrt n$ times the Euclidean error. Individual optimal loads have the corresponding smooth expansions by comparing with a trial one or more orders further. The leading parameter vector is $\theta_1=-\mathsf M^{-1}\nabla C_{\theta_*}$ as in EVENTUAL-UNIQUENESS. The price nodes themselves follow by the smooth inverse $\Psi_\theta$.

Finally $h=1/(k-1)$ has its usual expansion in $1/k$; substitution proves (1). To obtain (2), use (1) through degree $r+2$, so the individual remainders are $O_r(k^{-r-3})$ even before cancellation. For the first-order term the alternating difference of $1/k$ is $r!/[k(k+1)\cdots(k+r)]$. The corresponding difference of $1/k^2$ is its negative derivative in $k$, with leading term $(r+1)!/k^{r+2}$. Higher powers contribute only $O_r(k^{-r-3})$, giving (2).

No computation of the higher coefficients is required for the fixed-order sign statement. The argument uses the true missed-price recursion and existing asymptotic localization, not a forced-posting surrogate or any fixed-small-support certificate.
