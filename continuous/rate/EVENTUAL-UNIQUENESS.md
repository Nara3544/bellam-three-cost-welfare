# Eventual uniqueness of the normalized finite optimizer

**Statement.** In the adverse-tie, unrestricted-buyer problem of [THEOREM](THEOREM.md), for all sufficiently large $k$ the attaining seller is unique up to a common positive change of scale. The adverse attaining pair is then unique up to that same scaling. No effective lower threshold on $k$ is asserted.

The new argument uses analytic continuation of a **fixed-rank triangular recurrence**, not analytic continuation of inequalities about bids or a complex-valued running maximum. It proves strict convexity on a set already known to contain every optimizer. Besides uniqueness, it gives a rapidly convergent approximation in the large-$k$ regime.

## 1. Normalized loads and the claims

Use [ER-MESH](ER-MESH.md), [FAMILY](../global/FAMILY.md), [MARGINAL](MARGINAL.md) and the eventual staircase theorem. Set $n=k-1$, normalize the largest seller cost to 1 and write $\theta=(H,a)$, with minimizing continuous parameter $\theta_*$. Use
$$
 q_\theta(s)=\sqrt{A_\theta(s)},\quad
 I_\theta=\int_a^1q_\theta,\quad
 \Phi_\theta(s)=I_\theta^{-1}\int_a^s q_\theta,\qquad
 C_\theta=\frac{I_\theta^2}{2B_\theta}.
$$
Here $A_\theta,B_\theta$ are the positive quantities of ER-MESH. The mesh coordinates are
$$
 x_i=\Phi_\theta(c_i)-\Phi_\theta(c_{i-1}),\qquad
 c_i=\Phi_\theta^{-1}\Big(\sum_{j\le i}x_j\Big),\quad
 c_0=a,\quad c_n=1,\quad \bar x_i=1/n .
$$
The cost at zero is separate; $a$ is not a seller atom. Write $G_n(\theta,x)$ for the exact infimum over buyers at the staircase seller with these parameters and nodes. By ER-MESH §§2–3 it is the unique nearby root of the true raw-prefix equation on all sufficiently fine real meshes in a fixed small parameter neighborhood. All derivatives in $x$ are along $\sum_i x_i=1$.

We prove that on the convex corridor
$$
 \|\theta-\theta_*\|<r,\qquad 0<x_i<2/n,\qquad \sum_i x_i=1                \tag{1}
$$
for some fixed $r>0$ and large $n$, the exact objective $G_n$ has Hessian bounded below by a fixed positive multiple of the identity in Euclidean norm. By MARGINAL every global optimizer is strictly inside (1), so there can only be one. We will also obtain
$$
 \max_i|x_i-1/n|=O(n^{-2}),\qquad
 \theta_n=\theta_*+z_*/n+O(n^{-2}),\quad
 z_*=-\mathsf M^{-1}\nabla C_{\theta_*},\quad
 \mathsf M=\nabla^2g_{\theta_*}.                                        \tag{2}
$$
Here $g_\theta$ is the continuous family ratio. The matrix $\mathsf M$ is positive definite by FAMILY and the nonsingular parameter change at its stationary point.

The leading value expansion alone cannot be differentiated to get these results. We give a more structured remainder with coefficient bounds stable under complex perturbations.

## 2. Analytic factorization of the remainder

For real meshes in (1),
$$
 \boxed{\displaystyle
 G_n(\theta,x)=g_\theta+C_\theta\sum_i x_i^2+
 \sum_i x_i^3 U_i(\theta,x)+
 \sum_{i,j} x_i^2x_j^2 V_{ij}(\theta,x).}                                \tag{3}
$$
Every coefficient $U_i,V_{ij}$ has a holomorphic extension of uniformly bounded absolute value to
$$
 \|\delta\theta\|+\sum_i|\delta x_i|<\epsilon,\qquad \sum_i\delta x_i=0     \tag{4}
$$
about each point of (1), for an $\epsilon>0$ independent of $n,i,j$ and the point. The coefficients need not be identical from one cell to the next.

### 2.1. Domains for continuation

All continuous price functions used below are analytic with uniformly bounded extensions to a fixed complex tube around the active interval, including the active-side germs at both ends. For instance $F=(H-1)/(H-s)$, $E=ap+(H-1)\log((H-a)/(H-s))$, $p=F(a)$; the continuous ratio and buyer mass follow from the analytic FAMILY formulas. The active prefix $N=N_{g_\theta}$ and its counterpart $N_t$ at a nearby trial target $t$ follow from the analytic equations $(E^2N_t')'=tE f$ with $f=F'$ and the explicit data at $a$. For the buyer functions one may use the analytic linear systems in [DISPLACEMENT](DISPLACEMENT.md) §1 or the integrals of ER-MESH. In particular the low density $w f/E$, $J$ and $A$ are analytic. All assertions here follow on shrinking the neighborhood by compactness of the active interval, absence of zero denominators, and positivity of $A$ there. Values at the separate high atom use their own formulas, never continuation of the active density through 1.

The inverse price map $\Phi_\theta^{-1}$ also extends to a fixed tube around $[0,1]$: its active derivative is nonzero, and the local inverses about the real interval agree on overlaps by uniqueness. Equivalently continue the inverse by its analytic ODE with derivative $I_\theta/q_\theta$. For (4) the complex partial sums of the loads stay within $\epsilon$ of their real values. Taking $\epsilon$ small enough, the polygonal cells stay in a fixed thinner convex tube (the Minkowski sum of a real interval and a disk), and
$$
 \Delta_i=c_i-c_{i-1}=x_i d_i,\qquad
 \sum_i|\Delta_i|\le K,\qquad
 \max_i|\Delta_i|\le K(2/n+\epsilon),                                   \tag{5}
$$
where $d_i$ is a bounded holomorphic divided difference of the inverse map. Constants such as $K$ are independent of the number of cells. Integrals on complex cells are simply parametrized line integrals; in particular a sum of integrals of bounded functions is bounded by a constant times $\sum|\Delta_i|$. We use only analytic formulas agreeing with the objective on the real corridor, not any ordering of the complex nodes.

For a compact notation write $\mathcal S$ for an expression of the form $\sum_j\Delta_j^2 B_j$ with each $B_j$ bounded and holomorphic on the specified domains. Different occurrences need not represent the same function. Such expressions are closed under bounded multipliers and sums with weights $O(|\Delta_i|)$, since one can collect the coefficients and apply (5). They have size $O(\eta)$ with $\eta=\sum_j|\Delta_j|^2$. In particular $\eta$ can be made uniformly small by (5).

### 2.2. A fixed-rank comparison with bounded coefficients

Use $v=c_i+\Delta_i\zeta$ on cell $i$, taking $|\zeta|\le R$ for a fixed large $R>2$. For the high type use $v=H$ separately, treating it as a last row. In a cell row retain exactly the ranks $j<i$; in the high row retain all ranks. For every retained edge evaluate the child in row $j$ at
$$
 \zeta_j(v)=-\frac{v-c_j}{H-c_j},\qquad
 t_j(v)=c_j+\Delta_j\zeta_j(v).                                         \tag{6}
$$
Use $R$ greater than four times a uniform bound on $|(v-c_j)/(H-c_j)|$ when $v,c_j$ are in the fixed enlarged active price tube, also including the separate case $v=H$. This bound is finite since $|H-c_j|$ stays bounded below. Then shrink $\epsilon$ and increase $n$ so each disk of radius $R|\Delta_i|$ about $c_i$ stays in that tube. We get $|\zeta_j(v)|\le R/2$ uniformly. Throughout, $E(v)$ uses the analytic active-side formula on these disks and its separate value $E(H)=H-m$ in the high row. For real $v$ in a physical cell this is precisely ER-MESH (6). At the high atom $\zeta_j=-1$; evaluating the endpoint in the chosen row gives the correct continuous prefix.

Put $u_j=F(c_j)-F(c_{j-1})=O(|\Delta_j|)$ and
$$
 E_{n,i}(v)=pv+\sum_{j<i}u_j(v-c_j)
$$
with the high-row convention above. Then $E_{n,i}(v)-E(v)=\mathcal S$ and $m_n-m=\mathcal S$. Indeed every complete-cell error is a multiple of $\Delta_j^2$ by integrating $(v-c_j)-(v-s)$ against $f(s)$, and the missing integral on $[c_{i-1},v]$ has two factors of $\Delta_i$. For the high type use $E(H)=H-m$ and $E_n(H)=H-m_n$. Thus the row denominators stay uniformly away from zero.

The fixed-rank recurrence is ER-MESH (7), used now as an analytic formula at the given trial target $t$. Define $e_i(\zeta)=N_{n,t}(v)-N_t(v)$ in a cell and $e_H=N_{n,t}(H)-N_t(H)$ in the last row. It satisfies
$$
 E_{n,i}(v)e_i(\zeta)=
 U_{t,i}(v)+\sum_{j<i}u_j(v-c_j)e_j(\zeta_j(v)),                        \tag{7}
$$
where the smooth residual is
$$
 U_{t,i}=(t-N_t)(E_{n,i}-E)-(1-t)(m_n-m)+(\mathcal T_n-\mathcal T)N_t ,
$$
and $\mathcal T_n,\mathcal T$ are the discrete and continuous gain kernels of ER-MESH (7),(4). Once again $U_{t,i}=\mathcal S$: compare on each complete cell
$$
 u_j(v-c_j)N_t(t_j(v))-\int_{c_{j-1}}^{c_j}(v-s)N_t(s)f(s)\,ds,
$$
which has a factor $\Delta_j$ from integration and another from the analytic divided differences. The missing partial cell has size and factor $\Delta_i^2$. These are actual holomorphic factorizations, using line-segment integrals of derivatives, so they remain regular when a width vanishes.

Apply (7) to each coefficient in $\mathcal S$ separately. Its row bound satisfies $b_i\le K+K\sum_{j<i}|\Delta_j|b_j$, giving $b_i\le K\prod_{j<i}(1+K|\Delta_j|)\le K\exp(K^2)$ by (5), also in the last row. Hence $e_i=\mathcal S$, $e_H=\mathcal S$, with uniform coefficient bounds. The same holds for the derivative with respect to the trial target by affinity or Cauchy's estimate.

We need the following additional cancellation for $|\zeta|\le R/2$:
$$
 e_i(\zeta)-e_i(0)=\Delta_i^2 B_i(\zeta)+\Delta_i\,\mathcal S .             \tag{8}
$$
Here and below every $B_i(\zeta)$ denotes a bounded holomorphic coefficient, not the first best. To see (8), subtract row (7) at the right endpoint. The missing partial-cell residual contributes only a multiple of $\Delta_i^2$. Each complete-cell coefficient in $U_{t,i}$ is analytic in the physical price on a fixed neighborhood of $c_i$ with bounded derivative, so its change gains a factor $\Delta_i$. The same holds for the denominator and the explicit weights after factoring $u_j=\Delta_j$ times a bounded coefficient. Finally the child coefficients are bounded holomorphic functions on $|\zeta_j|\le R$, with bounded derivatives on $|\zeta_j|\le R/2$; the arguments (6) change by $O(\Delta_i)$ with an analytic factor. Sum the latter changes with the $u_j$ weights and use (5). This proves (8) without differentiating across a knot.

### 2.3. Integrating the residual

For the real mesh let $M=\delta_H+Q$ be the continuous buyer in ER-MESH. Use $t=g_\theta$ and $e=e_i$ on the cells. The exact adjoint identity is
$$
 E(H)e_H=\int U_g\,dM-\int (L_n-L)e\,dM,                                \tag{9}
$$
where $L_n=E_n-\mathcal T_n$ and $L=E-\mathcal T$ as operators. This follows from $\int Le\,dM=E(H)e(H)$. We factor the right side using analytic cell integrals; the identity itself is needed only for real meshes.

The smooth residual calculation of ER-MESH §3, with analytic Taylor remainders, gives
$$
 \int U_g\,dM=-\frac12 I_\theta^2\sum_i x_i^2+\sum_i\Delta_i^3 B_i .        \tag{10}
$$
Indeed the posting integral on cell $i$ is the integral of $(F(c_{i-1})-F(s))J(s)$, with leading term $-f(c_i)J(c_i)\Delta_i^2/2$. The missed-price term has leading term $-f(c_i)N'(c_i)Z_2(c_i)\Delta_i^2/(H-c_i)$. Taylor expansion of the latter uses (6) integrated over all later cells and the high atom. Its remaining coefficients are uniformly bounded because the total polygonal length is bounded. Replacing $A(c_i)\Delta_i^2$ by $(\int_{c_{i-1}}^{c_i}q_\theta)^2=I_\theta^2 x_i^2$ costs a further multiple of $\Delta_i^3$.

For the second integral the diagonal multiplication part $(E_n-E)e$ is a product of two $\mathcal S$ expressions summed with bounded total weights. In the kernel part, the contribution for cell $i$ is the difference of
$$
 u_i\int_{(c_i,H]}(v-c_i)e_i(\zeta_i(v))\,dM(v),
 \qquad \int_{c_{i-1}}^{c_i}f(s)w(s)e_i((s-c_i)/\Delta_i)\,ds .
$$
The second integral is parametrized on the fixed unit segment to avoid division by zero when complex widths vanish. The constant $e_i(0)=\mathcal S$ multiplies $u_i w(c_i)-\int_{c_{i-1}}^{c_i}f w$, a bounded analytic multiple of $\Delta_i^2$. The nonconstant part has one more factor $\Delta_i$ from the outer weight times (8). It follows that
$$
 \int (L_n-L)e\,dM=
 \sum_i\Delta_i^3 B_i+\sum_{i,j}\Delta_i^2\Delta_j^2 B_{ij}.              \tag{11}
$$
This use of (8) is essential: the sup-norm estimate $e=\mathcal S$ alone would not suffice.

Finally $E(H)\partial_t N_{n,t}(H)=B_\theta+\mathcal S$ by ER-MESH (5) and (7) above. The reciprocal is bounded on (4) and differs from $1/B_\theta$ by another $\mathcal S$. Solving the affine high-atom root using (9)–(11), and using $\Delta_i=x_i d_i$, proves (3). In taking the reciprocal, its correction times the leading sum of squares has the double-square form; it may simply multiply the remaining bounded coefficients.

## 3. Uniform Hessian and width estimates

Let $\mathcal R$ be the last two sums in (3). For a displacement $(u,v)$ with $\sum_i v_i=0$ normalize $\|u\|^2+\|v\|_2^2=1$. On (1) the absolute sums of the polynomial weights of $\mathcal R$ are $O(n^{-2})$. Their first directional derivatives have absolute sum $O(n^{-3/2})$ and second directional derivatives have absolute sum $O(n^{-1})$. For example $\sum x_i^2|v_i|=O(n^{-3/2})$ by Cauchy–Schwarz, and $\sum x_i v_i^2\le 2/n$; use also $(\sum x_i|v_i|)^2\le\sum x_i^2$. Each coefficient's first and second derivatives are $O(\sqrt n)$ and $O(n)$ by Cauchy on (4), since $\|v\|_1\le\sqrt n$. Thus
$$
 \|\nabla^2\mathcal R\|_{\rm op}=O(1/n).
$$
For the leading objective $g_\theta+C_\theta\sum x_i^2$ the diagonal Hessian blocks are $\nabla^2g_\theta+O(1/n)$ and $2 C_\theta$ times the identity on the tangent hyperplane, and the mixed block has norm $O(1/\sqrt n)$. The positive-definite continuous Hessian and positivity of $C_\theta$ prove uniform strict convexity upon choosing $r$ small and $n$ large.

For a parameter direction or a transfer $v=e_i-e_j$ between two coordinates, (4) gives bounded first derivatives of every coefficient. The sum of absolute first derivatives of the weights in a transfer direction is $O(n^{-2})$. Hence $|\partial_{e_i-e_j}\mathcal R|+\|\nabla_\theta\mathcal R\|=O(n^{-2})$ uniformly. Stationarity now yields
$$
 2 C_\theta(x_i-x_j)=O(n^{-2}),\qquad
 0=\nabla g_\theta+\nabla C_\theta\sum_i x_i^2+O(n^{-2}).
$$
The first estimate and the unit sum give the width conclusion of (2). Since $\sum_i x_i^2=1/n+O(n^{-3})$, using $\theta-\theta_*=O(1/n)$ from MARGINAL in the second estimate proves the other conclusion of (2).

The proof also shows that a stationary point in (1) must be the unique optimum for all sufficiently large $n$. It does not imply a count-independent bound on how large $n$ must be, or global convexity of the objective outside the corridor.

## 4. Adverse buyer and scaling

For completeness, the hypotheses of [UNIQUE-BUYER](UNIQUE-BUYER.md) hold in the eventual corridor at any attaining seller. By ER-MESH §2, at its high root $H$ the actual raw prefix is strictly increasing on $[a,H]$, and is strictly increasing from its activation level $\ell<a$ to $a$ by the clipped zero-atom formula. It agrees with the canonical prefix. For $1<h<H$ the missed sum at the true cutoffs equals
$$
 (1-\gamma_k)h-E_n(h)(1-N_{n,\gamma_k}(h)) < (1-\gamma_k)h
$$
by the raw equation and $E_n(h)=h-m_n$. At $H$ equality holds, and all positive-node profits there are equal and strictly below the zero-node profit by the staircase theorem. For $h>H$ all reserves at or above $a$ below $h$ trade every rank, as in ER-MESH §2, so the missed sum is at most $N_{n,\gamma_k}(a)E_n(h)<(1-\gamma_k)h$. There is exactly one tight high type. Hence the unique seller determines a unique adverse buyer, with exactly $1+2^{k-2}$ values. The assertion about other tie rules in [SHARP-BUYER-SUPPORT](SHARP-BUYER-SUPPORT.md) concerns infima, not uniqueness or attainment for those rules.

The normalized proof gives uniqueness of the whole adverse pair up to simultaneous positive scaling. It uses only asymptotic localization and does not depend on any particular small-$k$ computer-assisted proof.
