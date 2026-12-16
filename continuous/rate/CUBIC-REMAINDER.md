# Cubic-order remainder, sharp marginal error and uniform mesh control

This is a quantitative refinement of [SECOND-ORDER](SECOND-ORDER.md). We use all notation and parameter regularity from that note. The proof estimates **average** rather than maximum load errors. It needs no extra numerical input and does not identify a third-order coefficient.

Let
$$
 D_*=D_{\theta_*}-\tfrac12 b_*^{\mathsf T}\mathsf M^{-1}b_*,
 \qquad z_*=-\mathsf M^{-1}b_*,
 \qquad n=k-1 .
$$
In the same adverse-tie, unrestricted finite-seller problem,
$$
 \boxed{\displaystyle
 \gamma_{n+1}=\Gamma+\frac Cn+\frac{D_*}{n^2}+O(n^{-3}),\qquad
 \gamma_k-\gamma_{k+1}=\frac{C}{k^2}+O(k^{-3}).}            \tag{A}
$$
Equivalently the coefficient of $1/k^2$ in $\gamma_k$ is $C+D_*$. In particular both the $O(k^{-5/2})$ marginal remainder of MARGINAL and the $o(k^{-2})$ value remainder of SECOND-ORDER can be strengthened. For every normalized attaining seller,
$$
 \theta_n=\theta_*+z_*/n+O(n^{-3/2}),\qquad
 V_n:=\sum_i(\nu_i-I_{\theta_n}/n)^2=O(n^{-3}).              \tag{B}
$$
In particular the normalized root-mean-square error of the $n$ cell loads is $O(1/n)$, the maximum error $O(1/\sqrt n)$, and the normalized empirical CDF of the positive seller nodes has sup-norm discrepancy $O(1/n)$ from the limiting optimal point-placement CDF.

## 1. A mesh-dependent error bound

Fix converging parameters $\theta$ and a sequence of meshes satisfying SECOND-ORDER (3). All constants are uniform. Suppress the subscript $\theta$ on $I,q,B,d,\ldots$ and put
$$
 V=\sum_i(\nu_i-I/n)^2,\qquad
 \sigma=\frac1n+\sqrt{nV},\qquad e_i=|n\Delta_i-d(c_i)| .
$$
The letter $e_i$ is a scalar width error, not the prefix difference $e$ of SECOND-ORDER. Then $\sigma=o(1)$, $h=O(1/n)$, $e_i=O(1)$ and
$$
 \sum_i\Delta_i e_i=O(\sigma).
$$
Indeed $e_i\le c(n|\nu_i-I/n|+1/n)$ by the Lipschitz and positive bounds on $q$, and $\sum_i|\nu_i-I/n|\le\sqrt{n V}$. Consequently for either $j=1$ or 2 and any uniformly bounded Lipschitz integrand $\phi$,
$$
 \sum_i\Delta_i(n\Delta_i)^j\phi(c_i)
     =\int_a^1 d(s)^j\phi(s)\,ds+O(\sigma).                  \tag{C}
$$
This holds also for sums over initial complete cells compared with the integral up to a moving endpoint: the partial cell costs $O(h)$ and all other estimates use only the absolute errors. The same reasoning applies to integrands with a uniformly bounded Lipschitz constant on their relevant subinterval.

We claim the following uniform form of SECOND-ORDER (14):
$$
 \rho_n=g_\theta+\frac{C_\theta}{n}+\frac{V}{2B_\theta}
             +\frac{D_\theta}{n^2}+O(\sigma/n^2).            \tag{D}
$$
Here are the error details, referring to the numbered equations of SECOND-ORDER.

1. The scaled errors in (9) are $O(\sigma)$ by (C). The full-cell Taylor remainders total $O(n\sum\Delta_i^3)=O(1/n)$ at that scale; partial cells cost $O(nh^2)=O(1/n)$. The error in (10) is $O(\sigma/n^2)$ by (C) with $j=2$ and the fourth-order Taylor bounds. The denominator error in $\widetilde B_n=B+\mathcal B_1/n+O(\sigma/n)$ follows from (9).
2. The known first-order expansion with the variance retained gives $n(\rho_n-g)-C_\theta=O(nV+1/n)=O(\sigma)$, since $nV=o(1)$. Thus $\|ne-Y\|_\infty=O(\sigma)$ by the same inverse estimate before (11).
3. The error in (11) now has the **cellwise** bound $O(\sigma+e_i)$ on cell $i$, a.e. Indeed the partial-cell contribution $n(F_n-F)=-P\alpha+O(e_i+1/n)$ has this bound by Taylor expansion; likewise for the partial term in the differentiated kernel. Every complete-cell sum there has uniform error $O(\sigma)$ by (C). Terms involving $ne$ rather than the smooth limiting function have error $O(\sigma)$ in sup norm by step 2, and all $ne'$ terms multiplied by $t_i'=O(h)$ are uniformly $O(h)$. This is an averaged error estimate; the individual $e_i$ are not required to be $O(\sigma)$.
4. Integration as in (12) gives a per-cell error $O((\sigma+e_i)\Delta_i/n)$. In (13) the kernel comparison therefore has total error bounded at that **scaled** level by
$$
 C_0 n\sum_i\Delta_i^2(\sigma+e_i)=O(\sigma)
$$
using $n\Delta_i=O(1)$ and the average estimate above. The Taylor and quadrature errors there are $O(1/n)+O(\sigma)$ by (C). The diagonal multiplication term has error $O(\sigma)$ by steps 1 and 2. This justifies (13) with $O(\sigma)$ in place of $o(1)$.
5. Inverting $\widetilde B_n$ in (8) contributes in particular a cross term $O(V/n)=O(\sigma/n^2)$ because $nV=O(\sigma)$. All remaining terms are $O(\sigma/n^2)$ or smaller at the unscaled level, proving (D).

## 2. Absorbing the variance term

At the optimizing mesh, $z_n=n(\theta_n-\theta_*)$ is bounded by MARGINAL. The functions $g,C_\theta,D_\theta$ have bounded derivatives through orders three, two and one respectively in the neighborhood under consideration. This follows from the same smooth positive-denominator systems and rescaled integral equations as in SECOND-ORDER §1. In particular (4) there for $Y$ has smooth coefficients and data on the active interval after rescaling, and its right endpoint extension to $H$ is explicit from that interval. Therefore (15) there holds with $O(\sigma)$ instead of $o(1)$, leaving the variance coefficient $1/(2B_{\theta_n})$ unchanged.

For the competing equal-load mesh at $\theta_*+z_*/n$, the variance is zero and $\sigma=1/n$. Compare its value against the optimum and complete the square. Uniform positive bounds on $1/B$ and the positive-definite Hessian give
$$
 \|z_n-z_*\|^2+n^2V_n\le c_1(1/n+\sqrt{nV_n}).
$$
For any fixed $\epsilon>0$,
$$
 \sqrt{nV_n}=\frac{n\sqrt{V_n}}{\sqrt n}
 \le \epsilon n^2 V_n+\frac{1}{4\epsilon n}.
$$
Choosing $\epsilon$ small enough absorbs the variance term, proving (B). In particular $\sigma=O(1/n)$ at the optimum, and the quadratic and variance penalties in the scaled expansion are both $O(1/n)$. Substitution gives the value statement of (A). Subtract at consecutive support counts; the explicit $D_*/n^2$ term has difference $O(n^{-3})$ and each unexpanded remainder is itself $O(n^{-3})$. This proves the marginal estimate in (A). It does **not** identify a coefficient for $k^{-3}$ in that marginal estimate.

## 3. Uniform node consequences

The mean square of $n\nu_i/I-1$ equals $nV_n/I^2=O(n^{-2})$ and its maximum absolute value is at most $n\sqrt{V_n}/I=O(n^{-1/2})$. For cumulative load discrepancies,
$$
 \max_j\left|\sum_{i\le j}\nu_i/I-j/n\right|
 \le \frac{\sqrt{nV_n}}I=O(1/n).
$$
The mesh empirical CDF differs from the normalized continuous load CDF at the same parameters by at most this bound plus $1/n$ between nodes. The limiting load CDF differs by $O(\|\theta_n-\theta_*\|)=O(1/n)$, uniformly after constant extension across the slightly shifted endpoints, using bounded densities and parameter regularity. The node CDF uses **equal weights per node**, not the seller probabilities. These statements are uniform over choices of attaining sellers by the sequential arguments of the preceding notes.
