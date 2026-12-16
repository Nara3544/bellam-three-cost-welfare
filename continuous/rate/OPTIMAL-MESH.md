# The asymptotic mesh of every finite-support extremizing seller

This conclusion strengthens the interpretation of the already proved first-order error; it does not determine the exact values at intermediate support counts, a second-order coefficient, or a maximum cell length of order \(1/n\).

Use the hypotheses of [the unrestricted rate](LIMIT.md), [eventual staircase rigidity](THEOREM.md), and the [uniform staircase expansion](ER-MESH.md). Let \(n=k-1\). Choose any attaining \(k\)-cost seller in the adverse-tie true-welfare model. Scale its top to \(T=1\). For all sufficiently large \(k\), its staircase parameters are \(\theta_n=(H_n,a_n)\), with mesh
\[
 a_n=c_{0,n}<c_{1,n}<\cdots<c_{n,n}=1 .
\]
Here \(c_{0,n}\) is the switch, not the seller's zero-cost atom. The parameters converge to the unique continuous minimizer \(\theta_*=(H_*,a_*)\), and the largest cell width tends to zero by the cited convergence and eventual rigidity. Let \(g(\theta)\) be the continuous staircase family's ratio, \(B_\theta\) its unnormalized first best, and \(A_\theta(s)>0\) the coefficient of ER-MESH, continuously also at the two endpoints. Write
\[
 q_\theta(s)=\sqrt{A_\theta(s)},\quad I_\theta=\int_{a_\theta}^{1}q_\theta(s)\,ds,\quad
 \nu_{i,n}=\int_{c_{i-1,n}}^{c_{i,n}}q_{\theta_n}(s)\,ds.
\]
Then the following limits hold for every such sequence of attaining sellers:
\[
 \boxed{\frac1n\sum_{i=1}^{n}
     \left(\frac{n\nu_{i,n}}{I_{\theta_n}}-1\right)^2\to0},
 \qquad n\,[g(\theta_n)-\Gamma]\to0 .                     \tag{1}
\]
In particular the empirical CDF of the \(n\) positive seller nodes (each counted with weight \(1/n\), not their actual probability weights) converges uniformly to the continuous CDF with density \(q_{\theta_*}(s)/I_{\theta_*}\) on \((a_*,1)\). More precisely, it is uniformly within a quantity tending to zero of \(I_{\theta_n}^{-1}\int_{a_n}^s q_{\theta_n}\), with both expressions extended by endpoint constants. This conclusion concerns node placement, not the price-mass distribution.

## Proof

Put \(\Delta_i=c_{i,n}-c_{i-1,n}\), \(h_n=\max_i\Delta_i\), and \(\eta_n=\sum_i\Delta_i^2\). ER-MESH gives, uniformly in the now-established neighborhood of the continuous minimizer,
\[
 \gamma_{n+1}
 =g(\theta_n)+\frac{1}{2B_{\theta_n}}\sum_i
  A_{\theta_n}(c_{i,n})\Delta_i^2+O(h_n\eta_n).
\]
The staircase seller attains its own optimal ratio as it is globally attaining; this formula concerns that actual fixed-seller ratio. In this neighborhood \(A_\theta\) is bounded below by a positive constant and \(B_\theta>0\) is bounded above. Since \(h_n\to0\), \(g(\theta_n)\ge\Gamma\), and \(\gamma_{n+1}-\Gamma=O(1/n)\), the expansion implies \(\eta_n=O(1/n)\). In particular the remainder is \(o(1/n)\). The uniform Lipschitz bound on \(q_\theta\) gives \(\nu_{i,n}^2=A_{\theta_n}(c_{i,n})\Delta_i^2+O(\Delta_i^3)\); the total change is again \(O(h_n\eta_n)\).

Now \(\sum_i\nu_{i,n}=I_{\theta_n}\) exactly. Rearranging the expansion,
\[
 n(\gamma_{n+1}-\Gamma)-\frac{I_{\theta_n}^2}{2B_{\theta_n}}
   = n[g(\theta_n)-\Gamma]
      +\frac{n}{2B_{\theta_n}}\sum_i(\nu_{i,n}-I_{\theta_n}/n)^2
      +o(1).
\]
The left hand side tends to zero by the unrestricted matching coefficient and parameter convergence, because \(n/(n+1)\to1\). Both explicit terms on the right are nonnegative and the coefficients \(B_{\theta_n},I_{\theta_n}\) are bounded positively. This proves (1).

At mesh endpoints the cumulative normalized discrepancy is at most
\[
 \max_{0\le j\le n}\left|\frac{j}{n}-\frac{1}{I_{\theta_n}}
           \sum_{i\le j}\nu_{i,n}\right|
 \le \sqrt{\frac1n\sum_i
           (n\nu_{i,n}/I_{\theta_n}-1)^2}=o(1),
\]
by Cauchy--Schwarz. Between endpoints the discrepancy of the empirical step CDF and the continuous target is bounded by the maximum endpoint discrepancy plus \(1/n\). The convergence of \(\theta_n\) and uniform boundedness and continuity of the extended coefficient imply uniform convergence of the normalized target CDF to its limiting one.

Every step applied to an arbitrary sequence of optimum sellers, so the conclusion is uniform over the set of attaining sellers for each \(k\): otherwise choose a violating sequence. No numerical coefficient evaluation is needed. The physically meaningful statement that remains open here is stronger regularity or uniqueness of the finite optimal mesh; mean-square equidistribution permits a vanishing fraction of atypical cells.

## Two quantitative consequences of the little-o limit

The maximum cell width satisfies \(h_n=o(n^{-1/2})\). Indeed (1) yields \(\sum_i(\nu_{i,n}-I_{\theta_n}/n)^2=o(1/n)\), which bounds the square of every summand uniformly. Thus \(\max_i\nu_{i,n}\le I_{\theta_n}/n+o(n^{-1/2})\), and \(q_\theta\) is uniformly bounded away from zero on its moving interval. This is not a bound of order \(1/n\).

The continuous staircase parameters also satisfy \(\|\theta_n-\theta_*\|=o(n^{-1/2})\). Use the certified local Hessian bound of [the continuous family optimization §4](../global/FAMILY.md) in its smooth coordinates \(y=(b,h)\). With \(A_*=\Gamma/(1-\Gamma)\) and the continuous family's normalized retained welfare \(N\) and lost gains \(U\), one has \(F_{A_*}=N-A_*U=(N+U)(g-\Gamma)/(1-\Gamma)\). At the unique interior optimum \(y_*\), \(F_{A_*}=0\) and its gradient vanishes. Throughout its verified local box, \(\nabla^2F_{A_*}\succ I\), hence \(F_{A_*}(y)\ge\|y-y_*\|^2/2\). Since \(N+U\) is uniformly bounded there and the smooth inverse map \(y\mapsto(H,a)\) is locally Lipschitz, \(g(\theta_n)-\Gamma=o(1/n)\) from (1) gives the claimed physical-parameter rate. These statements are uniform over attaining sellers by the same sequential argument.


## Same-parameter comparison: O(1/n) maximal cell and quantitative equidistribution

The previous little-o estimates are not sharp as orders. Fix the continuous staircase parameters \(\theta_n\) of an exact optimal finite seller. At those same parameters take the valid \(n\)-cell staircase with all cell loads exactly \(I_{\theta_n}/n\); monotonicity of the strictly positive continuous density gives unique cut points. Its maximal cell width is \(O(1/n)\) and sum of squared widths is \(O(1/n)\), uniformly in this neighborhood. The uniform ER-MESH expansion written in load form applies to **both** meshes and includes their respective exact fixed-seller welfare guarantees. Global attainment for the original finite mesh implies its guarantee is no larger than the comparison guarantee. Subtracting the identical base \(g(\theta_n)+I_{\theta_n}^2/(2nB_{\theta_n})\) gives
\[
 V_n:=\sum_i(\nu_{i,n}-I_{\theta_n}/n)^2
 \ \le\ C(h_n\eta_n+n^{-2})\ \le\ C'(h_n/n+n^{-2}).
\]
The last step uses the already established \(\eta_n=O(1/n)\). Since \(\inf q_\theta\ge c>0\), a longest cell has \(c h_n\le I_{\theta_n}/n+\sqrt{V_n}\). Writing \(z=n h_n\) and bounding \(I_{\theta_n}\le M\) gives \(cz\le M+\sqrt{C'(z+1)}\), which forces \(z\) bounded uniformly. Thus
\[
 h_n=O(n^{-1}),\qquad V_n=O(n^{-2}),\qquad
 \frac1n\sum_i(n\nu_{i,n}/I_{\theta_n}-1)^2=O(n^{-1}).
\]
The same Cauchy--Schwarz estimate in the main proof gives empirical equal-count CDF discrepancy \(O(n^{-1/2})\), relative to the target density at the attained continuous parameters. This does not force every cell's relative load to converge individually, nor a uniform positive lower bound on widths. All constants can be chosen on the fixed ER-MESH parameter neighborhood; no computable global support threshold is obtained.


For the limiting-density version of the CDF discrepancy the parameter-Lipschitz dependence can be made explicit. On the positive interval write \(s=a+(1-a)y\), \(0\le y\le1\), and
\[
 E(s)=pa+(H-1)\log\frac{H-a}{H-s},\qquad f(s)=\frac{H-1}{(H-s)^2},\qquad p=\frac{H-1}{H-a}.
\]
On a closed, sufficiently small physical parameter box all denominators \(H-s,E(s)\) are uniformly positive, and these formulas and their derivatives in the parameters are bounded. The first-order systems for \(w,w'\) in POSTING and for \(N,E^2N'\) from ER-MESH have smoothly parameter-dependent bounded coefficients and initial or terminal data. The continuous ratio \(g\) is smooth by FAMILY's exact formulas. Subtracting the systems and applying Grönwall gives uniform Lipschitz dependence of \(w,w',N,N'\) under the fixed \(y\) coordinate. The low density \(wf/E\) and integral formulas for \(D,J,Z_2,B\) preserve the same Lipschitz dependence; \(\sqrt A\) does so by strict positivity. Normalization by \(I\) and change of a moving interval's endpoints also preserve uniform Lipschitz dependence of the extended target CDF, because the densities are bounded. The \(o(n^{-1/2})\) parameter rate already proved therefore implies the same \(O(n^{-1/2})\) rate when the reference is the limiting density.
