# Seven-hazard Taylor tube, certified for every radius

The true eight-cost equal-profit diagonal welfare ratio strictly exceeds \(204903/250000=0.819612\) for every \(r>0\) whenever the seven hazards are at sup-norm distance at most \(1/5000\) from this closed segment:
\[
 \begin{aligned}
 c &= (476,\ 598,\ 692,\ 761,\ 813,\ 858,\ 898)/10^4,\\
 b &= (4628405,\ 5774758,\ 6655780,\ 7304271,\ 7801693,\ 8212345,\ 11112145)/10^8,\\
 a(\theta)&=(1-\theta)c+\theta b,\qquad 0\le\theta\le1.
 \end{aligned}
\]
These are the rounded center and mixed probe hazard vectors of [the baseline eight-cost lab](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/README.md). Its all-scale segment tube used width \(1/100000\); the new width along the entire segment is 20 times larger. This is not a cover outside this tube, an assertion about arbitrary sellers, or a lower bound for all \(\gamma_8\). The test is at the fixed comparison odds \(K=204903/45097\), and does not need hazard ordering or strict activation.

## Eliminate radius before checking the box

Use \(Q=1/q\), \(A=\sum_i a_i\), \(d_0=Q-1-A\), and the scaled fixed-comparison residual \(D_K(r)\) from [TRUE-RADIAL §4](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/TRUE-RADIAL.md#4-the-level-crossing-and-a-unique-minimizer). For each hazard rectangle select one exact dyadic anchor \(r_0>0\). Set \(D=D_K(r_0)\), \(B=D_K'(r_0)\). Compute bounds \(Q\ge q_{\rm lo}>0,\ |B|\le b_{\rm hi}<q_{\rm lo}\), and a uniform upper pole cutoff \(t\). The simple cutoff \(d_0/(Q-1)=1-A/(Q-1)\) from TRUE-RADIAL suffices. It is increasing in \(Q>1\) and decreasing in \(A>0\), so \(t\) is computed at upper \(Q\) and lower \(A\). It bounds all coordinates of positive-residue poles, even though it need not separate every positive pole from every negative pole.

The radial envelope is valid because \(S=Q-B\ge q_{\rm lo}-b_{\rm hi}>0\). For completeness, TRUE-RADIAL gives \(D_K\) a linear part with slope \(Q\) and simple poles with positive residues at smaller pole coordinates than the negative ones. Set \(\Delta=r-r_0\) and let \(p_+\) be the greatest positive-residue pole coordinate. The exact reciprocal remainder at a pole \(p\) is \(\Delta^2/[(r_0+p)^2(r+p)]\). For a positive residue the factor \(1/(r+p)\) is at least \(1/(r+p_+)\); for a negative one it is at most that, reversing upon multiplication. Their sum thus bounds the remainder below by \(S\Delta^2/(r+p_+)\) with \(S=\sum_p C_p/(r_0+p)^2\). Since \(S>0\), replacing \(p_+\) by \(t\ge p_+\) is conservative. With \(X=r+t>0\) and \(X_0=r_0+t\), this lower envelope is \(D-X_0(Q+S)+QX+SX_0^2/X\), whose infimum over \(X>0\) is \(D-X_0(\sqrt{Q}-\sqrt S)^2\). Rationalizing the square gives
\[
  \inf_{r>0}D_K(r)
  \ge D-\frac{(r_0+t)B^2}{(\sqrt Q+\sqrt S)^2}
  \ge D-\kappa B^2,\qquad
  \kappa=\frac{r_0+t}{4(q_{\rm lo}-b_{\rm hi})}.
\]
For the second inequality use \(\sqrt Q,\sqrt S\ge\sqrt{q_{\rm lo}-b_{\rm hi}}\). Every actual denominator is strictly positive. Outward rounding increases \(\kappa\) before evaluating the last expression. A key detail is to leave \(B^2\) inside the Taylor polynomial with \(D\), rather than deducting a uniform worst-case derivative loss at every point of the rectangle.

## Exact Taylor model and sign test

For each dyadic \(\theta\) interval, form an outward Cartesian hull of its full hazard tube. Parameterize that rectangle by seven normalized coordinates \(z_i\in[-1,1]\) with exact dyadic midpoint and an outward half-width. This can enlarge the rectangle by at most one grid quantum. The checker verifies that the enlarged rectangle is entirely in \((0,1)^7\) and computes its bounds on \(Q\) and \(t\) on that same enlarged rectangle.

Evaluate the actual threshold tree with \(r\) as a first-order dual variable and each dual component stored as a degree-two Taylor polynomial in \(z\) with interval coefficients and an absolute uniform remainder. For a unit incoming gain at coordinate \(p_j+t'\), the initial contributions are \(1\) and \(1/(r+p_j+t')\) to \(G,H\). For each earlier rank \(k\le j\) the normalized outgoing gain is \(a_k[1-(P_j/P_k)(1-t')]\), its transmission multiplies the incoming gain by this quantity divided by the **parent** denominator, and the child has prefix \(k-1\) and local coordinate \(a_k(P_j/P_k)(1-t')\). This is precisely the rank recursion in TRUE-RADIAL; the root branches are \(a_i\) times the unit at prefix \(i-1\) and local coordinate zero. In the code the first root weight \(a_1/r\) is omitted from \(H\) and added back in factored form \((Q-1)a_1+d_0a_1/r\) to reduce cancellation. Parent subtree summations retain every algebraic edge; a zero gain multiplies its subtree by zero.

For a model \(a=L_0+L_1+L_2+e\), \(|e|\le g\), store the sums of absolute coefficients of the three polynomial degrees as \(n_j\). Products use the ordinary exact coefficients through degree two and put every higher-degree product and each error product into the remainder. For a reciprocal let \(u=a-L_0\), \(|u|\le X=n_1+n_2+g<L_0\). The exact identity
\[
 (L_0+u)^{-1}=L_0^{-1}-uL_0^{-2}+u^2 L_0^{-3}
                 -u^3/[L_0^3(L_0+u)]
\]
bounds its remainder, after keeping \(-L_1L_0^{-2}-L_2L_0^{-2}+L_1^2L_0^{-3}\), by
\[
 \frac{g}{L_0^2}+\frac{(n_2+g)(2n_1+n_2+g)}{L_0^3}
 +\frac{X^3}{L_0^3(L_0-X)}.
\]
Apply outward interval arithmetic to coefficients and take upper endpoints in the bound. The dual reciprocal then uses \((1/a)'=-a'/a^2\). This supplies certified models of \(D,B\), and hence \(D-\kappa B^2\).

The checker first uses the absolute polynomial norm; the second test lowers each mixed term by \(-|h_{ij}|(z_i^2+z_j^2)/2\), using the upper absolute coefficient and \(2|z_i z_j|\le z_i^2+z_j^2\). Using the lower diagonal coefficient \(c\) and upper gradient magnitude \(b\ge0\), independently minimize \(cs^2-bs\) for \(0\le s=|z_i|\le1\), either at the interior vertex when \(0\le b<2c\) and \(c>0\), or at \(s=1\). The third test replaces the interval Hessian by its dyadic midpoint matrix minus the diagonal matrix of entrywise absolute-error row sums. Since \(2|z_i z_j|\le z_i^2+z_j^2\), this matrix gives a valid quadratic lower comparison. The gradient is replaced by its midpoint, subtracting its error sum from the constant. Positive pivots and outward rational completion of squares give a lower bound for the resulting quadratic on all of \(\mathbb R^7\), which is conservative for the cube. Each alternative is a sufficient sign test; a failed bound splits the \(\theta\) interval, not the economic domain silently.

## Replay

```sh
g++ -std=c++17 -O3 verify_radial_taylor_tube.cpp -o verify_radial_taylor_tube
./verify_radial_taylor_tube
```

The checker uses directed integer arithmetic on a \(2^{-42}\) grid, with checked wide intermediates. The anchor bisection only proposes rational reference points; the proof does not assume those points are stationary or that the heuristic brackets an optimum. For every leaf the selected anchor is positive. The verified \(\theta\) intervals are \([0,1/8]\), \([1/8,1/4]\), \([1/4,1/2]\), and \([1/2,1]\), with binary cover count four leaves, three splits, depth three (all guarded). This covers all hazard points in the specified tube and all positive scales without gridding the radial coordinate. No separate diagonal stationary localization is needed for this tube.
