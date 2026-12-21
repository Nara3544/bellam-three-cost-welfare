# Quantitative curvature for the fixed-survival top split

The same domain and function as [TOP_MERGE_CURVATURE.md](TOP_MERGE_CURVATURE.md) admit the uniform, exact bound \(F''(u)>7/5\). The only change is to refine a box until the exact interval lower endpoint of (2) exceeds 1, rather than 0. An independent replay of this refined cover gave 2,704 discarded boxes, 19,135 positive boxes and 21,838 splits. The smallest accepted lower endpoint was \(281555188066611/281474976710656>1\). Every eligible parent point is in one retained child until it is certified or validly discarded, as in the original checker.

In (1), the sign-determined term is nonnegative, and the remaining terms are bounded below by \(-v''\) times the interval-tested expression in (2). Since \(v\le 3/10\) and \(0<u\le v\), \(-v''=2(1-v)/(1-u)^2\ge7/5\). Multiplying proves the bound on the whole section, including the derivative of its rational continuation at endpoints.

If \(x,y\) are in the same section, then
\[
F(y)\ge F(x)+F'(x)(y-x)+\frac{7}{10}(y-x)^2 .
\]
For the unique constrained section minimizer \(u_*\), monotonicity of \(F'\) and the endpoint first-order condition give
\[
|x-u_*|\le\frac{5}{7}|F'(x)|.
\]
Alternatively, for any feasible \(x\), minimizing the quadratic lower model over the feasible interval gives a rigorous lower bound on the minimized residual. Minimizing it over the entire real line gives the simpler lower bound
\[
\min F \ge F(x)-\frac{5}{14}[F'(x)]^2.
\]
These are certification aids for a **fixed** section; they do not provide a uniform lower bound on the residual itself across remaining parameters.

Replay: python3 -B verify_top_merge_modulus.py, with its exact integer arithmetic and assertions enabled.
