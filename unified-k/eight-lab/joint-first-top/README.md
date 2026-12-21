# Joint first/highest-hazard convexity in an activated ordered eight-cost diagonal

**Regional convexity theorem.** Fix the middle five hazards \(v=(v_1,\ldots,v_5)\) with \(0<v_1\le\cdots\le v_5<1\) and fix \(R=r+a_1\). Write \(u=a_1\), \(b=a_7\), \(p=\sum v_j\), \(L=p+b\), \(A=L+u\), \(r=R-u\), \(Q=\prod_j(1-v_j)^{-1}\), and \(K=204903/45097\). The true normalized comparison residual \(F=C+dH-KG\) is strictly convex in \((u,b)\) on the following candidate chamber whenever it is nonempty:
\[
\begin{gathered}
0<u\le v_1,\quad v_5\le b\le3/10,\quad u\ge A/40,\quad
177/512\le A\le403/512,\\
19/1000\le r\le15/64,\qquad d\le Kr.
\end{gathered}
\]
Take \(C=(1+r)Q/[(1-u)(1-b)]\) and \(d=C-1-R-L\). The hypotheses are necessary at a hypothetical sub-milestone global equal-profit diagonal minimum, using the [scalar domain, DIAG_STATIONARY §10](../DIAG_STATIONARY.md#10-scalar-restrictions-using-the-tree-flow), [interior attainment and strict activation](../../../continuous/rate/FAMILY-INTERIOR.md), and the separately audited [first-hazard floor and strict adjacent ordering prerequisites](../ordered-face-a40/README.md). The proof below actually uses only the weaker scalar consequences \(5u\le p\le5b\), \(u\le b\). No assumption \(F\le0\) is used to prove Hessian positivity.

**Consequence.** For fixed \(v,R\) with nonempty feasible chamber, the residual attains a unique constrained minimum in \((u,b)\). Any value below the milestone inside that chamber is detected by this minimum. An empty chamber supplies no candidate. The minimum may occur on the boundary. Thus to exclude hypothetical global sub-milestone minimizing diagonals it suffices to bound a projected residual in the five middle hazards and \(R\). This is a six-coordinate reduction, not coverage of those six coordinates, not an unrestricted lower bound on \(\gamma_8\), and not a claim that every minimizer for every arbitrary prefix is interior.

## 1. Insertion formulas

Use [FAMILY-INTERIOR §2](../../../continuous/rate/FAMILY-INTERIOR.md#2-a-first-hazard-direction-keeping-the-suffix-fixed). Before inserting \(u\) the suffix \((v,b)\) is at fixed scale \(R\). For each suffix node \(i\), including its root, write \(\ell_i=1-h_i\), \(c_i=w_i\ell_i\) in the notation of that reference. The root has \(\ell=c=1\). For nonroot nodes \(0\le\ell_i\le L\): indeed its normalized gain-coordinate \(b_i\) is \(\ell_i\) plus nonnegative outgoing unweighted gains, while \(b_i\le L\). In the suffix, the old nonroot node denominators \(R+b_i\) are independent of the highest hazard \(b\). All existing node weights are independent of \(b\), and the new highest root branch weights are proportional to \(b\), by direct tree recursion. The normalization of its unit incoming gain is \(1/(R+p)\) and every descendant's price and gain coordinates are independent of \(b\).

Denote the suffix weights and gain by \(H_s(b),G_s(b)\). They are affine in \(b\); set \(h=H_s'(b)\ge1/(R+p)\). The inserted first-hazard formulas give
\[
H=H_s(b)+u\sum_i\frac{c_i}{R-u\ell_i},\qquad
G=G_s(b)+u\left[1+\sum_{i\ne0}c_i\right].
\]
In addition, the conservation identity from [the ordered-face proof](../ordered-face-a40/README.md) gives
\[
e=\sum_{i\ne0}c_i=L-RH_s(b),\qquad e_b=1-Rh,\qquad 0\le e_b\le \frac p{R+p}.
\]
Since the new highest branch coefficients are nonnegative and linear, \(e_b\ge0\). In particular, \(h\le1/R\). Thus \(H\) is affine in \(b\), \(G\) is affine in each variable separately, and \(G_{ub}=e_b\) exactly.

Let \(H_{\rm lo}\) be the scalar lower envelope below, and \(e_{\rm hi}\) an upper bound on \(e\). Put \(X=R-uL>0\), since \(L<1\). The bounds used for the Hessian are
\[
\begin{gathered}
H\ge H_{\rm lo},\quad
H_u\ge h_u=R/r^2,\quad
H_u\le \bar h_u=R/r^2+e_{\rm hi}R/X^2,\quad H_{uu}\ge 2R/r^3,\\
H_b\ge h_b=1/(R+p),\quad
H_b\le \bar h_b=1/R+u\,\bar e_b/X,\quad
0\le H_{ub}\le e_b R/X^2,\qquad \bar e_b=p/(R+p).
\end{gathered}
\]
These follow term by term from the nonnegative insertion representation, \(R-u\ell_i\ge X\) except at the first leaf arising from the old root, and \(h\in[1/(R+p),1/R]\). For \(H_s\) take the larger of the root-weight lower estimate in [the A/40 floor proof](../ordered-face-a40/README.md) at \((L,R,6)\) and that estimate at \((p,R,5)\) plus \(b/(R+p)\). That is \(h_s\) in the code. Then \(H_{\rm lo}=h_s+u/r\) and \(e_{\rm hi}=(L-Rh_s)^+\).

## 2. Hessian envelopes

Here all derivatives fix \(R,v,K\). We have
\[
C_u=\frac{RQ}{(1-u)^2(1-b)},\quad
C_{uu}=\frac{2C_u}{1-u},\quad
C_b=\frac C{1-b},\quad C_{bb}=\frac{2C}{(1-b)^2},\quad C_{ub}=\frac{C_u}{1-b};
\]
and \(d_u=C_u\), \(d_b=C_b-1\), \(d_{uu}=C_{uu}\), \(d_{bb}=C_{bb}\), \(d_{ub}=C_{ub}\). The diagonal Hessian entries satisfy
\[
F_{uu}=C_{uu}(1+H)+2C_u H_u+dH_{uu},\qquad
F_{bb}=C_{bb}(1+H)+2(C_b-1)H_b.
\]
The exact cross entry is
\[
F_{ub}=C_{ub}(1+H)+C_u H_b+(C_b-1)H_u+d H_{ub}-K e_b.
\]
Consequently \(F_{ub}\ge-K\bar e_b\). For an upper bound we may use
\[
F_{ub}\le C_{ub}(1+H)+C_u\bar h_b+(C_b-1)\bar h_u+(Kr\,R/X^2-K)^+\bar e_b.
\]
Here \(C_b>1\) and \(d>0\) on the model domain. All upper and lower bounds in these formulas can be taken using exact interval arithmetic over \(r,u,b,p,Q\).

A key detail avoids needing an upper bound on \(H\), or a nonconvex small-residual hypothesis. Put \(x=1+H\), and denote affine lower bounds for \(F_{uu},F_{bb}\) by \(\mathcal A_1x+\mathcal A_0\) and \(\mathcal B_1x+\mathcal B_0\), with positive slopes and nonnegative intercepts from the just displayed bounds. Write the nonnegative affine upper cross bound as \(\mathcal C_1x+\mathcal C_0\). Check that the polynomial
\[
P(x)=(\mathcal A_1x+\mathcal A_0)(\mathcal B_1x+\mathcal B_0)-(\mathcal C_1x+\mathcal C_0)^2
\]
is positive at \(x_0=1+H_{\rm lo}\), with \(P'(x_0)\ge0\) and nonnegative quadratic coefficient. Then it is positive for every \(x\ge x_0\). The lower negative-cross alternative is checked independently by \((\mathcal A_1x_0+\mathcal A_0)(\mathcal B_1x_0+\mathcal B_0)>(K\bar e_b)^2\). Thus the actual Hessian has positive determinant and diagonal entries.

Preserve the common \(Q\) term in the quadratic coefficient because \(C,C_u,C_{ub}\) are proportional to the same \(Q\). Its exact form is
\[
C_{uu}C_{bb}-C_{ub}^2=\frac{C_u}{(1-b)^2}\left[\frac{4C}{1-u}-C_u\right]>0.
\]
The actual C++ arithmetic uses the even smaller expression with \(2C_u\) in place of \(C_u\) in the bracket, which gives a valid lower bound on the exact coefficient and only weakens the sign test. For the first coarse branch, enclose each of the coefficients of the *true* determinant envelope independently, bounding the linear and constant coefficients by directed comparisons, and bounding the exactly factored quadratic coefficient from below. Bounds on its evaluation remain valid even when different true coefficient extrema occur at different \(Q\). If that fails, the checker splits the allowable common \(Q\) interval into eight closed subslabs and repeats sign tests on each actual parameter subdomain. The A/B/C envelopes then use the same enclosing interval of \(Q\) in each evaluation; they do not assume independent \(Q\) values for individual terms. In both branches the polynomial tested is a lower bound, coefficient by coefficient on \(x\ge x_0>0\).

## 3. Exact domain and replay

By AM–GM and activation, inverse survival of the five middle hazards lies between
\[
(1-p/5)^{-5}\le Q\le (1+r+A+Kr)(1-u)(1-b)/(1+r).
\]
The proof uses no restriction on the return value \(F\) beyond activation; the upper bound comes from \(C=1+r+A+d\). Use the scalar ranges \(r\in[19/1000,15/64]\), \(u\in[177/20480,403/3584]\), \(b\in[177/3584,3/10]\), \(p\in[0,403/512]\) from \(A/40\le u\le A/7\le b\). Subdivide axis boxes, excluding only the impossible linear domain points or violations of the lower bound on \(d\) or empty \(Q\) domains. For remaining boxes, verify strict Hessian positivity through the previous polynomial tests. The integer program uses outward rounding on a \(2^{-42}\) grid. An overflow interval or unresolved sign forces subdivision. The failure guard rejects incomplete validation and diagnostic floats never control a proof branch.

Replay from this directory:

~~~sh
g++ -std=c++17 -O3 verify_joint_first_top.cpp -o verify_joint_first_top
./verify_joint_first_top
python3 -B verify_joint_first_top_identities.py
# Full independent interval replay; slower than C++
python3 -B verify_joint_first_top_dyadic.py
~~~

The separate standard-library regression expands the full tree with exact bivariate Taylor arithmetic at 80 qualifying points, without using the analytic envelopes to compute derivatives. It is a regression check, not a substitute for the cover. Observed C++ counts: 6,688 linear exclusions, 7,705 activation exclusions, 61,189 certified positive leaves, 75,581 internal splits, maximum depth 24. See [the independent audit](AUDIT.md) for proof checks and replay scope.

## 4. Convexity and the reduction's precise reach

For fixed \(R,v\) the linear inequalities stated at the beginning define a bounded intersection of half-spaces (allowing an empty or lower-dimensional set). The activation condition is \(C-(1+R+p+b)\le K(R-u)\). The Hessian of \(C\) has positive diagonal entries and positive determinant by the exact algebra shown above (without any interval calculation), so \(C-(1+R+p+b)-K(R-u)\) is convex. Intersect its closed sublevel with the linear region to get a convex closed region, compact under the explicit bounds. If it is nonempty, strict Hessian positivity on its segments gives strict convexity and uniqueness of the attained minimum of \(F\). This reduces the number of outer coordinates by two. It does not claim that the full joint residual is convex in the other coordinates or that eliminating \(u,b\) supplies a polynomial certificate without a new outer cover. A hypothetical sub-milestone diagonal optimum is contained in this very region by the known strict activation, strict order, near-face floor, and scalar domain results, so it cannot escape this minimization restriction. Each nonempty chamber is minimized at the fixed comparison odds in the theorem; the statement does not identify the minimizer of the odds \(B/L\) for a different comparison threshold.
