# A compatible two-hazard projection in the true staircase family

## Statement and scope

Let the first and highest positive hazards be \(u,b\), and fix all middle hazards \(v_j\) and the tilted scale \(R=r+u\). Put \(p=\sum_jv_j,\ L=p+b,\ A=u+L\), and
\[
Q=\prod_j(1-v_j)^{-1},\qquad C=\frac{(1+r)Q}{(1-u)(1-b)},\quad d=C-1-R-p-b.
\]
The physical comparison objective is \(F_K=C+dH-KG\). In either of the following count-independent or nine-cost chambers, for **every fixed \(0<K\le K_c\)** the Hessian of \(F_K\) in \((u,b)\) at fixed \((v,R)\) strictly exceeds \(2 I_2\) as a quadratic form, on the section additionally cut by activation \(d\le Kr\).

| Chamber | \(K_c\) | Sum/radius bounds | Other bounds |
| --- | ---: | --- | --- |
| Any finite hazard count with at least two endpoint hazards | \(101/25\) | \(53/128\le A\le207/256,\ 1/40\le r\le23/128\) | \(0\le u\le v_1\le\cdots\le v_j\le b\le1/4\) (if no middle hazards, \(u\le b\)) |
| Eight hazards (nine seller support points) | \(44814591370690667/10^{16}\) | \(9/25\le A\le79/100,\ 1/50\le r\le113/500,\ r\ge3A^2/20\) | same rank order, \(u\ge A/50,\ b\le3/10\) |

Both sections are compact convex (if nonempty), so each section minimum is unique for each admissible \(K\), and every interior zero of the two partial derivatives is that minimum. The domain bounds hold at own odds for the [explicit large-\(k\) minimizing diagonals](https://github.com/Nara3544/bellam-three-cost-welfare/blob/3f97c645a1c61f7659348f592d623806ba9c412f/continuous/general-adjacent/effective-order/README.md) and the [nine-cost minimizing diagonal](https://github.com/Nara3544/bellam-three-cost-welfare/blob/effdbccd7b8d0dafa39746ad0fa9db693990e5d7/unified-k/nine-lab/ordered-candidate/README.md) with its [extra radius bound](https://github.com/Nara3544/bellam-three-cost-welfare/blob/6ad45c6e3a1de5afcff76f1ed47303bb2372ab78/unified-k/nine-lab/first-stationary-moment/NINE_FIRST_STATIONARY_MOMENT.md). In fact the Hessian checker for the first chamber uses only \(u\le b\) rather than middle rank ordering; the rest is useful to formulate the minimizing section.

This is an exact **two-coordinate comparison reduction**, not the global coverage of the remaining coordinates, nor a new exact nine-cost value or an unrestricted seller reduction. It does not assume that an individual section minimizes in its interior. Nor does it assert convexity if one fixes physical \(r\) instead of \(R\).

## 1. Suffix affine structure and derivative bounds

By the [all-finite analytic insertion identities](https://github.com/Nara3544/bellam-three-cost-welfare/blob/2a187ace971bd6d3530deda7e7f321972a25805d/continuous/first-projection/FIRST_PROJECTION.md),
\[
 H=H_s(b)+u\sum_i\frac{c_i}{R-u\ell_i},\qquad
 G=G_s(b)+u[1+e_s],\qquad e_s=L-RH_s(b).
\]
Here \(c_i=w_i\ell_i\) with suffix weights \(w_i\) and \(\ell_i=1-h_i\). The suffix root gives \(c_{\rm root}=\ell_{\rm root}=1\), every other \(\ell_i\le L\), and \(\sum_{i\ne{\rm root}}c_i=e_s\). The last identity follows from tree flow: \(R H_s+\sum_i w_i b_i=G_s\) on nonroot nodes, and \(b_i=\ell_i+\) total outgoing gain, whose nonroot weighted sum is \(G_s-L\). Thus it is \(L-RH_s\) rather than \(G_s-L-RH_s\).

At fixed \(R\) and middle hazards all suffix contributions are affine in \(b\): the last root branch has incoming numerator \(b\), denominator \(R+p\), and its descendants do not depend on \(b\). Other branches do not change. If \(h=H_s'(b)\) then
\[
 1/(R+p)\le h\le1/R,\qquad 0\le e_b:=e_s'(b)=1-Rh\le p/(R+p).
\]
The upper \(h\) bound follows from the nonnegative coefficient of \(b\) in the nonroot sum \(e_s=\sum_{i\ne\rm root}c_i\); the lower bound retains the top root child alone. Let \(X=R-uL>0\). The nonnegative exact derivative bounds are
\[
 H_u\in[R/r^2,\ R/r^2+e_sR/X^2],\quad H_{uu}\ge2R/r^3,
\quad H_b\in[(R+p)^{-1},R^{-1}+u e_b/X],\quad 0\le H_{ub}\le e_bR/X^2 .
\]
All terms differentiating with respect to \(u\) hold the same \(R\) fixed. The root leaf is \(u/r\), and \(H\ge H_s+u/r\).

For a set of root edges of total hazard \(Z\), the left-rectangle lower bound on their weights has the exact directed eight-midpoint bound
\[
 H_{\mathrm{roots}}\ge\int_0^Z\frac{dt}{R+t}\ge\frac{Z}{8}\sum_{i=0}^{7}\frac1{R+Z(2i+1)/16}.
\]
With exactly \(m\) positive ranks we can also add \(Z^2/[2m(R+Z)^2]\), from the interval-by-interval left-integral surplus \(\sum_j a_j^2/[2(R+Z)^2]\) and Cauchy–Schwarz. Both lower bounds are nondecreasing in \(Z\) for the integral part and nonincreasing in \(R\); the bonus is safely enclosed by its lower numerator and upper denominator. Use the maximum of the whole suffix estimate at \(Z=L\) and the middle estimate at \(Z=p\), adding \(b/(R+p)\) to the latter. Only nonnegative contributions were omitted.

## 2. Uniform Hessian certificate in four scalars

The exact entries have the formulas
\[
\begin{aligned}
 F_{uu}&=C_{uu}(1+H)+2C_uH_u+dH_{uu},\\
 F_{bb}&=C_{bb}(1+H)+2(C_b-1)H_b,\\
 F_{ub}&=C_{ub}(1+H)+C_uH_b+(C_b-1)H_u+dH_{ub}-Ke_b.
\end{aligned}
\]
Here \(C_u=RQ/[(1-u)^2(1-b)]\), \(C_{uu}=2C_u/(1-u)\), \(C_b=C/(1-b)\), \(C_{bb}=2C/(1-b)^2\), and \(C_{ub}=C_u/(1-b)\). In particular \(C_b-1>0\) on the physical region. The common \(Q\) factor gives
\[
 C_{uu}C_{bb}-C_{ub}^2
  =\frac{C_u}{(1-b)^2}\left(\frac{4C}{1-u}-C_u\right)>0.
\]
The code uses the smaller valid expression subtracting one extra \(C_u\) inside the bracket.

Put \(y=1+H\). After subtracting 2 from both Hessian diagonals, use the preceding bounds to lower-bound them by \(A_u y+B_u\), \(A_b y+B_b\), respectively. The retained leaf tests ensure that each is positive, including its positive slope. For the mixed entry use \(-K_c p/(R+p)\le F_{ub}\le A_{ub}y+B_{ub}\), with \(A_{ub}, B_{ub}\ge0\). In the upper mixed constant the only signed coupling is bounded by
\[
 dH_{ub}-Ke_b
 \le K (rR/X^2-1)^+e_b
 \le (K_crR/X^2-K_c)^+\,\frac p{R+p}.
\]
This is why a checker with fixed upper cap applies to **every** smaller positive \(K\) on its own activation domain. No claim of fixed-cap stationarity is needed. Use products of the positive diagonal lower bounds in the determinant. The constant negative mixed alternative is excluded by checking at the lower bound \(y_0\) for \(y\), where the product is smallest. For the positive alternative, the determinant lower bound is a quadratic in \(y\); we certify positivity and nonnegative derivative at \(y_0\) and a nonnegative leading coefficient. Factoring its common \(Q\)-dependent leading coefficient as above avoids pretending the leading product and mixed square take independently adverse endpoints. Lower and upper bounds for the constant and linear terms may be independent. If the coarse interval test fails, the source tries eight closed subdivisions in \(Q\).

The root rectangle variables are \((r,u,b,p)\). Activation provides the upper product bound
\[
 Q\le\frac{(1+r+A+K_c r)(1-u)(1-b)}{1+r}.
\]
For the count-free code \(Q\ge\exp(p)\) by the product of reciprocals, with a degree-nine positive lower Taylor sum at the lower \(p\) endpoint. The nine-cost code instead uses \(Q\ge(1-p/6)^{-6}\) and \(6u\le p\le6b\). Its initial tighter \(u\le79/800,\ b\ge9/200\) follow from the eight-rank order and its sum bounds; no such count masks appear in the uniform source. Both cover all closed-child subdivisions and fail closed, including on unresolved denominator or nonpositive pivots.

## 3. Consequences of the common lower Hessian bound

At fixed \((v,R)\) the physical, rank, sum and radius box constraints are affine in \((u,b)\). In nine costs the extra radial moment is the convex sublevel \(3(u+p+b)^2/20-(R-u)\le0\). Also \(d-Kr=C-1-R-p-b-K(R-u)\) is convex in these two variables: the exact Hessian of \(C\) has positive diagonal entries and positive determinant by the displayed formula. The intersection is therefore convex. The count-free argument needs no variance or first-rank floor.

On each nonempty section let \(z=(u,b)\), and take any feasible anchor \(z_0\). Integrating the lower Hessian bound along its segment to \(z\) gives the two-variable completion
\[
 F_K(z)\ge F_K(z_0)+\nabla F_K(z_0)\cdot(z-z_0)+\|z-z_0\|_2^2
 \ge F_K(z_0)-\|\nabla F_K(z_0)\|_2^2/4.
\]
Likewise a stationary interior point, if one exists, is within \(\|\nabla F_K(z_0)\|_2/2\) of an admissible anchor. These bounds require a feasible anchor or a separate enclosure of the whole connecting convex section. A generic arbitrary midpoint outside activation is not justified by the checker. No global exterior proof is inferred from the projection alone.

## 4. Count-independent monotone tilted partial derivatives

There is a separate analytic consequence, requiring neither activation nor the interval covers above. For any finite middle prefix, throughout the physical chart
\[
 0\le u,b<1,\qquad r=R-u>0,\qquad 0<K\le2+2\sqrt2
\]
both first derivatives \(F_u,F_b\) strictly increase in **both** tilted variables. Thus a physical rectangular box, at fixed \(R,v\), has componentwise lower derivative bounds at its lower/lower corner and upper bounds at its upper/upper corner. No ordering of intermediate hazards is needed; \(u,b\) refer to the first and last positions, whether ordered or not. In particular this permits derivative anchors outside activation, not outside the physical chart.

Indeed, all subtree coefficients are nonnegative, \(d\ge0\), and \(C_u,C_b-1,H_u,H_{uu}\) are positive. \(H_b\) is positive as the top branch's addition, and \(H\) is affine in \(b\), so both pure second derivatives are strictly positive from §2. For the mixed derivative, retain \(C_{ub}(1+H)>0\), drop \(dH_{ub}\ge0\), and use
\[
 C_b-1 \ge r+p,\quad H_u\ge R/r^2,\quad
 C_u\ge R,\quad H_b\ge1/(R+p),\quad e_b\le p/(R+p).
\]
The first inequality holds since \((1+r)Q/[(1-u)(1-b)^2]-1\ge(1+r)(1+p)-1\ge r+p\). Therefore
\[
  F_{ub}>(r+p)\frac R{r^2}+\frac{R-Kp}{R+p}.
\]
At fixed \(r,p\) the right-hand expression increases in \(R\ge r\), because its last term has derivative \((K+1)p/(R+p)^2\). Evaluating at \(R=r\) and writing \(z=p/r\) gives
\[
 \frac{z^2+(2-K)z+2}{1+z}\ge0.
\]
This is immediate for \(K\le2\), and for \(2<K\le2+2\sqrt2\) follows by completing the square. The omitted \(C_{ub}(1+H)\) makes the mixed entry strictly positive even at the cap and at the quadratic's critical root.

For this analytic step the coarse bound \(X=R-uL\) from the compact chambers is not needed; no denominator can vanish anywhere in the physical rectangle, since every \(\ell_i\le1\) and \(R-u\ell_i\ge R-u>0\). A rectangular corner check involving an uncertain tilted-scale interval must hold \(R\) fixed within each comparison and guarantee \(R-u_{\rm corner}>0\); simply varying \(u\) while fixing physical \(r\) does not have this mixed-monotonicity implication. The two-dimensional completion of §3 is a different statement and still uses its feasible-segment assumptions.

## Replay

Build the two standalone C++17 sources with compiler support for signed 128-bit intermediates. Both use checked signed dyadic intervals on grid \(2^{-42}\), not floating-point evidence. Expected tuples (geometry exclusions, activation exclusions, Hessian-positive leaves, splits, maximum visited depth):
\[
\begin{array}{ll}
\texttt{verify\_uniform\_joint\_first\_top.cpp}:&(16524,25835,196568,238926,25),\\
\texttt{verify\_nine\_joint\_first\_top.cpp}:&(13018,4358,92483,109858,24).
\end{array}
\]
The reported leaf count equals one more than the split count in each replay. Both numerical assertions and denominators fail closed.
