# Necessary top-two separation by a four-variable stationary gate

At any hypothetical global minimizing equal-profit **eight-cost diagonal** with welfare strictly below \(\tau_*=204903/250000\), let \(u=a_6\) and \(v=a_7\) be the last two of the seven positive hazards (one-based cost rank). Then
\[
\boxed{\qquad \frac{u^2}{37}<v-u<3u^2. \qquad}\tag{3}
\]
This improves the prior strict ordering at these candidates, cheaply relates the two top hazards without fixing their split, and does not certify the diagonal minimum or any unrestricted value. We use the stationarity equation in [TOP_STATIONARY_GAP_IDENTITY](TOP_STATIONARY_GAP_IDENTITY.md), not a stationary derivative of a residual at comparison odds unequal to the actual odds.

## 1. Inputs and a lower slope at the top split

Put \(K=204903/45097\), \(A=\sum a_j\), \(p=A-u-v\), \(e=r+p\), \(Q=e+u\), \(q=\prod(1-a_j)\), \(C=(1+r)/q\) and \(d=C-1-r-A\). The actual odds \(\kappa\) satisfy \(K_{\min}=907/200\le\kappa<K\) by [baseline diagonal computation A1](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/A1.md); \(D=d/\kappa<r\) by [interior attainment and strict activation](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/continuous/rate/FAMILY-INTERIOR.md). [Scalar localization](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/eight-lab/DIAG_STATIONARY.md#10-scalar-restrictions-using-the-tree-flow) gives \(a_j<3/10\). The [near-face result and its six ordering references](https://github.com/Nara3544/bellam-three-cost-welfare/blob/c7a5292a703db3f4d843e816961a1ff96c8fe70a/unified-k/eight-lab/ordered-face-a40/README.md) give \(a_j>A/40\) and strict sorting. The [shape moment gate](https://github.com/Nara3544/bellam-three-cost-welfare/blob/48b802b8e8bb8541719f46c505505f022da672fd/unified-k/eight-lab/shape-moment/SHAPE_MOMENT_GATE.md) gives \(A\in[7/20,39/50]\), \(r\in[1/50,23/100]\), and \(V=\sum a_i^2-A^2/7\le \min(13/200,A^2/4)\). Finally [first stationary moment](https://github.com/Nara3544/bellam-three-cost-welfare/blob/99154b2113b3379c800c044d0e3b4bf758f95819/unified-k/eight-lab/first-stationary-moment/FIRST_STATIONARY_MOMENT.md) gives \(r\ge3A^2/20\). The coarse \(p\ge A/8\) follows by summing the first-five floors.

We need the normalized left slope at the endpoint of the physical five-prefix sweep, namely \(t=u\), i.e. the sixth cost. In addition to positivity from UNIFORM and ENDPOINT, here
\[
 S=n_5'(u)> 9D/(50Q^2).                                             \tag{4}
\]
Indeed repeat the endpoint covariance/debit estimate of [UNIFORM (1)](https://github.com/Nara3544/bellam-three-cost-welfare/blob/966b7b1ff457a50235b5e0ed1ea742105c612660/unified-k/wave3/teamB_localization/UNIFORM.md), with \(D=d/\kappa\) now normalized without the factor \(x\). Its nonnegative covariance term gives \(Q^2 S\ge D(1-\mathcal D)\), with
\[
 \mathcal D\le\sum_{j=1}^5 a_j(1-\eta_j)(r+A_6) a_j
  \left[\frac{p_{j-1}}{D(r+p_{j-1}+a_j\eta_j)}
       +\frac{1}{(r+p_{j-1}+a_j\eta_j)^2}\right],
 \quad \eta_j=P_6/P_j,\quad A_6=p+u.
\]
The earlier derivative bounds are just the baseline UNIFORM theorem (its cap \(91/20\) is valid here), independently of the stronger debit at this endpoint.

As in UNIFORM select the index maximizing the factor after \(a_j(1-\eta_j)\), equivalently \(a_j\) times the bracket, set \(b_0=p_{j-1}\), \(a=a_j\), \(B=b_0+a-\log\eta_j\), \(t=a/B\), \(z=b_0/B\). Then \(A_6\le B\). For the lower \(B\) bound, \(v^2\le\sum a_i^2\le11A^2/28\) gives \(v<9A/14\) and \(B\ge A-v> (5/14) A\ge1/8\). For the upper, \(-\log(1-h)-h\le h^2/[2(1-h)]\le3h/14\) for \(0\le h\le3/10\). Thus \(B\le(17/14)A_6\le(17/14)(6/7)(39/50)<7/8\), using \(v\ge A/7\). Also \(t+z\le1\), \(7/800\le Bt\le3/10\), and either \(z=0\) or \(Bz\ge7/800\).

Using \(1-\eta_j\le\sum_{\ell=j+1}^6 a_\ell\), the total weight \(\sum_{j\le5}a_j(1-\eta_j)\) is at most \(\sum_{i<j\le6}a_i a_j\). Twice this pair sum is at most
\[
 B^2\,\omega(t),\qquad \omega(t)=1-t^2-(1-t)^2/5.                   \tag{5}
\]
Use \(\sum_{i\ne j}a_i^2\ge(A_6-a)^2/5\) and the fact that \(x^2-a^2-(x-a)^2/5\) has derivative \((8x+2a)/5>0\) for \(x\ge a>0\); substitute \(x=B\) **after** grouping. The checker uses only this bound and does not split earlier and later square sums.

Put \(c=\exp(B(1-t))/(1-Bt)-1\) and \(R=(c-B)/[B^2(91/20-c)]\). Prefix survival and activation give \(c<91/20\), \(r\ge B^2R\), and \(D\ge B^2R\), as in the baseline: \(d\ge (1+r)c-B\) and \(d<\kappa r\) imply \(r\ge(c-B)/(\kappa-c)\); then \(D=d/\kappa\ge(c-B)/(\kappa-c)\). Replacing \(\kappa\) by \(91/20\) gives the weaker bounds just stated. Using (5) and \(a_j(1-\eta_j)\) as the weights, the same decreasing-ratio argument of UNIFORM bounds the debit above by
\[
 \tfrac12\omega(t)tB^2(1+BR)
 \left[\frac1{(BR+z+t\eta_j)^2}+\frac{z}{R(BR+z+t\eta_j)}\right].
\]
Here \(z+t\eta_j\le1\), so the \((1+BR)\)-to-denominator ratios decrease in \(BR\); \(1/R\) also decreases. The Fraction checker bounds \(R\) below and \(\eta_j=\exp[-B(1-t-z)]\) below exactly as UNIFORM and bounds \(\omega\) termwise on each box. A box with \(Bz<7/800\) is valid only on its \(z=0\) face if it contains that face. Closed subdivision over the three scalar variables verifies \(\mathcal D<41/50\), yielding (4). 

## 2. Four-variable cover used by the gap constraints

Input variables are only \(A,r,u,v\). A candidate's five lower hazards enter only through their sum \(p\); all proofs below hold without finding their distribution. Let \(P_2\) denote any lower bound for the actual sum of squares, for example
\[
 P_2=\max\{A^2/7,\;u^2+v^2+p^2/5\}.
\]
Strong elementary bounds are
\[
\begin{split}
 c_2&=(A^2+P_2)/2+A^3/6+AP_2/2+A^4/24,\\
 d&\ge \delta_\ell:=\max\{c_2+r(A+c_2),\ (1+r)[((1-u)(1-v)(1-p/5)^5)^{-1}-1]-A\}.
\end{split}
\]
Indeed \(\log(1/q)\ge A+P_2/2\) and multiplying the nonnegative Taylor lower bounds for \(e^A\) and \(e^{P_2/2}\) keeps just these terms; the second bound is AM–GM on the five prefix survivals. Use the proved G upper \(g\) (minimum of finite squared-hazard and trapezoid bounds) and root H lower \(h_0\) of SHAPE_MOMENT_GATE. The amplitude, order, moment, activation and clearance box exclusions use only necessary conditions already established. In particular the H term in the clearance test uses \(h_0+(g-A)/(r+A)\) **after** the directed aggregate substitution, not an isolated pointwise H lower.

For the **lower separation**, let \(X=9\delta_\ell/(50KQ^2)\) using (4). The normalized denominator in (1) is \(W=S+[n(u)+H/\kappa]/(1-u)\). The positive-branch recursion bounds
\[
 n(u)\le\min\{1+p,\ 1-\delta_\ell/(KQ)+[pu+(p^2-p^2/5)/2]/Q\}.
\]
For \(H\), \(H\le G/r\le g/r\). Alternatively bound the five prefix root weights by the trapezoid upper of \(\int_0^p ds/(r+s)\) plus \(u[1/r-1/(r+p)]\). Indeed \(0\le\sum a_j f(p_{j-1})-\int f\le\sum a_j[f(p_{j-1})-f(p_j)]\le u[f(0)-f(p)]\) for decreasing \(f(s)=1/(r+s)\). The trivial \(p/r\) is another valid prefix upper. Add \(u/(r+p)+v/(r+p+u)\) for the two top root weights and \((g-A)/r\) for all other gains. Use the minimum of these full H upper bounds \(h^+\). When interval evaluating the trapezoid-plus-endpoint-gap both are increasing in \(p\) and decreasing in \(r\); evaluating at the upper \(p\) and lower \(r\) is valid. Let \(n^+\) denote the displayed raw upper. Monotonicity in \(S>0\) gives
\[
 \frac{E_5(0,u)}{W}
 \ \ge\ \frac{X}{e[X+(n^++h^+/K_{\min})/(1-u)]}.                      \tag{6}
\]
The code compares the positive cross-multiplied form to the target, so no interval division by that denominator is needed.

For the **upper separation**, use \(\bar D=\min(r,[(1+r)([(1-u)(1-v)(1-p)]^{-1}-1)-A]/K_{\min})\); survival \(\prod_{1}^5(1-a_i)\ge1-p\) makes this an upper bound for actual \(D\). Also \(n(u)\ge(p+u)/Q\), \(H\ge h_0\), and \(S\le (p+\bar D/Q)/Q=Y\). Set \(W_0=[(p+u)/Q+h_0/K]/(1-u)\). Write \(J(t)=(e+t)n(t)\) and \(M\ge-J''(t)\) uniformly on \(0\le t\le u\). As in ENDPOINT,
\[
 h(t)=(e+t)^2 n'(t),\quad h'(t)=(e+t)J''(t),\quad 
 E_5(0,u)=\frac{n'(u)}{e}+\frac{1}{eu^2}\int_0^u t[-J''(t)]\,dt.
\]
For the last equality, integrate by parts: \(\int_0^u t[-J''(t)]\,dt=J(u)-J(0)-uJ'(u)=e[n(u)-n(0)-u n'(u)]-u^2 n'(u)\). Then
\[
 \frac{E_5(0,u)}{W}
 \le \frac1e\max\left\{\frac M{2W_0}, \frac{Y+M/2}{Y+W_0}\right\},       \tag{7}
\]
because \((S+M/2)/(S+W_0)\) is monotone in \(S\) with constant-sign derivative and \(S\in[0,Y]\).

For a rigorous \(M\) bound simultaneously for every prefix descendant, a branch of any shorter prefix has \(0\le t\le u\) and selected hazard \(a\le u\), with earlier sum \(z\le p\). Its actual coefficient \(h\) lies between \(a(1-p+z+a)^+\) and \(a\) by product lower bounds. For child argument \(s=h(1-t)\), child gain \(g=a-s\), and child denominator \(Q_c=r+z+s\), partition \((z,a)\in[0,p]\times[0,u]\) into \(4\times4\) rectangles. For each rectangle obtain \(Q_c\ge q_\ell>0\), \(g/Q_c\le g^+\), and
\[
 n_c'\le J^+=\min\{1+1/r,(z_{\rm upper}+\bar D/q_\ell)/q_\ell\}.
\]
This last bound is the derivative estimate in the identity note at every physical child. The exact recursion for negative second derivatives gives
\[
 -J''(t)=\sum_j h_j^2
   \left[2 n_j'(s_j)+\frac{g_j}{Q_j}\left(2n_j'(s_j)-J_j''(s_j)\right)\right].
\]
As \(h_j^2/a_j\le a_j\), write \(b^+=\max_{\rm rectangles}2a^+J^+(1+g^+)\), \(\mu=\max_{\rm rectangles}a^+g^+\). Since every prefix sum is at most \(p\), induction in the descending tree proves \(M=p\,b^+/(1-p\mu)\) when \(p\mu<1\). Otherwise the proof subdivides rather than using a clipped contraction. This bound contains all descendants, not a depth approximation.

A leaf need not prove (6) or (7) implies the threshold pointwise for arbitrary profiles. It may directly verify that the actual \(v-u\) already lies on the desired side, or (for the upper proof) that stationarity is impossible since \((v-u)/u^2\) exceeds the upper ratio. Combining only stationary-candidate exclusions is valid because the global minimizing hypothesis ensures interior stationarity. All scalar intervals use exact outward integer arithmetic; subdivision covers both closed children.

## 3. Reproduction and scope

With Python 3 and a C++17 compiler supporting `__int128`, run:
```sh
python3 -B verify_top_gap_slope_debit.py
python3 -B verify_top_gap_replay.py
g++ -std=c++17 -O3 verify_top_gap_lower.cpp -o verify_top_gap_lower
./verify_top_gap_lower
g++ -std=c++17 -O3 verify_top_gap_upper.cpp -o verify_top_gap_upper
./verify_top_gap_upper
```
The slope debit returns 15,063 exact boxes. The independent Fraction tree checks 160 physical profiles for the derivative and evaluates ascending, descending and coalescing divided differences; it is a regression, not the universal cover. Both remaining checkers start on the full closed four-variable rectangle and subdivide until every leaf is excluded or satisfies one of its sign decisions. Their output counts (mask-excluded, necessary-condition-excluded, already on target side, stationarity bound/exclusion, splits, maximum split-node depth) are respectively:
- Lower: \((2481,694,701,6663,10538,26)\).
- Upper: \((383,107496,10468,74681,193027,37)\).

Intervals are on the \(2^{-42}\) grid. Failed arithmetic, incomplete computation, and a denominator or contraction bound that cannot be made positive by subdivision are never accepted. Strict positivity is obtained from the lower/upper sign conventions on closed leaves, so no endpoint remains undecided. Only true sub-milestone stationary diagonals qualify; the proof cannot eliminate off-diagonal sellers nor arbitrary nonstationary diagonals.