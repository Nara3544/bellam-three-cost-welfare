# Dual bounds for the projected seller's posting integral

This is a quantitative auxiliary estimate, not an assertion that an arbitrary seller induces reserve posting or is globally extremal. The proof uses **only** the projected seller's analytic conditions below. All displayed constants are rational, including the terminating decimals.

## Hypotheses and result

Let $A_0=501/124$, $0<A\le A_0$, $20\le S\le54$. On $[1,S]$ let $x\ge1$ be nonincreasing and absolutely continuous, equal to 1 on a terminal interval of positive length. Assume that
$$
 P(z)=\frac{\int_z^S x(t)\,dt}{x(z)}
$$
is nonincreasing. For this note $x$ denotes the **barred** curve of the level-space projection. Write
$$
 m=x(1)+\int_1^S x(t)\,dt-S,\qquad \Delta=A-m\ge0,\qquad
 D(z)=\frac1z-\frac{x(z)}{z^2}\int_1^z\frac{dt}{x(t)},\qquad
 J=\int_1^S (S-z-P(z))D(z)\,dz .
$$
The bound proved here is
$$
 \boxed{ J+\mu_0\Delta < 1+S/A+\varepsilon . } \tag{1}
$$
No factor of the welfare guarantee multiplies either $J$ or $\Delta$. The bounds apply on **closed** intervals, so both estimates apply at a common endpoint.

| $S$ | $\mu_0$ | $\varepsilon$ |
| --- | ---: | ---: |
| $[20,24]$ | 0.60 | 0.03 |
| $[24,29]$ | 0.70 | 0.03 |
| $[29,30]$ | 0.80 | 0.01 |
| $[30,32]$ | 0.80 | 0 |
| $[32,36]$ | 0.90 | 0 |
| $[36,42]$ | 1.00 | 0 |
| $[42,48]$ | 1.15 | 0 |
| $[48,54]$ | 1.30 | 0 |

## 1. Extension within a parameter interval

By monotonicity, $0<P(z)\le S-z$ before the endpoint. For $f=\log x$, differentiation gives
$$
 -f'=(1+P')/P,\qquad -1\le P'\le0
$$
a.e. on $[1,S)$. Put $B_x(z)=\int_1^z x(t)^{-1}\,dt$. Then $D/x=(B_x/z)'$, and by integration by parts or Fubini,
$$
 \int_1^S P(z)D(z)\,dz=\int_1^S x(z)B_x(z)/z\,dz,\qquad
 J=1+S\left(\int_1^S D-1\right).
$$

Fix $[L,U]$ in one row of the table, $L\le S\le U$. Extend $x=1$ through $U$, so $x(1)+\int_1^U x=U+A-\Delta$. Define
$$
 J_U=1+U\left(\int_1^U D-1\right)
 = U\log U-U+1-U\int_{1<s<t<U}e^{f(t)-f(s)}\,\frac{ds\,dt}{t^2}.
$$
We impose **no** assumption about optimal bids for this extension. Since $D\ge z^{-2}$, $J_U-1\ge (U/S)(J-1)$. Thus for any rational $\mu\ge\mu_0 U/L$ it suffices to prove
$$
 J_U+\mu\Delta < 1+U/A_0+\varepsilon. \tag{2}
$$
Indeed multiply (2) minus 1 by $S/U$, use $\Delta,\varepsilon\ge0$ and $A\le A_0$.

## 2. Linearization and a one-dimensional upper envelope

Choose a mesh $1=t_0<\cdots<t_n=U$ and a piecewise constant reference $X=X_i$ on cell $[t_i,t_{i+1})$, with $X_0\ge\cdots\ge X_{n-1}\ge X_n=1$; put $h_i=t_{i+1}-t_i$. Define
$$
 B(t)=\int_1^t X^{-1},\qquad Y(t)=\int_t^U X(s)s^{-2}\,ds,\qquad
 M(t)=X_0+\int_1^t X,\qquad R(t)=U B(t)Y(t)-\mu M(t).
$$
Use the budget to bound $J_U+\mu\Delta$ from above by $J_U+\mu(U+A_0-x(1)-\int_1^U x)$. Replace each negative exponential by its affine upper tangent at the reference logarithms, i.e. use $e^v\ge e^w(1+v-w)$. The cumulative coefficient of $f-\log X$ over $[1,t]$, including the atom $-\mu X_0$ at 1, is $R(t)$: the pairs wholly inside cancel and those crossing $t$ contribute $U B(t)Y(t)$. Since $f(U)=0$, $f$ is absolutely continuous and constant after $S$, integration by parts for $f$ and summation by parts for $\log X$ give
$$
\begin{split}
 J_U+\mu\Delta &\le
 K-\sum_{i=0}^{n-1} R(t_{i+1})\log(X_i/X_{i+1})
 +\int_1^S R(z)\frac{1+P'(z)}{P(z)}\,dz,\\
 K&=1-U+\mu(U+A_0-M(U))+
 U\sum_{i=0}^{n-1}\left[\frac{h_i}{t_{i+1}}-B(t_i)\frac{X_i h_i}{t_i t_{i+1}}\right].
\end{split}\tag{3}
$$
In $K$ the same-cell contributions to the double integral are $\log(t_{i+1}/t_i)-h_i/t_{i+1}$, so all $\log U$ terms cancel. To bound the reference sum, for $d=X_i/X_{i+1}\ge1$ use
$$
 2(d-1)/(d+1)\le\log d\le(d-1)(1+1/d)/2 .
$$
These are the midpoint and trapezoid bounds for the integral of $1/t$ on $[1,d]$. A lower bound on $R(t_{i+1})$ suffices for this term: use the lower logarithm if that bound is nonnegative, the upper otherwise.

On each open mesh cell,
$$
 R''(t)=-2U(t-X_i B(t))/t^3,\qquad -2U/t_i^2\le R''(t)\le0 ,
$$
using $0\le X_iB(t)\le t-1$. Thus $R$ lies below its endpoint chord plus $\delta_i=U h_i^2/(4t_i^2)$ (compare with the parabola of second derivative $-2U/t_i^2$). Choose a nonnegative affine envelope $W$ **separately on each cell**, by taking at the left and right endpoints the positive parts of upper bounds on the respective values of $R$ plus $\delta_i$. Denote these heights by $w_i^-,w_i^+$; jumps of $W$ between cells are harmless. Then $W\ge R$ a.e. Put
$$
 C(t)=\int_t^U W,\qquad c_i=h_i(w_i^-+w_i^+)/2 .
$$
The checker ensures the entire support of $W$ ends strictly before $L$.

## 3. A profit floor and the derivative penalty

For $1\le z<L$, let $0<p\le L-z$ satisfy
$$
 (z+p)\exp((L-z-p)/p)\ge L+A_0. \tag{4}
$$
Then $P(z)\ge p$. To see this, put $b=P(z)$ and $Y_x(u)=\int_u^S x$. For $u\ge z$, $x(u)\ge Y_x(u)/b$, so $Y_x(z)\ge b\exp((S-z-b)/b)$ by integrating backwards from $Y_x(S-b)\ge b$, also valid when $S-z=b$. Since $x(1)+\int_1^z x\ge z x(z)$,
$$
 (z+b)\exp((S-z-b)/b)\le S+A_0 .
$$
The left-hand side decreases strictly in $b\in(0,S-z]$, by logarithmic differentiation. For a fixed trial $p$ the left-hand side at $p$ minus $S+A_0$ is nondecreasing in $S\ge L$, by direct differentiation. Hence (4) proves the assertion. Apply this test at each required mesh point $t_i$ to give a certified floor $p_i$. Throughout cell $i$ one has $P\ge p_{i+1}$ by monotonicity.

Fix a mesh index $0\le k<n$ with $t_k<L$. For the cells before $k$ bound $(1+P')/P\le1/P$. Starting from $t_k$, integrate $W/P$ by parts, using $C'=-W$ and the fact that $C$ is zero near $S$:
$$
 \int_{t_k}^S W\frac{1+P'}P
 =\frac{C(t_k)}{P(t_k)}
 +\int_{t_k}^S\frac{-P'}P\left(\frac CP-W\right).
$$
As $0\le-P'\le1$, the last integral in (3) is therefore bounded by
$$
 \sum_{i<k}\frac{c_i}{p_{i+1}}+
 \frac{C(t_k)}{p_k}+
 \sum_{\substack{i\ge k\\ C(t_i)>0}}
 \frac{h_i}{p_{i+1}}
 \max\left\{0,\frac{C(t_i)}{p_{i+1}}-\min(w_i^-,w_i^+)\right\}. \tag{5}
$$
For the last sum the checker insists $t_{i+1}<L$, so the formula never involves a zero endpoint profit. This proves the finite criterion: evaluate (3) with (5) in place of its integral, and check strict inequality in (2).

## 4. Exact arithmetic and replay

Run `python3 -I verify_projected.py projected.json` under Python 3.10+ (standard library, no optimization flags). No numerical solver is used in replay. Each certificate record is $[U,\mu,k,\mathrm{rows}]$ where a row is $[t_i,X_i,p_i]$, with the final point $[U,1,0]$ implicit. Values other than the zero-based index $k$ are stored as integers representing multiples of $1/Q$, $Q=10^{12}$. A zero profit entry is an unused floor; the checker enforces a strictly positive certified floor wherever a denominator occurs. Positive floors satisfy (4) even when its exponential is replaced by the smaller order-16 Taylor sum; the polynomial comparison uses unbounded integers after multiplication by $16!\,p_{\rm int}^{16}$ and removal of the common scale. The checker verifies the mesh, reference order, $\mu L\ge\mu_0 U$ and complete consecutive coverage of each band, including both endpoints.

All checker variables in the following description are integer multiples of the stated scale. At scale $Q$, sum lower and upper bounds on the increments $h_i/X_i$ and $X_i h_i/(t_i t_{i+1})$ for $B$ and $Y$. Suffix sums remove the **same rounded addend** previously included. The mass $M$ is exact at scale $Q^2$. The product $U B Y-\mu M$ is therefore bracketed by the lower and upper products at scale $Q^3$ before rounding outward to scale $Q$. The terms of $K$ are rounded separately in the direction of an upper bound, using lower products for the nonnegative cross-cell costs. The correction for $\log(X_i/X_{i+1})$ uses the lower primitive and the indicated signed bounds, rounded up. The envelope heights, using the upper primitive and upper-rounded curvature, are exact at scale $Q$. These slightly enlarged **same** heights define both the area and the subtraction in (5); neither part substitutes a bound for the other independently. The suffix areas $C$ are exact at scale $2Q^2$, and each term of (5) is rounded up at scale $Q$. Finally (2) is checked strictly by cross multiplication.

The certificate covers 150 parameter intervals and 19,928 mesh cells. The smallest strict margin in (2), rounded down to units of $10^{-12}$, is $0.005183625792$. This is a margin for the transformed inequality, **not** a new universal welfare guarantee.

- `projected.json`: SHA-256 `517533963885e94853b7d59e7c1b4c0705388f0e02983100b02aaa11732bdbb0`.
- `verify_projected.py`: SHA-256 `0cac257a052cc255ca73cfe6ca9120fe61a92c3847d8a6ca078e53b470b726b8`.
