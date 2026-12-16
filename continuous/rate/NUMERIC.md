# Certified numerical enclosure of the leading coefficient

The analytic result is the quadrature in [the unrestricted leading-coefficient proof](LIMIT.md). This note only encloses that quadrature. The exact inputs are the rational decimal intervals for the unique minimizing $H$, switch $a$ (called $w$ in the family note), and $g=\Gamma$ in [FAMILY.md](../global/FAMILY.md), in units where the top seller cost is 1. Specifically
$$
 \begin{aligned}
 2.119835738676199823830&<H<2.119835738676199823831,\\
 0.134733839031959287030&<a<0.134733839031959287031,\\
 0.80150373513418632624438539988338877096144671240647
 &<g<0.80150373513418632624438539988338877096144671240648.
 \end{aligned}
$$
The output of [verify_coefficient.py](verify_coefficient.py) is
$$
 \boxed{0.14064679549108666<C_{\rm ER}<0.14064679549108667.}
$$
This dimensionless ratio coefficient corresponds to about $14.06468/k$ **percentage points** to leading order. This statement by itself is not an explicit bound at any particular finite $k$.

## 1. Dimensionless equations

As in FAMILY, set $L=H-1$, $x=(H-a)/L$, $b=a/(H-a)$, $h=b+\log x$, $s=1+h$ and $m=(1+b)x-s$. In this note $m$ denotes the mean cost in units of $L$, so the original mean equals $Lm$. Put $t=E(r)/L=b+\log((H-a)/(H-r))$ for $a\le r\le1$. Thus $t$ runs from $b$ to $h$, $d=H-r$ satisfies $dr/dt=d$, and the seller density $f(r)=L/d^2$.

In the notation of the mesh note define
$$
 W(t)=1+Q((r,1]),\qquad Z(t)=w(r)/d,\qquad V(t)=Z_2(r)/d^2 .
$$
The low buyer measure in $t$ has density $Z(t)/t$. By FAMILY §1,
$$
 W'=W-s/t,\quad W(h)=1,\qquad Z=s-tW,
 \qquad V'=2(V-Z),\quad V(h)=1 .
$$
The last equation follows by differentiating the squared-positive-part moment, using $dZ_2/dr=-2w$. The first-best denominator in original monetary units is $B=L(s+mW(b))/g$ by the flat-loss welfare identity of FAMILY.

Write $K=dN'(r)$ for the derivative of the posting prefix with respect to $t$, where $N'(r)$ denotes the derivative in price. Then
$$
 U'=-U,\qquad U(h)=\frac{(1-g)m+g(1-b)}x,\qquad
 K(t)=\frac gt+\frac{U(t)-g}{t^2}.
$$
Indeed $(E^2N')'=gEf$ in price, so $(t^2K)'+t^2K=gt$ in $t$; at $b$ the flat lower segment gives $b^2 K(b)=(1-g)m$. Solving gives the displayed representation, and $e^{b-h}=1/x$. On $[1,H]$ in price the quantity $E^2N'$ is constant, $E(1)=Lh$, $E(H)=Ls$, and $N(H)=1$. Hence the prefix at **price** 1 is $1-hK(h)/s$.

Let $D(r)$ be as in the mesh note and put $P(t)=W(t)N(r)+D(r)$. Since $dD/dt=(N-g)Z/t$,
$$
 P'=WK-gZ/t,\qquad P(h)=1-hK(h)/s+(1-g)(W(b)-1).
$$
Now $J=P-ZK$. Substituting in the coefficient formula and using $\sqrt f\,dr=\sqrt L\,dt$ gives exactly
$$
 C_{\rm ER}=
 \frac{g}{2(s+mW(b))}
 \left(\int_b^h\sqrt{P+(2V-Z)K}\,dt\right)^2 .                \tag{1}
$$
The nonnegative square root is required by the original quadrature. The radicand is strictly positive by ER-MESH §4 and also checked separately on each Taylor step below. $K$, $P$ and $J$ here are auxiliary scalar functions, not seller support counts or profit functions.

## 2. Independent replay of the enclosure

Run from this folder with Python 3.10+ and assertions enabled:
```sh
python3 -B verify_coefficient.py
```
No installed packages, data files, or network access are needed. The script computes on the integer grid $10^{-50}$, rounding lower endpoints down and upper endpoints up. Positive denominators and square-root arguments are checked. The log uses 60 terms of $2\operatorname{atanh}((x-1)/(x+1))$; $1<x<2$ places the argument in $(0,1/3)$, so the tail is below $3\cdot3^{-121}<10^{-50}$. No floating-point values enter.

Integrate backward from $h$ to $b$ in 256 equal steps of positive size $\delta=(h-b)/256$. First enclose $W(b)$ alone to initialize $P(h)$; then propagate $(W,U,V,P)$ and the integral. All interval computations overestimate the range over the original inputs, including when the same uncertain parameter appears more than once.

For a step starting at $t_0$ with interval-enclosed data, the code computes normalized Taylor coefficients (ordinary derivatives divided by their factorials). For coefficients indexed $j\ge0$, products use convolution, differentiation sends coefficient $j+1$ to $(j+1)$ times that coefficient at index $j$, and $r=1/t$ has derivative $-r^2$. The equation $Z=s-tW$ and the displayed formulas determine all coefficients. For the square root of an input series $A$, the constant is $\sqrt{A_0}>0$; each next coefficient is $(A_j-\sum_{i=1}^{j-1}z_i z_{j-i})/(2z_0)$. The integral series starts at zero within each step and has derivative equal to this root. Its signed step increment is subtracted from the accumulator because the mesh runs backward.

The 16th Taylor coefficient is bounded afresh **over the entire step** and used as the Lagrange remainder with power $(-\delta)^{16}$. For this whole-step coefficient, use the same jet formulas with enclosing values at an arbitrary point in the step, not the series at the left endpoint. The following independent bounds supply those values, writing subscripts 0 for initial data:
* $W_0\le W(t)\le W_0+\delta s/t$: $W$ decreases in forward time by $W'=-Z/t$, with $0<Z\le s$.
* $U_0\le U(t)\le U_0/(1-\delta)$ by $e^u\le 1/(1-u)$ for $0\le u\le\delta<1$.
* Enclose $Z$ by $s-tW$ over the step. The backward solution for $V$ at elapsed time $u$ is $e^{-2u}V_0+\int_0^u2e^{-2(u-v)}Z(t_0-v)\,dv$. The weights are nonnegative and sum to one, so its range lies in the convex hull of $V_0$ and the interval for $Z$.
* Use the displayed formula for $K$ over the step. Then $P$ lies in $P_0+[-\delta,0](WK-gZ/t)$ by the mean value theorem. These bounds do not assume successful propagation or a posteriori Taylor errors.

The script verifies the positive radicand on each whole step before computing root coefficients. The reported numerical interval follows by (1). The local Taylor centers, whole-step remainder intervals, and final comparisons are reproducible directly in the script.
