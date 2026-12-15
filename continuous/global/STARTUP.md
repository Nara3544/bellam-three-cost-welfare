# Exact verification of the startup comparison

**Scope.** This is the finite-inequality part of the hybrid bridge. Its only analytic inputs are the definitions, rectangle, band choices and necessary conditions in §§5–6 of that note. In particular it does not prove the projected-dual estimates themselves. The checker needs no certificates or configuration files. File: startup_check.cpp, SHA-256 (UTF-8, LF, trailing newline):
`0640e4a5de59aeddf7ea30efd890e28e0bb5524ee864cf0ce4c94917a0a2b8c6`.

## 1. The inequality being checked

Set $a=4.05$, $S=1+p(1+k)$, $q=p/(1+r)$, $J=pk-L$, and let $p,k,r,L$ range over the closed rectangle $[0.8,43]\times[0.24,1.63]\times[0,4.1]\times[0,20]$ with $r,L>0$. The checker only needs the necessary restrictions
$$
 S\in[S_0,S_1],\qquad
 p(ak-1)\ge(1+a)(1+L),\qquad
 (1+r)e^k+p(e^k-1-k)\le1+a .
$$
On $0\le s\le L$ put $h=p(e^{(L-s)/p}-1)$, $D=[1+s-p(1-e^{-s/p})]/(1+s)^2$ and $g=g(s)$ arbitrary measurable with $0\le g<p$, $g\le p-q+s$. Put $\beta=J/(1+q)$, $d=(1+q)h$; interpret $dg/(d+g)$ as zero when both vanish. For **at least one** valid price/error pair $(\mu,\varepsilon)$ the checker proves
$$
 \int_0^L \left[
  D\beta\,\frac{dg}{d+g}-\mu e^k(1+1/q)\frac{g}{p-g}\right]ds
 <
 \mu e^k r-\varepsilon+\int_0^L(L-s)D\,ds.
 \tag{1}
$$
One valid pair always has price $\mu_b=(1+pk/(1+p))/a$ and zero error. Any lower nonnegative price is allowed for the same error. The extra choices match the eight projected-dual rows exactly: $(0.60,.03)$ for $[20,24]$, $(0.70,.03)$ for $[24,29]$, $(0.80,.01)$ for $[29,30]$, $(0.80,0)$ for $[30,32]$, $(0.90,0)$ for $[32,36]$, $(1,0)$ for $[36,42]$, $(1.15,0)$ for $[42,48]$, and $(1.30,0)$ for $[48,54]$. The first checker row uses only the base pair on $[1,20]$. This is exactly the strict reverse of (12) of the bridge.

## 2. Boxes and fast eliminations

In the source the lower/upper endpoints of a box are respectively paired as $(p,P),(k,K),(r,R),(l,L)$; here use subscripts $-,+$ for clarity. The cuts in the function named prove use the three necessary restrictions above, solved outwards in the monotone coordinates. In particular $e^k-1-k$ is increasing for $k\ge0$. The upper bound on
$$
 \beta=(pk-L)(1+r)/(1+r+p)
$$
uses $p_+,k_+,r_+,L_-$, since the expression increases in the first three coordinates on its nonnegative domain; the base price lower bound uses $p_-,k_-$. The cuts do not discard feasible boundary points.

The three fast acceptances apply only when $\beta<1$ is certified. On the whole startup interval $D$ is nonincreasing by the ordinary-hole density formula in the level-space proof with $a_{\rm left}=1$ (or differentiate directly). It satisfies $(1+s)^{-2}\le D\le1$. Thus, by reflection,
$$
 \int_0^L [D\beta\,dg/(d+g)-(L-s)D]\,ds
 \le \beta p r\,L-(1-\beta)\frac{L^2}{2(1+L)} .
$$
Indeed $dg/(d+g)\le g\le pr+s$ and $\int_0^L(L-s)D\,ds\ge L-\log(1+L)\ge L^2/(2(1+L))$, the last inequality following by differentiation or integrating $s/(1+s)$. The omitted negative price cost only helps. Consequently it suffices that $\beta p L<\mu e^k$ for any zero-error price, or that $\beta p r(1+L)<(1-\beta)L/2$ (using the base price). These implications use $r,L>0$ and are valid even if a tested box contains a zero boundary.

## 3. Integration on a cell without sampling $g$

Let $s=Ly$ for $y\in[0,1]$ and consider a cell $[u,v]=[i/N,(i+1)/N]$. Define
$$
 W(y)=(1+L_- y)^{-2},\quad
 C=1+\frac{(L_+v)^2}{2p_-},\quad
 q_+=\frac{p_+}{1+r_-},\quad
 \delta_+=\frac{p_+r_+}{1+r_+}.
$$
Here $D(Ly)\le C W(y)$ by $e^{-x}\le1-x+x^2/2$. With a lower bound $\mu$ of a usable price and $\beta_+$ as above, set
$$
 m_0=\mu e^{k_-}(1+1/q_+)(1+L_-u)^2/C .
$$
The cell integrand on the left of (1) before changing variables is bounded by $CW(y)$ times
$$
 \Phi(g,d)=\beta_+\,\frac{dg}{d+g}-m_0\frac{g}{p_+-g}.
$$
This follows by $W(y)(1+L_-u)^2\le1$ and $p_+\ge p$, preserving the correct direction for the subtracted term. The function $\Phi$ is jointly concave in $(g,d)$: the Hessian of $dg/(d+g)$ on positive arguments is $-2(d,-g)(d,-g)^\top/(d+g)^3$ in that order, extending by continuity, and $g/(p_+-g)$ is convex. It is increasing in $d$. Hence Jensen's inequality with the normalized weight $W$ bounds the integral by using the **weighted means** of $g,d$. If the subtracted term has infinite integral the inequality is automatic; the actual economic $g$ is bounded away from $p$ on this compact interval.

Since $W$ decreases, the mean of $g$ is at most $\delta_++L_+(u+v)/2$ (the code's cap). To bound the mean of $d$, write $\phi(x)=(e^x-1)/x$ with $\phi(0)=1$, increasing for $x\ge0$. At each endpoint $i=u,v$ set
$$
 H_i=L_+(1-i)\phi(\min\{k_+,L_+(1-i)/p_-\}).
$$
The true $h(Li)$ is at most this since $L\le pk$. Convexity of $y\mapsto h(Ly)$ places it under the chord with these upper endpoint heights. The weighted mean of $(y-u)/(v-u)$ is at least
$$
 w=\frac{1+L_-u}{2(1+L_-v)}
$$
by using $\min W$ in the numerator and the exact denominator $\int_u^vW=(v-u)/[(1+L_-u)(1+L_-v)]$. Thus the weighted mean of $d$ is at most
$$
 d_+=(1+q_+)(H_u-w(H_u-H_v)).
$$
The two endpoint upper bounds are monotone (and checked ordered). The code subtracts a lower bound on the decrement **between the rounded upper bounds themselves**, which remains valid by positive chord weights.

It remains to bound $\max\Phi(g,d_+)$ over $0\le g<p_+$ with $g$ no larger than cap. The unrestricted maximum is
$$
 \frac{d_+}{p_++d_+}\left(\sqrt{\beta_+p_+}-\sqrt{m_0}\right)_+^2 .
$$
This follows by setting the derivative to zero or taking $g=0$ if the initial slope is nonpositive. Whenever cap is below $p_+$ and the derivative at cap is certified positive via
$$
 \sqrt{\beta_+}\,d_+(p_+-\mathrm{cap})
  >\sqrt{m_0p_+}\,(d_++\mathrm{cap}),
$$
the constrained maximum is instead the endpoint value. The function optimize uses these two cases. All returned maxima are nonnegative. Multiply by the upper cell mass $L_+ C(v-u)/[(1+L_-u)(1+L_-v)]$, allowing $L_+$ in place of the true Jacobian even if the original integral is negative. Summing the cells and comparing to
$$
 \mu e^{k_-}r_- -\varepsilon+\max\{0,L_- -\log(1+L_-)\}
$$
as a lower bound for the right of (1) proves the test. A failed early exit from this sum does not accept the box. The recursion tries another valid price where appropriate or bisects exactly at a shared fixed-point endpoint. Mesh widths and choice of split only affect efficiency. Any exhausted budget, failed guard or unresolved leaf fails the run rather than passing silently.

## 4. Exact arithmetic and replay

All input decimals denote exact rationals. The verifier uses integers with denominator $10^9$ and explicit downward / upward rounding for products, quotients and square roots. Each downward square root checks the two bounding squares. Powers of 2 for logarithm range reduction and the Taylor recurrences are exact integer operations with one-sided division.

* el truncates the nonnegative exponential series after degree 16 from below. phi uses the same factorial terms through $x^{15}/16!$ with the last coefficient doubled from above: the omitted tail including that term is at most $17/15$ times it for $0\le x\le2$.
* logone reduces $1+L_-$ by powers of two, evaluating $\log y=2\sum_{j\ge0}w^{2j+1}/(2j+1)$ at $w=(y-1)/(y+1)\le1/3$. The tail from degree 21 is at most $2w^{21}/16$. The rational upper bound $\log2<693147181/10^9$ is checked by log2check using the same series at $1/3$.
* Products and scaled divisions use signed 128-bit integers with nonnegative arguments. Fixed-point product/quotient outputs are guarded below $10^{16}$ in scaled units; the coordinates themselves lie below $43\cdot10^9$, cell indices do not exceed 2048, and the 128-bit products of even adjacent guarded quantities and their sums fit with margin. The unguarded sum of cell upper bounds stops immediately when the lower target is reached. The largest common-denominator calculation for $\log2$ uses $16\cdot3^{21}\cdot(1\cdot3\cdots19)$ times less than $2\cdot10^9$, below $10^{30}$. The same replay under signed-overflow and undefined-behavior sanitizers is included below.

```sh
g++ -std=c++17 -O3 startup_check.cpp -o startup_check
./startup_check
g++ -std=c++17 -O2 -fsanitize=undefined,signed-integer-overflow -fno-sanitize-recover=all startup_check.cpp -o startup_san
./startup_san
```

Both commands produced this output with GCC 14.2.0:

```text
[1,20] PASS  boxes 11169  cells 45004  depth 29
[20,24] PASS  boxes 10345  cells 68887  depth 29
[24,29] PASS  boxes 38165  cells 535197  depth 35
[29,30] PASS  boxes 4227  cells 25134  depth 29
[30,32] PASS  boxes 4745  cells 19817  depth 26
[32,36] PASS  boxes 7391  cells 32437  depth 27
[36,42] PASS  boxes 16791  cells 97199  depth 29
[42,48] PASS  boxes 21641  cells 147961  depth 28
[48,54] PASS  boxes 27747  cells 216354  depth 29
PASS: all nine startup bands
```
