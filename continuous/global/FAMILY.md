# The unique minimum of the two-parameter flat-loss family

This note optimizes the family in [Bellam, *Improved Welfare Bounds for Buyer-Offering with a Reserve in Bilateral Trade*, v2, §5, Theorem 5, Steps 1–6](https://arxiv.org/html/2612.03036v2#S5). It is independent of any argument that this family is worst among **all** instances. It treats the adverse posting tie convention of the unperturbed family. In contrast to evaluating one rounded parameter pair, the minimization here ranges over the entire open, unbounded parameter domain.

**Theorem.** The function $\rho(H,w)$ of Step 6 has a unique global minimizer for $H>1$, $0<w<1$. With $\rho_{\min}$ its value,
$$
\begin{split}
 0.80150373513418632624438539988338877096144671240647
 &<\rho_{\min}\\
 &<0.80150373513418632624438539988338877096144671240648.
\end{split}
$$
The corresponding parameters obey
$$
\begin{split}
 2.119835738676199823830 &<H<2.119835738676199823831,\\
 0.134733839031959287030 &<w<0.134733839031959287031 .
\end{split}
$$
These are strict rational bounds; the finite decimal chosen for one example in Theorem 5 is not asserted to be the minimizer.

## 1. Exact normalization

Normalize the maximum seller cost to 1. Thus if a one-switch seller is specified with top cost $T$, switch price $a$ and separated high value $H_{\rm old}$, here use $H=H_{\rm old}/T$, $w=a/T$. The CDF on $[0,1]$ is $(H-1)/(H-\max\{r,w\})$. Use the buyer from Bellam §5, measuring buyer mass in units of the high atom, and monetary quantities in units of $H-1$. Put
$$
 b=\frac{w}{H-w},\qquad
 h=b+\log\frac{H-w}{H-1},\qquad k=h-b,\qquad x=e^k,\qquad s=1+h.
$$
The letters $b,h$ stand for Bellam's two endpoint coordinates $t_0,t_1$, not for buyer probabilities. This is a bijection to $0<b<h$, with
$$
 H=\frac{(1+b)x}{(1+b)x-1},\qquad
 w=\frac{bx}{(1+b)x-1}.
$$
In particular $H/(H-1)=(1+b)x$ and the normalized seller mean is
$$
 m=(1+b)x-s=(e^k-1-k)+b(e^k-1)>0 .
$$

For $t\in[b,h]$ define
$$
 W(t,h)=e^{t-h}+s\int_t^h e^{t-u}\frac{du}{u},\qquad Z(t,h)=s-tW(t,h).
$$
To connect the formula directly to the source, use $t=b+\log((H-w)/(H-r))$ and the function $\phi$ in Step 3. In ordinary money units $\phi$ is the integral of $(v-r)^+$ against the low buyer mass in units of the high atom, and $\psi=H-r+\phi$. Substitution of the solution in Step 4, using $dt/dr=1/(H-r)$, gives
$$
 1-\phi'(r)=W(t,h),\qquad \psi(r)/(H-r)=Z(t,h).
$$
Equivalently these identities follow from $W_t=W-s/t=-Z/t$, $W(h,h)=1$: differentiating $(H-r)Z$ gives $-W$, and differentiating again gives $Z/[(H-r)t]$, exactly the ODE and terminal data in the source. Thus the total buyer mass is $W=W(b,h)$. There is no numerical ODE approximation.

One has $Z(t,h)>0$, since $tW(t,h)\le t e^{t-h}+s(1-e^{t-h})<s$. Hence $W_t<0$ and $W(t,h)\ge1$. In the chosen units the common loss equals
$$
 U=\int_b^h Z(t,h)\,dt=s\log(h/b)+1-h+(b-1)W .
$$
The integral is Step 6 after the same substitution; its closed form follows by differentiating in $b$ at fixed $h$ and evaluating at $b=h$. The normalized first-best welfare minus this loss is the high value plus the low mass times the mean:
$$
 N=(1+b)x+(W-1)m=s+mW .
$$
Consequently $\rho=N/(N+U)$, with $N,U>0$. For $0<g<1$, writing $A=g/(1-g)$,
$$
 \rho>g\quad\Longleftrightarrow\quad F_A:=N-AU>0 .\tag{1}
$$

## 2. Analytic exclusion of the entire noncompact boundary

We need only consider $N\le(81/20)U$, since the upper endpoint asserted in the theorem has odds strictly below $81/20$. Put $D(k)=k+k^2/2$. By $W\ge1$ and $Z(t,h)\le s-t$,
$$
 N\ge(1+b)e^k,\qquad 0<U\le D(k).
$$
This implies $1/4\le k\le4$. Indeed for $k\le1/4$, $1+k-(81/20)D(k)$ is decreasing and positive at $1/4$. For $k\ge4$, $e^k/D(k)$ increases since $D-D'=k^2/2-1>0$; already $e^4>(81/20)D(4)$ by the Taylor sum through degree 7. Also $b<4$ since $e^k>D(k)$.

If $0<b\le2^{-16}$, then $h\ge1/4$ and
$$
 W\ge (1+k)e^{-1/4}\log(1/(4b))\ge7(1+k)
$$
by integrating only to $1/4$, using $e^{-1/4}\ge3/4$ and $\log2\ge2/3$. Since $m\ge k^2/2$, we would have
$$
 N-(81/20)U\ \ge\
 1+k+7(1+k)k^2/2-(81/20)D(k)
 \ \ge\ 1-\tfrac{61}{20}k+\tfrac{47}{20}k^2>0.
$$
The last steps use $k\ge1/4$ and a negative discriminant. We are left with the compact rectangle
$$
 2^{-16}\le b\le4,\qquad 1/4\le h\le8,
$$
intersected with $1/4\le h-b\le4$. This reasoning covers coupled limits as well as approaches to a single edge.

## 3. The outer rectangle

Let $g_0,g_1$ be the two strict endpoints in the theorem and $A_i=g_i/(1-g_i)$. The checker verifies $4<A_0<A_1<81/20$. Isolate the closed box
$$
 \mathcal B=[69/1024,70/1024]\times[655/1024,656/1024].
$$
The outer check proves $F_{A_1}>0$ away from this box. It uses $f_A=F_A/s$ and its gradient, obtained by differentiation at fixed $A$, writing $Z=s-bW$:
$$
 \partial_b f_A=\frac{(A-m/b)Z-bxW}{s},\qquad
 \partial_h f_A=\frac{(m+h)W+[m-A(x(h^2+1)+b-1)]/(shx)}{s}.\tag{2}
$$
For example $U_b=-Z$, $U_h=\log(h/b)+1/h+(b-1)W_h$ and $W_h=(W+1/(hx))/s$. On any rectangle with $\max b<\min h$, $W$ is largest at $(\min b,\max h)$ and smallest at $(\max b,\min h)$ by the two partial derivatives.

Partition both coordinate ranges at all integral powers of 2 in range and the two corresponding edges of $\mathcal B$. Keep $\mathcal B$ for the local check. For each other rectangle:
1. Discard it if $k$ lies entirely outside $[1/4,4]$, or if the lower bound $(1+\min b)\exp(\min k)$ exceeds $(81/20)D(\max k)$ when $\min k>0$.
2. When $\max b<\min h$, choose the midpoint $c$ of each coordinate rounded down to the working grid. Enclose $f_{A_1}(c)+\nabla f_{A_1}(\mathcal R)\cdot(\mathcal R-c)$ by interval arithmetic using (2). This contains the range of $f_{A_1}$ by the mean value theorem on each segment from $c$. A positive lower endpoint proves the claim there.
3. Otherwise split a longest side at its grid midpoint and check both closed children.

There is no inference from point sampling or from an unconstrained solver. The finite check closes all rectangles in 1,468 splits at maximum depth 19, with 232 excluded leaves and 1,375 positive leaves besides the retained box.

## 4. Local strong convexity, attainment and uniqueness

Here use $F_A$ itself, not $f_A$. Write
$$
\begin{gathered}
 W_b=W-s/b,\quad W_h=(W+1/(hx))/s,\quad
 W_{bb}=W_b+s/b^2,\quad W_{bh}=W_h-1/b,\quad W_{hh}=-1/(h^2x).
\end{gathered}
$$
The Hessian has entries
$$
\begin{split}
 F_{bb}&=(b-1)xW-2bxW_b+mW_{bb}-A(W+bW_b),\\
 F_{bh}&=-bx(W+W_h)+(m+h)W_b+mW_{bh}-A(bW_h-1),\\
 F_{hh}&=(m+h+1)W+2(m+h)W_h+mW_{hh}
       -A(1/h-1/h^2+(b-1)W_{hh}).
\end{split}
$$
Over $\mathcal B$ and $4\le A\le81/20$, interval evaluation yields $F_{bb}\ge71$ and $\det(\nabla^2 F_A-I)\ge251$, so $\nabla^2 F_A\succ I$. At the rational interior point $c_*$ given by the two decimal literals `b0,h0` in the checker, use
$$
 F_A(y)\ge L_A(y)+\frac12\|y-c_*\|_2^2,\qquad
 L_A(y)=F_A(c_*)+\nabla F_A(c_*)\cdot(y-c_*),\quad y\in\mathcal B .
$$
The checker converts (2) to $\nabla F_A$ by $F_b=s f_b$, $F_h=s f_h+F/s$. Directed evaluation proves
$$
 \inf_{\mathcal B} L_{A_0}>0,\qquad
 F_{A_1}(c_*)<0,\qquad \inf_{\mathcal B} L_{A_1}>-10^{-47}.
$$
In particular all points satisfy $\rho>g_0$ and some interior point has $\rho<g_1$. Outside $\mathcal B$, $\rho>g_1$ by §3 and the tails. Continuity on the compact box gives an attained global minimum, and any minimizer lies within distance $10^{-23}$ of $c_*$, since half the squared distance at that radius is $5\cdot10^{-47}$. The original parameter bounds follow by interval evaluation of the inverse map on that small coordinate box.

For uniqueness let $A_*$ be the odds of the attained minimum. Then $A_0<A_*<A_1$, $F_{A_*}\ge0$ everywhere, and every minimizer is a zero in $\mathcal B$. Two different zeros there would give a strictly negative midpoint value by strict convexity, impossible. Thus no assumption about existence or uniqueness of a root of a stationary system is needed.

## 5. Replay and directed transcendental evaluation

Run `python3 -I verify_family.py` without optimization flags. Only standard-library integers are used. The checker is standalone and has no input files. SHA-256: `0a7ac640ca8645655533c628594883b8ead55dc300a0dd5656514ff6a7214f1c`.

All stored endpoints are integral multiples of $10^{-90}$. Products take the minimum and maximum of the four endpoint products, rounded outwards. Reciprocal intervals are taken only for strictly positive denominators. The point functions use these verified tail estimates:

* For $0\le t\le8$, sum the exponential series through degree 144, with a positive remaining tail at most twice the last term since subsequent ratios are at most $8/145$.
* For $\log t$, extract powers of 2 leaving $1\le v<2$. Use $\log v=2\operatorname{atanh} z$ with $z=(v-1)/(v+1)$ and the same formula at $v=2$ for $\log2$. Sum through exponent 199; the remaining positive tail is at most $3z^{201}$ for $0\le z\le1/3$.
* To avoid subtracting tabulated special functions, set $V(t)=\int_0^t(1-e^{-z})\,dz/z$. Then
$$
 \int_b^h e^{-u}\,\frac{du}{u}=\log h-\log b-V(h)+V(b),\qquad
 V(t)=\sum_{j=1}^\infty\frac{(-1)^{j+1}t^j}{j!\,j}.
$$
For $0\le t\le8$, the tail after 144 terms is nonnegative and no larger than the magnitude of term 144 by alternating decrease in the tail.

The endpoint operations in each sum round outwards term by term. All printed rescalings are diagnostic only; the proof tests run at the full working scale. The final two integers for the value have denominator $10^{50}$.
