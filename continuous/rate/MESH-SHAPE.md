# Eventual ordering and shape of the optimal seller's positive ranks

Use [ALL-ORDERS](ALL-ORDERS.md) with $n=k-1$, $h=1/n$. Normalize the highest cost to 1. At the normalized attaining seller write $\Delta_i=c_i-c_{i-1}$ for $1\le i\le n$, with $c_0=a_n$ the initial switch **not** the zero atom. Let $F_i$ be the seller CDF at $c_i$, $F_0$ its mass at zero, and set
$$
 u_i=F_i-F_{i-1},\qquad \alpha_i=u_i/F_i .
$$
The latter is the fraction of cumulative mass through rank $i$ contributed by that rank. It is often called a reverse hazard.

**Theorem.** For all sufficiently large $n$:

* Both $u_i$ and $\alpha_i$ are strictly increasing in $i$ over the positive ranks. Adjacent increments of each are bounded above and below by positive constants times $n^{-2}$.
* The mesh widths $\Delta_i$ are strictly concave as a sequence:
$$
    \Delta_{i+2}-2\Delta_{i+1}+\Delta_i<0\qquad(1\le i\le n-2).
$$
The absolute second differences are bounded above and below by positive constants times $n^{-3}$. The widths increase at the start and decrease at the end. They have a single peak, possibly shared by two adjacent cells.

These assertions concern the exact optimizer, **not** an arbitrary mesh, an arbitrary ordering of a given multiset of hazards, or the large gap from the actual zero cost to $c_1$.

## 1. A sign certificate for the limiting profile

Use $A,q=\sqrt A,I,\Psi=\Phi^{-1}$ at the limiting continuous optimum as in EVENTUAL-UNIQUENESS. Price derivatives are taken inside the active interval with one-sided endpoint limits. The following are strict certified inequalities:
$$
 A A''-2(A')^2>1/4 \quad (a_*\le s\le1),\qquad
 A'(a_*)<0<A'(1),\qquad
 2A(1)-(H_*-1)A'(1)>0.                                                   \tag{1}
$$
In particular $A''>0$, and $(1/A)''<0$ uniformly. Define the physical-width profile $d(t)=\Psi'(t)=I/q(\Psi(t))$ for normalized load coordinate $0\le t\le1$. Differentiation gives
$$
 d'(t)=\tfrac12 I^2 (1/A)'(\Psi(t)),\qquad
 d''(t)=\tfrac12 I^2 (1/A)''(\Psi(t))d(t)<0.
$$
It follows that $d'(0)>0>d'(1)$, and there is a unique maximum at the mesh quantile $t_*$ given by $A'(\Psi(t_*))=0$.

Also put $\ell=H_*-s$. The function $y=(\log A)'$ satisfies $y'>y^2$ by (1). On the part where $y>0$, $1/y$ has derivative less than $-1$. Integrating backwards from 1 and using $1/y(1)>(H_*-1)/2$ gives
$$
 1/y(s)>(H_*-1)/2+(1-s)\ \ge\ \ell/2
$$
for $s<1$ there. Thus $y(s)<2/\ell$ on the entire interval, including where it is nonpositive. Both profiles
$$
 \mathfrak a(t)=\frac{d(t)}{H_*-\Psi(t)},\qquad
 \mathfrak u(t)=\frac{(H_*-1)d(t)}{(H_*-\Psi(t))^2}
$$
therefore have derivatives uniformly bounded below by positive constants: their logarithmic derivatives in price are respectively $1/\ell-y/2$ and $2/\ell-y/2$.

## 2. Transfer to finite ranks

The full smooth node expansions of ALL-ORDERS give $\Delta_i=h d(t_i)+h^2 d_2(t_i)+h^3 d_3(t_i)+O(h^4)$ with $t_i=ih$, smooth coefficient functions and a **uniform** remainder. The exact mass formulas are
$$
 \alpha_i=\frac{\Delta_i}{H_n-c_{i-1}},\qquad
 u_i=\frac{(H_n-1)\Delta_i}{(H_n-c_i)(H_n-c_{i-1})},
$$
so these too have smooth expansions with leading terms $h\mathfrak a(t_i),h\mathfrak u(t_i)$. Consequently
$$
 \begin{aligned}
 \alpha_{i+1}-\alpha_i&=h^2\mathfrak a'(t_i)+O(h^3),\\
 u_{i+1}-u_i&=h^2\mathfrak u'(t_i)+O(h^3),\\
 \Delta_{i+2}-2\Delta_{i+1}+\Delta_i&=h^3 d''(t_i)+O(h^4).
 \end{aligned}
$$
This proves the claims and puts the maximizing rank(s) at $n t_*+O(1)$, since the first differences of the widths are $h^2 d'(t_i)+O(h^3)$ and $d''$ is bounded away from zero. The higher-order expansion matters: an arbitrary uniform $O(h^2)$ error in the individual widths would not determine these signs.

## 3. Replaying the derivative certificate

~~~sh
python3 verify_mesh_shape.py
~~~

Python 3.10+, no third-party packages, assertions enabled. The checker uses the backward physical-price system and rigorously outward integer Taylor arithmetic of [DISPLACEMENT](DISPLACEMENT.md) §§1,3, omitting sensitivities and integral states not needed for $A$. A first pass obtains the terminal lower-buyer mass; the second computes $A$ by the formula $A=f[TN+d_0+N'(2Z_2/(H-s)-w)]$. The boxes at the minimizing parameter are those of [FAMILY](../global/FAMILY.md).

Writing $u=1-s$, let $a_j$ be the Taylor coefficients of $A$ in increasing $u$. The coefficient of degree $j$ in $A A''-2(A')^2$ is exactly
$$
 \sum_{i=0}^j\left[
 a_i a_{j-i+2}(j-i+1)(j-i+2)
 -2a_{i+1}a_{j-i+1}(i+1)(j-i+1)\right].
$$
The orientation reversal leaves this expression unchanged. Each of 320 price steps has a verified tube and uses degree 16 with degree-17 remainder for the state. For the curvature expression the checker uses degrees 0 through 13 at the step start and the degree-14 coefficient over the entire tube for the Taylor remainder. Horner evaluation over the **whole step interval**, not just its endpoint, gives the strict lower bound in (1). Endpoint derivative checks reverse the sign of the first derivative only. Any failure of inclusion, division or sign aborts the certificate.

The sign test is independent of the numerical second-order coefficient and of any small-$k$ exhaustive search. It supplies no effective finite onset for the asymptotic shape theorem.
