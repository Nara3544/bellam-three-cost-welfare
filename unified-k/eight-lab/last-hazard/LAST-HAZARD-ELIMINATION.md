# Exact elimination of the highest hazard in the diagonal family

**Scope.** This analytic dimension reduction holds for every nonempty prefix in the open hazard cube and every positive scale. It concerns the true equal-profit threshold-tree family, not a forced majorant, a non-diagonal profile, or the sharp guarantee over arbitrary eight-cost sellers. No activation condition is needed.

Let $a=(a_1,\ldots,a_n)$ be a fixed nonempty prefix in $(0,1)^n$, $r>0$, and $b\in(0,1)$ the single remaining (highest) hazard. Put
$$
A=\sum a_j,\quad p=\prod(1-a_j),\quad c=(1+r)/p,\quad U=1+r+A.
$$
Write $K>0$ for the comparison odds, and $G(b),H(b)$ for the normalized tree sums of TRUE-RADIAL §2. Use $G_0,H_0$ for the tree with only the prefix. There are positive numbers $g,h$ independent of $b$ such that
$$
G(b)=G_0+bg,\qquad H(b)=H_0+bh.
$$
Indeed the original root children and their subtrees depend only on their own lower prefixes. The only new root child has incoming gain $b$, denominator $r+A$ and absolute child coordinate $A$ irrespective of $b$. Its lower transitions and its descendant denominators and coordinates likewise do not involve $b$. Evaluate this extra branch with unit incoming gain to obtain $g,h$; e.g., its first contribution is $1$ to $g$ and $1/(r+A)$ to $h$. This also extends continuously to $b=0$.

Let $\mathcal B=(1+r)B/q$, with $q=p(1-b)$. The normalized residual $F_K(b)=\mathcal B-KG(b)$ has the exact form
$$
 F_K(b)=F_K(0)+\frac{Cb}{1-b}-h b^2-\ell b,
 \qquad C=c(1+H_0+h),\qquad \ell=H_0+Uh+Kg.             \tag{1}
$$
In fact $d=(1+r)(1/q-1)-(A+b)=c/(1-b)-U-b$, so
$\mathcal B=c/(1-b)+[c/(1-b)-U-b](H_0+bh)$.
The pole term uses $(1+H_0+bh)/(1-b)=(1+H_0+h)/(1-b)-h$. This proves (1), including $F_K(0)=c(1+H_0)-UH_0-KG_0$.

### Explicit tree recurrence

Use the money-unit definition and adverse tie convention in [TRUE-RADIAL](../../../continuous/rate/TRUE-RADIAL.md). Put $m=n+1$, $a_m=b$, $P_j=\prod_{i=1}^j(1-a_i)$ with $P_0=1$, $p_j=\sum_{i=1}^j a_i$ with $p_0=0$, and $x=1/(1+r)$. The positive seller cost of rank $j$ is $c_j=1-P_jx$. A nonroot branch of rank $j$ and offset $z$ has buyer value $v=1-P_{j-1}x(1-z)$ and loss denominator $E(v)=qx(r+p_{j-1}+z)$, where $q=P_m$. Indeed the ranks strictly below this buyer are among $i<j$, with the adjacent rank omitted when $z=0$ and its gain is zero; the identity follows by summing gains and using $\sum_{i<j}a_i/P_i=1/P_{j-1}-1$. Starting with one unit of incoming normalized loss, let $(R_G,R_H)(j,z)$ be the contributions of this subtree to $G,H$. Write
$
D_j=r+p_{j-1}+z,\qquad
z_i=a_i(1-z)\prod_{\ell=i+1}^{j-1}(1-a_\ell),\qquad
g_i=a_i-z_i .
$
Then
$
(R_G,R_H)(j,z)=(1,D_j^{-1})+\sum_{i<j}\frac{g_i}{D_j}(R_G,R_H)(i,z_i).
$
This is the downward rank recurrence from the threshold-tree construction: the current weight is the incoming normalized loss divided by $D_j$, and the next edge contributes that weight times $g_i$. Each encountered $D_j$ is positive. A root edge of rank $j$ has normalized loss $a_j$ and enters at $z=0$. The pair $(G_0,H_0)$ is the sum of the terms with $j\le n$, and $(g,h)=(R_G,R_H)(m,0)$. In particular the recurrence does not depend on the top hazard $b$ except for its factor on the root edge.

## 1. Strict scalar convexity and displacement

Since $c>1$, $C>h$. Thus on $0\le b<1$,
$$
F_K''(b)=2\left(\frac C{(1-b)^3}-h\right)>0 .
$$
If $C-\ell\ge0$, the residual increases and its infimum is at the boundary $b=0$. Otherwise it has a unique minimum with $0<b<1$, obtained by the strictly increasing derivative equation $C/(1-b)^2-2hb-\ell=0$. Its root can be bracketed by exact rational bisection. When the odds ratio $\mathcal B/G$ itself has an interior stationary point $b_0$, put $K=\mathcal B(b_0)/G(b_0)$. Then $F_K(b_0)=F_K'(b_0)=0$ and
$$
G(b)\left(\frac{\mathcal B(b)}{G(b)}-K\right)
=(b-b_0)^2\left(\frac{C}{(1-b_0)^2(1-b)}-h\right)
\ge (C-h)(b-b_0)^2 .                                    \tag{2}
$$
This follows by subtracting the tangent of (1) at $b_0$ using the exact reciprocal identity. Thus such a point is the unique global minimum of the fixed-prefix odds on $[0,1)$, with explicit gap and strictly positive curvature. In fact the derivative numerator $G^2(\mathcal B/G)'=G\mathcal B'-g\mathcal B$ is strictly increasing: its derivative equals $G\mathcal B''=GF_K''>0$. It diverges to $+\infty$ at 1, since $G$ has a positive finite limit and the leading derivative term has a double pole while $\mathcal B$ has a simple pole. Therefore the odds have exactly one interior minimum iff that numerator at $0$ is negative; otherwise they increase strictly on $(0,1)$.

## 2. Degree-three projection and exact no-witness criterion

Assume now $\alpha=F_K(0)>0$; it holds at every prefix and scale whenever $K$ is strictly below the global diagonal odds floor for the shorter family. At the eight-cost milestone $K=204903/45097$, the unconditional [seven-cost diagonal lower bound](../../../seven-cost/DIAGONAL-LOWER.md) gives $\alpha=G_0(K_{\rm prefix}-K)\ge G_0(231/50-K)=G_0\cdot172257/2254850>0$. Here $K_{\rm prefix}$ is the instance-specific odds $B_0/L_0$ for the prefix, not a separate conjecture about arbitrary sellers. No corresponding bound for $k>8$ is assumed.

Multiplying (1) by $1-b>0$ gives the cubic
$$
P(b)=(1-b)F_K(b)=h b^3+\gamma b^2+\beta b+\alpha,
\qquad \beta=C-\ell-\alpha,\qquad \gamma=\ell-h.
$$
We have $\gamma=H_0+(U-1)h+Kg>0$, $h>0$ and $P(1)=C>0$. In addition,
$$
P'(1)=C+h+\ell-\alpha
     =(c+U+1)h+(1+U)H_0+K(g+G_0)>0.
$$
With the ordinary cubic discriminant
$$
\Delta=\gamma^2\beta^2-4\gamma^3\alpha-4h\beta^3
       -27h^2\alpha^2+18h\gamma\beta\alpha ,
$$
the sign test is exact:
* **$\beta\ge0$:** no contact or failure, because all coefficients are nonnegative and $\alpha>0$.
* **$\beta<0$, $\Delta<0$:** $P(b)>0$ throughout $[0,1]$.
* **$\beta<0$, $\Delta=0$:** $P(b)\ge0$ throughout $[0,1]$ with exactly one contact, an interior positive double root. Its rational expression in the coefficients is $(9h\alpha-\gamma\beta)/(2(\gamma^2-3h\beta))$.
* **$\beta<0$, $\Delta>0$:** a strict failure occurs for an open subinterval of $b\in(0,1)$.

For $\beta<0$ the two roots of $P'$ have opposite signs, with $b_-<0<b_+<1$ by $P'(1)>0$. The local maximum $P(b_-)$ strictly exceeds $P(0)=\alpha>0$ by strict decrease between the two critical points. The identity
$$
 \Delta=-27 h^2 P(b_-)P(b_+)
$$
follows from the cubic discriminant/resultant formula, or by translating the variable to the inflection point. Thus the sign of $P(b_+)$ is exactly opposite to $\Delta$. Strict monotonicity on either side of $b_+$, together with the positive endpoints, proves the four cases. The case $\beta=0$ is included in the first branch, not the discriminant branch.

For completeness, if $\alpha<0$, continuity gives a violation for all sufficiently small $b>0$. If $\alpha=0$, then $P(b)=b(hb^2+\gamma b+\beta)$; it is strictly positive for all $0<b<1$ when $\beta\ge0$, and gives a strict violation near $0$ when $\beta<0$. Neither case occurs at the eight-cost milestone. The public theorem applies only to positive prefix hazards and $r>0$; it makes no compactification assertion about singular boundary scales.

This gives an exact elimination of $b$: at the eight-cost milestone it suffices to show on the remaining **six prefix hazards and $r$** that $\beta\ge0$ or $\Delta\le0$. For a strict lower bound use $\Delta<0$ on the $\beta<0$ branch. The signs are rational in the prefix and scale and, at fixed prefix/scale, $\Delta$ is at most quartic in $K$. The existential reduction is exact but its discriminant can be badly conditioned under naïve interval arithmetic. The following sufficient lower bound often avoids that cancellation: for any rational $t\in[0,1)$, strict convexity and the exact reciprocal identity imply
$$
\inf_{0\le b<1} F_K(b)\ \ge F_K(t)-\frac{F_K'(t)^2}{4(C-h)}.       \tag{3}
$$
For a certified bracket $b\ge\underline b$, improve the denominator $C-h$ to $C/((1-t)^2(1-\underline b))-h$ when this is positive. Equations (1)–(3) are independent of the previously proved radial elimination, which remains a separate option.

## Verification and limits

Run `python3 -B verify_last_hazard_elimination.py` with assertions enabled. The replay independently expands the full tree and compares its fixed-$K$ residual and last-hazard dual derivative against the cubic. It also validates the generalized tangent identity before setting the derivative to zero, exercises three actual odds around the rounded eight-cost center, checks one monotone-case actual tree, and exercises all four cubic types including an exact double-root case as an algebraic test. All assertions are on exact rational data; there are no floating-point decisions. The observed replay covers 56 full-tree identities and derivatives, 4 actual tree signs, 4 cubic types. A synthetic cubic test is not claimed to be a second actual tree example.

[Certified projected boxes](LAST-HAZARD-BOXES.md) give finite regional coverage with the highest hazard completely free. No full pass over the seven-dimensional projected domain is claimed. No statement about the unrestricted guarantee or the missing global-to-local step follows from the identities alone.
