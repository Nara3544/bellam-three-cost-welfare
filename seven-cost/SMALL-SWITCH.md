# Seven costs: ordered active small-switch exclusion

The all-active ordered high score $J$ is at most one when $0<s\le 1/44$ and $K\le K_*=462573/100000$. This is an analytic reduction to **two variables**, independent of the ordered localization certificate. It applies to the actual prefix and the constant-coefficient shading bound below, not automatically to other looser forced approximations.

Use [the ordered notation](../six-cost/ORDERED.md) with six positive costs. Put $t_i=1-Y_i$, $s=t_1$, $y=1-s$, $W_i=a_iY_i$, $X_i=\sum_{j<i}W_j$, $D_i=X_i+t_i$, $G_i=X_i-(1-P_{i-1})Y_i$, $A=\sum a_i$, and $S=\sum W_i=A(1-t)$. By AM–GM, $q=\prod(1-a_i)\le q_0=(1-A/6)^6$. Thus
$$
 d_0=q_0^{-1}-1-S\le d=q^{-1}-1-S<K_* s
$$
by activation. Also $A<2/5$: the increasing function $(1-A/6)^{-6}-1-A$ already exceeds $K_*/44$ at $2/5$. Conditioning away the top cost and using the six-cost guarantee gives $n\le K+1$ through the highest cost. Consequently
$$
 J\le (K_*+1)q S,\quad
 J\le q\left[K_* S+(K_*+1)\sum_i W_i G_i/D_i-dL\right],\qquad L=\sum_i W_i/D_i.
$$
The second bound uses the ordered, fixed coefficients $0,K_*+1,\ldots,K_*+1$, whose raw upper envelope increases with buyer value; it applies at all active evaluations.

Since at most five costs precede $i$, pad with zero jumps and use AM–GM and $a_j\ge W_j/y$ to obtain $P_{i-1}\le(1-X_i/(5y))^5\le 1-X_i/y+(2/5)(X_i/y)^2$. Therefore
$$
 G_i/D_i\le \frac1y\left[\frac25 X_i+\frac35\frac{X_i t_i}{X_i+t_i}
                 -s\frac{X_i}{X_i+t_i}\right].
$$
For averages with weights $W_i/S$, the mean of $X_i$ is at most $m=5S/12$ by $\sum W_i^2\ge S^2/6$, and that of $t_i$ is at most $t$ by $\sum a_iY_i^2\ge S^2/A$. The function $uv/(u+v)$ is increasing and jointly concave for $u,v\ge0$, by its Hessian on the interior and continuity. Jensen thus bounds the two positive terms summed with weights $W_i$ by
$$
 H=S\left[\frac25m+\frac35\frac{mt}{m+t}\right].
$$
As $1/D_i$ is decreasing and $t_i$ increasing, opposite covariance gives $\sum W_i t_i/D_i\le t L$. In particular $\sum W_i X_i/D_i\ge\max(0,S-tL)$. Writing $s_0=d_0/K_*$, we obtain
$$
 \sum W_i G_i/D_i \le \frac{44}{43}H-s_0(S-tL).
$$

Finally $L\ge L_0=6[(1+S/t)^{1/6}-1]$. Indeed, define $T(z)=t_i$ for $X_i\le z<X_i+W_i$. This increasing step function has mean at most $t$. The tangent inequality and opposite covariance give
$$
 \sum_i\log(1+W_i/D_i)=\int_0^S\frac{dz}{z+T(z)}
 \ge\int_0^S\left(\frac1{z+t}-\frac{T(z)-t}{(z+t)^2}\right)dz
 \ge\log(1+S/t).
$$
Apply AM–GM to the six factors.

The [integer checker](verify_small_switch.py) encloses $A,t$ by rectangles on the grid $2^{-36}$. It discards boxes by either activation, $s_0\le t$, or the first score bound. On the remainder, with $g=1-(K_*+1)44t/(43K_*)\ge0$, it verifies the slightly relaxed sufficient inequality
$$
 q_0\left[K_* S + (K_*+1)\left(\tfrac{44}{43}H-s_0 S\right)-d_0g L_0\right]\le1 .
$$
Here $d_0$ is increasing in both $A,t$, and $m t/(m+t)$ is increasing in both its positive inputs. The checker uses directed integer floors/ceilings and a 28-step lower bisection of the sixth root, each retained lower endpoint verified by integer powers. No floating-point or logarithmic evaluations are used. Bisection visits both children. Reference output under Python 3.10+ with assertions enabled: PASS 44, 281 leaves, depth 19, 561 calls.
