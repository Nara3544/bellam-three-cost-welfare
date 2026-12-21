# Joint highest-hazard and scale certification on two prefix rectangles

**Scope.** Exact localized certificate for the actual eight-cost equal-profit staircase family at comparison odds $K=204903/45097$. On each of two six-dimensional boxes in the first six hazards, the normalized residual is strictly positive for **every** final hazard $0<b=a_7<1$ and **every** scale $x\in[64/79,1000/1019]$. The scale endpoints are inputs to this certificate, not a localization theorem about all possible minimizers.

## Exact result

The six-hazard centers are obtained by taking the first six entries of the CENTER and MIXED vectors in [the projected boxes](LAST-HAZARD-BOXES.md). Each has independent closed radius $1/8000$ in all six hazards. For each such prefix, writing $B(x,b),L(x,b)$ for the true threshold-tree numerators, the normalized residual $F_K=(1+r)(B-KL)/q$ has the following strict, uniform lower bounds on the stated scale interval and all $b\in(0,1)$:

| Prefix box | Certified lower bound on $F_K$ | Retained minimizing-$x$ bracket |
| --- | ---: | --- |
| CENTER prefix, radius $1/8000$ | $452/10^8$ | $9167/10000\;\pm\;1/1000$ |
| MIXED prefix, radius $1/8000$ | $746/10^6$ | $91693281/10^8\;\pm\;1/400$ |

Equivalently the scale range is $r\in[19/1000,15/64]$ under $x=1/(1+r)$. Both products of this scale interval and the stated prefix boxes with $0<b<1$ have welfare strictly above $819612/1000000$. No bound is asserted for prefixes or scales outside those products, or for non-diagonal profiles.

## Technique

At fixed prefix and $x$, use (1) of [the analytic reduction](LAST-HAZARD-ELIMINATION.md) and write the residual as $F_K(x,b)$. All quantities are rational and smooth on the open cube. Its second derivative in the highest hazard is strictly positive. On the specified scale interval, the checker proves $F_b(x,0)<0$ throughout each prefix box. Thus for each such fixed prefix and each $x$ in the interval, the unique minimizing final hazard $b_*(x)$ is interior, because the residue at 1 is positive. It satisfies $F_b(x,b_*)=0$ and is smooth by the implicit function theorem. Define $J(x)=F_K(x,b_*(x))$. Its first and second derivatives are exactly
$$
J'(x)=F_x(x,b_*(x)),\qquad
J''(x)=F_{xx}(x,b_*(x))-\frac{F_{xb}(x,b_*(x))^2}{F_{bb}(x,b_*(x))}.
$$
The positive scalar Schur complement is checked without extrapolating to the boundary. To bound $b_*$ on one prefix and scale slab, choose a rational anchor $t\in(0,1)$, bound $|F_b(x,t)|$ above by $M$ and $C-h$ below by $m>0$. Integrating $F_{bb}\ge2m$ gives $|b_*(x)-t|\le M/(2m)$. Intersect the lower endpoint with zero; require the upper bound to be below one. Then evaluate an outward lower bound on the displayed Schur complement for all $b$ in this enclosed interval. A dyadic binary split in the scale coordinate is repeated until each subinterval has checked signs, with no gaps and with a finite depth guard. One-coordinate forward interval AD supplies $x$ derivatives of the rational tree coefficients. The checker records 320 accepted CENTER slabs (max depth 13, Schur $>18/1000$), and 345 MIXED slabs (max depth 10, Schur $>74/1000$).

At each end of the smaller minimizing-$x$ bracket, use centered first-order mean-value enclosures in the six hazards to bound $F_b(x,t)$ and then $|b_*-t|$. Next bound the change in $F_x$ from the center anchor using interval $F_{xa_j}$ and $F_{xb}$. The left endpoint's derivative is strictly negative, and the right endpoint's is strictly positive, for **every** prefix in the box. These signs and strict convexity force the unique global minimizer of $J$ on the original specified scale interval to lie inside the smaller bracket. Cover that bracket by four adjacent closed slabs and apply the independent exact Taylor bounds from [the highest-hazard checker](LAST-HAZARD-BOXES.md), each valid through all $b$. Taking the minimum residual from those four slabs proves the claimed lower bound on the entire original scale and top-hazard rectangle.

Strict convexity of the optimized residual was established only on these tested slabs, at this fixed comparison $K$. The earlier [TRUE-RADIAL theorem](../../../continuous/rate/TRUE-RADIAL.md) concerns the odds at fixed full hazard vector and does **not** by itself imply this minimized-residual convexity. No global radial uniqueness beyond the stated domain is claimed.

## Replay

Place `verify_joint_radial_hazard.py` next to `verify_last_hazard_boxes.py` and `verify_last_hazard_elimination.py`. With assertions enabled run `python3 -B verify_joint_radial_hazard.py`. It uses only the Python standard library and no floating-point proof decisions. A successful run checks $\partial_b F_K(x,0)<0$, $F_{bb}>0$ on the range enclosing the minimizing final hazard, positive Schur complement, correct signs at both narrower endpoints, and positive lower bounds on each of four intervals there. See [the independent audit](LAST-HAZARD-AUDIT.md) for exact replay results and evidence limits.
