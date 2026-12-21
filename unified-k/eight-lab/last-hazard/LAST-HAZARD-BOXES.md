# Certified projected boxes after eliminating the highest hazard

**Scope.** Exact rational/dyadic certificate for the actual equal-profit diagonal tree at eight costs and $K=204903/45097$. This is not an all-scale claim, not a cover of the remaining hazard box, and not a claim about non-diagonal profiles. See [the analytic reduction](LAST-HAZARD-ELIMINATION.md) for the exact projection. Here the seven projected coordinates are $p=(a_1,\ldots,a_6,x)$, where $x=1/(1+r)$. In all rows the last hazard $b=a_7$ is free throughout $(0,1)$.

## Result and precise domains

For the rational projected centers
```
c = (476,598,692,761,813,858,9167) / 10000
p = (4628405,5774758,6655780,7304271,7801693,8212345,91693281) / 10^8
```
the following uniform strict lower bounds hold for the normalized threshold-tree residual $F_K=(1+r)(B-KL)/q$:

| Covered projected set in $(a_1,\ldots,a_6,x)$ | Uniform lower bound on $F_K$ for every $b\in(0,1)$ |
| --- | ---: |
| Closed sup-norm box of radius $1/1600$ about $c$ | $449/10^9$ |
| Closed sup-norm box of radius $1/1000$ about $p$ | $3439/10^8$ |
| Closed sup-norm tube of radius $1/4000$ around the full segment joining $c$ and $p$ | $149/10^8$ |

These are residual bounds, not welfare increments. Since $G=(1+r)L/q>0$, every row gives $B-KL>0$ and true staircase welfare above $819612/1000000$. In particular, the earlier certified tube was in all eight coordinates, with radius $1/10000$ and restrictions on $a_7$ and $x$; the projected tube here has thickness $1/4000$ in seven coordinates and **unrestricted $a_7$**, but $x$ is still confined to its stated interval. The prior all-scale mixed box in hazard space and this result have different scopes, so neither directly subsumes the other without intersecting coordinates.

The tube verification uses eight closed boxes centered at $c+(p-c)(2j+1)/16$ for $j=0,\ldots,7$. Box half-width in coordinate $i$ is $1/4000+|p_i-c_i|/16$, and it contains every radius-$1/4000$ box whose center parameter is in $[j/8,(j+1)/8]$. This is verified at both endpoints by exact arithmetic and extends by convexity. All these boxes lie within the forward parameter domain.

## How the checker certifies a box

At any rational anchor $0<t<1$ in the removed coordinate, let $f=F_K(t)$ and $g=F_K'(t)$ vary with the projected coordinates. The exact identity is
$$
F_K(b)=f+g(b-t)+(b-t)^2\left[\frac{C}{(1-t)^2(1-b)}-h\right].
$$
Given a box, bound $g$ in absolute value by $M$, and $C-h$ below by $m>0$. The minimum over $0\le b<1$ is attained (the pole at 1 is positive) and its coordinate $b_*$ is at least $\max(0,t-M/(2m))$. Indeed $F_K''\ge2m$ on the entire interval; when $b_*<t$ and is interior, $g=F_K'(t)\ge2m(t-b_*)$ by integrating, and if $b_*=0$, replace the zero derivative at $b_*$ by the nonnegative right derivative. At each box there is consequently a uniform lower bound $\mu>0$ on $C/[(1-t)^2(1-b_*)]-h$, computed with the lower bracket on $b_*$. Thus for all $b$ the residual is at least $f-g^2/(4\mu)$, by applying the identity at $b_*$ and completing the square in $b_*-t$ over the real line.

Use first-order Taylor for $g$ and second-order Taylor for $f$ in the seven projected coordinates. The script uses exact rational bounds on every coefficient, interval bounds on the second derivatives of $g$, interval bounds on the third derivatives of $f$, and the respective multivariate Taylor remainders. If $\tilde g$ is the chosen exact linear approximation, $E$ bounds $|g-\tilde g|$ and $M_0$ bounds $|\tilde g|$, then $g^2\le\tilde g^2+2M_0 E+E^2$. The resulting quadratic lower bound is minimized over either all real displacements (only on a positive exact pivot chain) or over a box relaxation bounding each monomial; the maximum of these two lower bounds is used where both apply. A fixed Taylor anchor is chosen by 20 exact derivative bisection probes at the box center only. No interval branch relies on that being an exact minimizer.

All interval operations round outwards to a signed $2^{-80}$ grid using integer division. Derivative enclosures follow the usual product rule and the exact first through third derivatives of a reciprocal. The compact coefficient calculation independently descends the top root branch with unit incoming gain and uses the baseline subtree formula; it omits only the identically zero adjacent edge when the state is explicitly generated at a root endpoint. Every dynamic denominator used by the code is positive on the open model domain; every interval reciprocal also verifies exclusion of zero. No floating-point sign decisions are made. The box test uses the reciprocal remainder directly; it does not use the sign of the cubic discriminant.

## Replay

Place `verify_last_hazard_boxes.py` next to `verify_last_hazard_elimination.py` and run, with assertions on:

```sh
python3 -B verify_last_hazard_elimination.py
python3 -B verify_last_hazard_boxes.py
```

The box replay also checks its tree value and fixed-$K$ derivatives against the independent path-based elimination code at eight exact rational inputs. The containment and positivity assertions must all pass. See [the independent audit](LAST-HAZARD-AUDIT.md) for the replay and its scope. These finite boxes do not prove the global diagonal milestone; the complement of the projected union is not certified by this calculation. The [two-axis regional result](JOINT-RADIAL-HAZARD.md) certifies a different pair of rectangles where both the highest hazard and a longer interval of scales are free.
