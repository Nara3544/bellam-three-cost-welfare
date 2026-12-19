# Joint buyer rounding gives activation from 58001 costs

Use the unrestricted FAMILY optimizer and its buyer in units
of the high atom, with H,w,p,b,h,s,W,Z as in FAMILY §1.
Put W=W(b,h), Γ=N/(N+U) and D=(H+(W−1)(H−(H−1)s))/Γ.
Here D is first best in original money per unit high mass.
The low mass is W−1 and its integrated excess above w is
φ(w)=(H−w)(s−bW−1). Buyer and seller remain independent.

Keep zero and round upwards in n=58000 cells from w to 1
whose endpoints are equally spaced in √(H−r). With spacing
a=(√(H−w)−√(H−1))/n, the cell ending at r has width

    d_r=2a√(H−r)+a² ≤ T/√F(r),   T=2a√(H−1)+a².

Let m be the maximum width. As in GRID, bound the increase
in welfare minus Γ times the increase in first best.

## A shared bound for new trades

Outside a cell interior there are no new trades by the
posting argument of EFFECTIVE_STARTUP §4, including below w.
For reserve R inside (l,r), acceptance for an open buyer
is either F(l) or F(r). The latter requires

    (v−r)F(r) > (v−R)F(l),
    α=(r−R)/(r−l) < (v−r)/(H−r).

Equality chooses the smaller acceptance. In particular if
any low buyer gains new trades, α<1/2 since H>2. The combined
new-trade increase over all buyers is then at most

    [F(r)−F(R)] ψ(R) = α d_r F(r) Z(t,h) ≤ d_r F(r),

where ψ(R) integrates (v−R)₊ and Z≤s<2 by FAMILY.
If only the high buyer gains new trades the same bound follows
from ψ_high=H−R. Whenever any new trade occurs the high
buyer therefore trades through r by the same strict comparison.

On high draws outside new trades, only costs above r can
increase welfare in this case. Each full cell contributes at
most half its width times its mass by increasing density.
This gives at most T/2 times the integral of 1/√F against
dF from r to 1, namely T(1−√F(r)). Together with d_r F(r)
the bound is T. Without new trades, use all cells and the
bound T(1−√p), also valid at shutdown and grid endpoints.

## Low buyers outside new trades

On the remaining low draws welfare increases by at most the
rounding increment. If C≥v, first best rises by the same
increment. As in SHORT_STARTUP, extend the nonnegative upper
bound to full cells, counting all cells meeting C<v through
min(1,v+m). Integration of 1/√F as above gives at most

    T [(1−Γ)(1−√p)+Γ(√F(min(1,v+m))−√p)].

The square root of F is convex on [w,1]. Its chord bounds
the last difference by (1−√p)(v+m−w)/(1−w) for low buyers
v≥w. Integrating gives a total compensated increase at most

    T [1+(1−√p)((1−Γ)(W−1)+Γ(φ(w)+m(W−1))/(1−w))].

Divide by D since first best cannot fall. This works for
each reserve separately with the same buyer. The resulting
odds increment is below .00012, so SHORT_STARTUP §§1–2
give full activation for k≥58001 by support monotonicity.

Run python3 -B verify_buyer_grid.py. The checker encloses
h−b=log(1/p) by twice atanh, then integrates the decreasing
function exp(−x)/(b+x) on [0,h−b] with 1024 left and right
rectangles after scaling to unit length. Alternating Taylor
bounds and directed rounding give 3.647<W<3.661. The extra
factor 1+1/50000 on T is slack. All scalar checks use
rational arithmetic including integer square root brackets.
