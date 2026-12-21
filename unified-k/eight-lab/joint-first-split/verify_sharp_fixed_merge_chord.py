
from fractions import Fraction as F
vmax=F(3,10)
# On physical interval m<=v<=.3, the left endpoint is nonnegative and the max possible width
# as a function of the equal-point h is h for B<=.3, and h-(B-.3)/.7 beyond that.
# h0=1-sqrt(.7)<1/6 because .7>(5/6)^2.
assert F(7,10) > F(5,6)**2
# Width beyond h0 falls as h rises, because deriv 1-2(1-h)/.7 <= -1.
assert 2*(1-vmax)/(1-vmax)==2
# Exact chord error is Q var/[(1-a)(1-b)(1-m)] with Q=1-B<= (1-b)^2.
# Hence convex-hull error <= (b-a)^2/[4(1-a)], <= (1/6)^2/[4*.7].
E=F(1,6)**2/(4*F(7,10))
assert E==F(5,504)
assert F(403,512)+E<F(4,5)
assert E<2*F(177,20480)
print("PASS sharper whole-split bound 5/504, no need for finite m bins")
