"""Exact checks of both pieces of the weighted penalty minorant."""
from fractions import Fraction as Q

count = 0
for i in range(1, 33):
    x = Q(i, 32)
    for j in range(1, 33):
        m = Q(j, 32)
        opt = max(0, m-x)/(1+m)
        def cost(d):
            return 1/(x+d)+d/((1-d)*m*m)
        f = cost(opt)
        if x <= m:
            assert f == (2*m-x)/(m*m)+(m-x)**2/(m*m*(1+x))
            assert 1/x-f == (m-x)**2/(x*(1+x)*m*m)
            assert (1+m)/(m*(1+x)) >= 1/m+(m-x)/(m*(1+m))
        else:
            assert f == 1/x
        for k in range(16):
            d = Q(k, 16)
            assert cost(d) >= f
            count += 1
print("PASS", count)
