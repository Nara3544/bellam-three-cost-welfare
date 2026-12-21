#!/usr/bin/env python3
if not __debug__:
    raise RuntimeError("run without -O")
from fractions import Fraction as F
from math import factorial

t0, t1 = F(454362, 10**5), F(448146, 10**5)
e1 = F(81, 256)*t1 - F(8, 27)*t0
e2 = F(81, 256)*t1*t1 - F(8, 27)*t0*t0
assert 0 < t0-t1 < e2 and 0 < e1
assert F(817566823906909671, 10**18) < t1/(1+t1) < F(204903, 250000)
assert t1 < F(568,125) < F(91,20)
assert 1/(5*(t1+1)) > F(1,32)
assert F(29,100) < F(19,64)
assert F(200,69) < F(5,4)**5
assert sum(F(11,10)**i/factorial(i) for i in range(5)) > F(200,69)
c5 = F(351,2720)
d5 = F(2,25)
for a in (F(1,10), F(1,3), F(1,1)):
    for r in (F(1,100), F(1,5), F(1,1)):
        assert c5*d5*a**3/(r*c5+d5*a) == 351*a**3/(F(8775,2)*r+2720*a)
print("PASS exact comparison caps, compact domain, previous gain coefficient")
