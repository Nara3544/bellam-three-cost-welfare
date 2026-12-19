from fractions import Fraction as R
from math import factorial
from itertools import product

E=sum(R(1,factorial(i)) for i in range(6))
a=3/E
b=R(111,20)/E-1
assert max(a,(a+b)**2/4)<R(6,5)
r=R(6,23)
assert (1-r)*(r-R(3,20))/r**2==R(289,240)>R(6,5)
count=0
for A,H,Q,e,h,M in product((R(1,10),R(1,2),R(1)),repeat=6):
    T=A*(1+H)
    lhs=(h+e)*T/(Q+e)+M-T+A*Q*H/(Q+e)
    assert lhs==M+A*(h*(1+H)-Q)/(Q+e)
    if T<=M:
        assert lhs<=M*max(1,h*(1+H)/Q)
    count+=1
print('PASS constants and',count,'cancellations')
