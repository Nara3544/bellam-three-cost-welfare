"""Rational remainder check before imposing stationarity."""
from fractions import Fraction as F
from itertools import product
K=F(91,20)
count=0
for Q,A,Z,g,l,e in product(*[[F(i,10) for i in r] for r in
        [(6,8,9),(1,3,7),(1,2,3),(1,2,5),(1,4,8),(1,2,3)]]):
    e/=4
    delta=K*Z*F(3,4)
    D=e*A*Q/(Q+e)
    original=g*(K-delta/Z)
    moved=(g-e*l)*(K-(delta-D)/(Z+e*l))
    linear=e*(A*g/Z-l*(K-delta/Z-delta*g/Z**2))
    loss=e**2*(A*g/Z/(Q+e)+(1+g/Z)*l*(delta*l/Z+A*Q/(Q+e))/(Z+e*l))
    assert moved-original==linear-loss
    count+=1
print('PASS',count)
