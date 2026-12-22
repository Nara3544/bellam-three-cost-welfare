from fractions import Fraction as Q
from math import comb
N=7
c=Q(0)
for n in range(3,N+1):
    h=Q(n-2,2*(n-1))
    assert c<h
    c=h*h/(4*(h-c))
    assert 0<c<=h/2
assert c==Q(92125,571056)
assert Q(comb(N,3),N**3)==Q(5,49)
assert 1-Q(9,16*N)>Q(9,10)
t=Q(9,16)
from math import factorial
assert t**11 / factorial(11) / (1-t/12) < Q(1,10**9)
U=Q(817566823906909671,10**18)
T=Q(448146,100000)
assert U<T/(1+T)<Q(204903,250000)
assert Q(81,14560)>Q(1,256) and Q(8281,180)<128
assert Q(91,20)*Q(14,25)<3 and Q(13,50)*Q(91,20)*Q(14,25)<1
assert Q(7,32)<=Q(9,40) and Q(14,25)<=Q(9,16)
Ks=Q(22718,5000)
assert T<Ks<Q(204903,45097)
assert sum((71,269,1197,3423,7349,3085,1185,535,317,177,125)) == 17733
print('PASS exact N=7 coefficient, witness cap, exp tail and domain constants')
