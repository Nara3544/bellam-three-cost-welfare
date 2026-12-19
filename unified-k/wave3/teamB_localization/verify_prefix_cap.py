"""Rational exclusion of prefix gain >= 3/10 at the last strict split."""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
K=Q(91,20)
B=Q(1,10)

@lru_cache(None)
def exp_lower(z):
    return sum(z**i/factorial(i) for i in range(11))

@lru_cache(None)
def log_lower(z,r):
    y=z/(z+2*r)
    return 2*sum(y**i/i for i in range(1,64,2))

T=Q(3,10)

def check(box):
    (z,Z),(s,S)=box
    if Z<=T+B:return True
    if not z:return False
    low=(exp_lower(z)-1-z)/K
    if low>=S:return True
    H=log_lower(z,S)
    D=s+T
    if D*H/K+s-S/D>0:return True
    def endpoint(t):
        L=s+t
        c=L/Z+1-1/L
        return L*(H+1+1/Z)/K-t+min(low*c,S*c)>0
    return endpoint(T) and endpoint(Z-B)

todo=[((Q(0),Q(4)),(Q(0),Q(1)))]
n=0
while todo:
    box=todo.pop()
    n+=1
    if check(box):continue
    i=0 if box[0][1]-box[0][0]>=4*(box[1][1]-box[1][0]) else 1
    a,b=box[i]
    if b-a<Q(1,100000):raise ValueError(box)
    m=(a+b)/2
    for span in ((a,m),(m,b)):
        todo.append(box[:i]+(span,)+box[i+1:])
print('PASS',n)
