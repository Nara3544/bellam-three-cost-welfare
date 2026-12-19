"""Outward rational test for a terminal plateau of arbitrary length."""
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

def check(box):
    (z,Z),(x,X)=box
    inv=exp_lower(z)
    if inv>(K+1)*Z or inv-1-Z>=K*(1-x):return True
    if z<=B:return False
    t=z-B
    diff=((K+1)*Z-inv)/t
    return ((1-X+t)*log_lower(z,1-x)+inv/Z
            - max(0,X-t*(1+1/Z))*diff>K*X)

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
