"""Rational exclusion of prefix gain >= 13/50 at the last strict split."""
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

T=Q(13,50)

def check(box):
    (z,Z),(s,S)=box
    if Z<=T+B:return True
    if not z:return False
    low=(exp_lower(z)-1-z)/K
    for _ in range(5):
        if low>=S:return True
        # exp(z/(1-low))-1-z increasing in z
        p=z/(1-low)
        if p>=4:return True
        low=(exp_lower(Q(int(p*100000),100000))-1-z)/K
        low=max(Q(0),Q(int(low*100000),100000))
    if low>=S:return True
    H=log_lower(z,S)
    D=s+T
    if D*H/K+s-S/D>0:return True
    if Z>T:
        a=min(1,D*T/(Z-T))
        def stronger(t):
            L=s+t
            c=L/Z+1-1/L+a*(1/Z+1/L)
            return L*(H+1+1/Z)/K-t+a*((1+1/Z)/K-1)+min(low*c,S*c)>0
        if stronger(T) and stronger(Z-B):return True
        if low>=1:return False
        # deficit relative to Nmin/K at same h; integrate pointwise lower bound
        extra=Q(0)
        for i in range(1,13):
            p=T*i/12
            V=S+(1-S)*p/(1-low+p)
            # upper at p endpoint via monotonicity
            f=lambda h:1-h/D-(S+p-h)/V
            extra+=max(0,min(f(low),f(S)))*T/12
        for i in range(1,25):
            p=z*i/24
            v=1-(1-S)*exp_lower((z-p)/(1-low))/(1+Z+K*S)
            if v<=0:return True
            H+=z/24*max(0,1/v-1/(S+p-z/24))
        def more(t):
            L=s+t
            c=L/Z+1-1/L+a*(1/Z+1/L)
            return L*(H+1+1/Z)/K-t+a*((1+1/Z)/K-1)+min(low*c,S*c)+(L+a)*extra/Z>0
        if more(T) and more(Z-B):return True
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
