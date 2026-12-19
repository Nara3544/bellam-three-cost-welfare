"""Rational exclusion of initial block gain >= 1/10 with a strict split."""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache

B=Q(1,10)

@lru_cache(None)
def exp_lower(z):
    return sum(z**i/factorial(i) for i in range(11))

@lru_cache(None)
def log_lower(z,r):
    y=z/(z+2*r)
    return 2*sum(y**i/i for i in range(1,64,2))

T=Q(1,10)
M=Q(17,100)

def check(box,K,m):
    (z,Z),(s,S)=box
    if Z<=T+B:return True
    if not z:return False
    low=(exp_lower(z)-1-z)/K
    for _ in range(5):
        if low>=S:return True
        # The exponential of the hazard bound minus z increases in z.
        p=min(z,M)/(1-low)+max(0,z-M)/(1-max(s,low)) if s<1 else z/(1-low)
        if m:p+=p**2/(2*m)
        if p>=4:return True
        low=(exp_lower(Q(int(p*100000),100000))-1-z)/K
        low=max(Q(0),Q(int(low*100000),100000))
    if low>=S:return True
    if z>=1:return True
    P=T/S

    D=s+T
    if ((S+T)*P+z-T)/K+s-S/D>0:return True
    low=max(low,D*(((S+T)*P+z-T)/K+s))
    if low>=S:return True
    low=Q(int(low*100000),100000)
    H=log_lower(z,S)
    if m:H+=H**2/(2*m)
    if z>T:
        tail=log_lower(z-T,S+T)
        H=max(H,P+tail)

    E=min(1-T,Z-T,(Z-low*H)/(1-low))
    if E<0:return True
    for _ in range(4):
        v=((1+z)/K+low)/(1-low)
        s0=low+(low**2*v*(1+H)+(1-E*S/(S+T))*low*T/S)/(1+E)
        if low*v*(1+H)+low*T/S**2*(1-E*S/(S+T))>(1-low/S)*(1+E):return True
        if s0>=S:return True
        p=min(z,M)/(1-s0)+max(0,z-M)/(1-max(s,s0))
        if m:p+=p*p/(2*m)
        if p>=4:return True
        low=max(low,Q(int(100000*(exp_lower(Q(int(100000*p),100000))-1-z)/K),100000))
        if low>=S:return True
    a=min(1,D*(T+z*(1+T)/(S+z))/(Z-T))
    def test(t,extra):
        L=s+t
        c=L/Z+1-1/L+a*(1/Z+1/L)
        return (L*P+max(B,z-t)+(L+a)*(1+1/Z))/K-t-a+min(low*c,S*c)+(L+a)*extra/Z>0
    tmax=min(M,Z-B)
    def done(extra):
        return test(T,extra) and test(tmax,extra) and (not T<z-B<tmax or test(z-B,extra))
    if done(0):return True
    extra=low*T*(1/S-1/D) if S<D else Q(0)
    return done(extra)

if not __debug__:
    raise RuntimeError("Assertions required")
for odds,m in [(455,8),(444,11),(436,0)]:
    K=Q(odds,100)
    todo=[((Q(0),Q(4)),(Q(0),Q(1)))]
    n=0
    while todo:
        box=todo.pop()
        n+=1
        if check(box,K,m):continue
        i=0 if box[0][1]-box[0][0]>=4*(box[1][1]-box[1][0]) else 1
        a,b=box[i]
        if b-a<Q(1,100000):raise ValueError(box)
        mid=(a+b)/2
        for span in ((a,mid),(mid,b)):
            todo.append(box[:i]+(span,)+box[i+1:])
    print('PASS',n)
