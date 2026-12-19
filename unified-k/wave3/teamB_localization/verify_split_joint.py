"""Rational exclusion of prefix gain >= 17/100 at the last strict split."""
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

def witness(m,K):
    x=Q(93,100)
    a=[Q(0)]+[Q(30*m+45*i-5*i*i//m,100*m*m) for i in range(1,m+1)]
    P=[Q(1)]
    for b in a[1:]:P.append(P[-1]*(1-b))
    q=P[-1]
    d=1/q-1-x*sum(a)
    assert d<K*(1-x)
    def calc(v,i,depth):
        g=[a[j]*(x-(1-v)/P[j]) for j in range(1,i)]
        E=v+sum(g)
        n=K*E-d if i<=m else 0
        assert n>=0
        if depth:
            for j,u in enumerate(g,1):
                if u>0:n+=u*calc(1-x*P[j-1]+P[j-1]*(x*a[j]-u),j,depth-1)
        return Q(int(10**8*n/E),10**8) if i<=m else q*n
    assert calc(Q(1),m+1,4)>1

T=Q(17,100)
M=Q(3,10)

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
    P=log_lower(T,S)
    if m:P+=P**2/(2*m)
    D=s+T
    if ((S+T)*P+z-T)/K+s-S/D>0:return True
    low=max(low,D*(((S+T)*P+z-T)/K+s))
    if low>=S:return True
    low=Q(int(low*100000),100000)
    a=min(1,D*(T+z*(1+T)/(S+z))/(Z-T))
    def test(t,extra):
        L=s+t
        c=L/Z+1-1/L+a*(1/Z+1/L)
        return (L*P+max(B,z-t)+(L+a)*(1+1/Z))/K-t-a+min(low*c,S*c)+(L+a)*extra/Z>0
    tmax=min(M,Z-B)
    def done(extra):
        return test(T,extra) and test(tmax,extra) and (not T<z-B<tmax or test(z-B,extra))
    if done(0):return True
    extra=Q(0)
    for i in range(1,13):
        p=T*i/12
        V=S+(1-S)*p/(1-low+p)
        f=lambda h:1-h/D-(S+p-h)/V
        extra+=max(0,min(f(low),f(S)))*T/12
    return done(extra)

if not __debug__:
    raise RuntimeError("Assertions required")
for count,odds in [(9,444),(12,436)]:
    witness(count,Q(odds,100))
    print("PASS witness",count+1,odds)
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
