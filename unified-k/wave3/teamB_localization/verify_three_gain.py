"""Exact exclusion for the last inactive cost."""
from fractions import Fraction as F
from verify_inactive_mass import K,L,bounds

def reject(box,r):
    (t,T),(q,Q),(c,v)=box
    C=bounds(t)[0]
    a=r*(1-1/bounds(T/r)[1])
    z=a*(1-c)
    d0=C-1-r*(1-1/bounds(t/r)[1])*(1-c)
    d0=max(d0,C-1-z)
    if Q<=F(69,200)*C or C>L*z:return True
    h=(d0)/(L*Q-1)
    h=max(h,1-(1-c)/q)
    if h>=min(v,F(1,5)):return True
    if q*(1-F(1,5))>1-c:return True
    mu=(1-Q)*h
    for _ in range(6):
        h=max(h,(d0+mu)/(K*Q))
        if h>=min(v,F(1,5)):return True
        D0=1-mu+z-C*(r+1)/(2*r*L)-C/(L*a)
        if D0<=0:return True
        H0=(C/Q+C/D0)/(L-C/Q)
        E=z-q*h*H0
        if E<=0:return True
        B=h*C*(1+H0)/(K*E)
        if B>=1-5*h:return True
        first=h/(1-B)
        if (1+min(1,q/(1-q)))*first*C*(1+H0)>K*z:return True
        mu=(1-Q)*first
        mu=F(int(mu*10**6),10**6)
    beta=h+max(0,c-h)/L
    # closed-form maximum with square root rounded down
    offset=q*c
    scale=1-c+offset
    from math import isqrt
    root=F(isqrt(int(offset*scale*10**12)),10**6)
    flow=(bounds(T)[1]-1-(C-1)**2/(r*bounds(T)[1]))*(scale+offset-2*root)
    if beta*C*(1+H0)>K*(1-h/v)*flow:return True
    G=(1-c)*(a+a*a/16)
    if C+d0*H0+mu*H0>K*(G+(1-q)*E/q):return True
    return False

for r,cap in [(3,0)]:
    todo=[((F(16,25),F(11,10)),(F(9,20),F(1)),(F(cap,100),F(27,100)))]
    n=0
    while todo:
        box=todo.pop()
        n+=1
        if reject(box,r):continue
        i=max(range(3),key=lambda j:box[j][1]-box[j][0])
        a,b=box[i]
        if b-a<F(1,100000):raise ValueError(box)
        m=(a+b)/2
        for interval in ((a,m),(m,b)):
            todo.append(box[:i]+(interval,)+box[i+1:])
    print('PASS three',r,cap,n)
