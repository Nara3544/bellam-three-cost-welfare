"""Exact rational upper bound for c1 in the inactive weak-record case."""
from fractions import Fraction as F
from functools import lru_cache
K=F(91,20)
@lru_cache(None)
def exp_lo(x):
    term=s=F(1)
    for i in range(1,10):
        term*=x/i
        s+=term
    return s

def reject(box):
    (t,T),(c,v),(u,U)=box
    q,Q=1-U,1-u
    C=exp_lo(t)
    B=C/(1-c)
    R=c*q/(1-c)
    b=max((t+u+(C-1-t)/v)/(K*Q),1-F(17,20)*U/R)
    if b>=1 or 4*(1+b)*u*C>=K*Q**2*(1-b)**2:return True
    d=max((C-1-t+c*(t+u))/(1-c),K*(R-F(17,20)*U))
    # second d bound uses kappa only after scaling by actual K
    delta=d/K
    a=B/(1+K)
    if a>T:return True
    H=a/(v*Q/(1-v)+1+a/2-a/T)
    e=T-R*H
    if e<=0 or R*C*(1+H)>=K*Q**2*e*(1-b):return True
    hmax=(T+T*T/4+U*e-B/K)/delta
    return hmax<=0 or 4*(1+b)*u*C*(1+hmax)>=K*Q**2*(1-b)**2*hmax

todo=[((F(9,40),F(11,10)),(F(18,100),F(3,5)),(F(0),F(13,50)))]
count=0
while todo:
    box=todo.pop()
    count+=1
    if reject(box):continue
    i=max(range(3),key=lambda j:(box[j][1]-box[j][0])*(1,2,3)[j])
    a,b=box[i]
    if b-a<F(1,100000):raise ValueError(box)
    m=(a+b)/2
    for interval in ((a,m),(m,b)):
        todo.append(box[:i]+(interval,)+box[i+1:])
print('PASS',count)
