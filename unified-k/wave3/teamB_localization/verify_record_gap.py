"""Exclude relative first-record gap >= 9/50 for inactive weak records."""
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
    g=F(18,100)
    top=T*(1-g)
    B=C/(1-c)
    R=c*q/(1-c)
    b=max((t+u+(C-1-t+g*t*(1-v))/v)/(K*Q),1-F(17,20)*U/R)
    if b>=1 or 4*(1+b)*u*C>=K*Q**2*(1-b)**2:return True
    a=B/(1+K)
    if a>top:return True
    H=a/(v*Q/(1-v)+1+a/2-a/T)
    e=top-R*H
    if e<=0 or R*C*(1+H)>=K*Q**2*e*(1-b):return True
    factor=(2+max(R,u*(1+b)/(1-b)))/(1+U)
    denom=1-u*factor*C/(K*Q**2)
    if denom<=0:return True
    factor/=denom
    for _ in range(18):
        if factor*R*C*(1+H)>K*Q**2*e:return True
        bh=1-R*C*(1+H)/(K*Q**2*e)
        if bh<b:return True
        a=max(a,R*H+factor*R*C*(1+H)/(K*Q**2),B-1-v*Q/(1-v)*(1+K*bh))
        if a>top:return True
        H=a/(v*Q/(1-v)+1+a/2-a/T)
        e=top-R*H
        if e<=0:return True
    # Radial upper bound after eliminating the leaf moment
    Hupper=(K*Q**2*top*(1-b)-R*C)/(R*(C+K*Q**2*(1-b)))
    if Hupper<H:return True
    Htot=K*Q**2*e*(1-b)/(R*C)-1
    if Htot<H or 4*(1+b)*u*C*(1+Htot)>K*Q**2*(1-b)**2*Htot:return True
    delta=(C-1-t+c*(t+u)+t*g*(1-c))/((1-c)*K)
    if B/K+delta*H>top*(1+T/2)+U*e*(1-b):return True
    coeff=C/Q-1-U
    if coeff>0 and C/Q+coeff*Hupper>K*(U*(1-b)+(1+U)*bh/(1+g*(1-v)/(v*Q)))*Hupper:return True
    return C/Q**2+(C/Q**2-1)*H>K*bh*Hupper+U*K*e/R

todo=[((F(9,40),F(56,100)),(F(1,200),F(155,1000)),(F(0),F(13,50)))]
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
