"""Necessary mass bounds at an inactive high root, exact rationals."""
from fractions import Fraction as R
from functools import lru_cache

K=R(91,20)
L=1+K

@lru_cache(None)
def bounds(x):
    term=s=R(1)
    for i in range(1,13):
        term=term*x/i
        s+=term
    return s,s+term*x/(13-x)

def reject(box):
    (t,T),(c,b)=box
    C=bounds(t)[0]
    Q=min(R(1),max(R(9,20),bounds(T)[1]/3))
    z=T*(1-c)
    if C>=L*Q or C>L*z:return True
    mu=(1-Q)*c
    d=C-1-t+t*c+mu
    h=d/(K*Q)
    if h>=b:return True
    D=1-mu+z-C/(2*L)-C/(L*T)
    if D<=0:return True
    H=(C/Q+C/D)/(L-C/Q)
    return d*H>K*z-Q or h*C*(1+H)>(1-h/b)*(K*z-d*H)

todo=[((R(0),R(2)),(R(0),R(1)))]
count=0
while todo:
    box=todo.pop()
    count+=1
    if reject(box):continue
    i=max(range(2),key=lambda j:box[j][1]-box[j][0])
    a,b=box[i]
    if b-a<R(1,100000):raise ValueError(box)
    m=(a+b)/2
    for interval in ((a,m),(m,b)):
        todo.append(box[:i]+(interval,)+box[i+1:])
print("PASS",count)
