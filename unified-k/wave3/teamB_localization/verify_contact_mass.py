"""All live counts. Exact arithmetic."""
from fractions import Fraction as F
from verify_inactive_mass import K,L,bounds
def reject(box):
    (t,T),(q,Q),(c,v)=box
    C=bounds(t)[0]
    z=T*(1-c)
    if Q<=F(69,200)*C or C>L*z:return True
    first=extra=F(0)
    for _ in range(9):
        mu=(1-Q)*first+extra
        h=(C-1-t+t*c+mu)/(K*Q)
        if h>=v or mu>=v:return True
        D=1-mu+z-C/(2*L)-C/(L*T)
        if D<=0:return True
        P=C/Q*(1+(1-Q)*(h+(v-h)/L)/(v-mu))
        if P>=L:return True
        H=(P+C/D)/(L-P)
        E=K*(z-q*h*H)
        if E<=0:return True
        r=h*C*(1+H)/E
        if 4*r>1:return True
        from math import isqrt
        root=F(1+isqrt(int((1-4*r)*10**12)),10**6)
        first=F(int(2*h/(1+root)*10**6),10**6)
        if first>v:return True
        Hmax=(K*z-4*h*C)/(4*h*C+K*q*h)
        if Hmax<=0:return True
        y=4*h*C*(1+1/Hmax)/(K*Q)
        loss=v*(1-2*F(isqrt(int(r*10**12)),10**6))
        u=max(0,1-Q-Q*loss/y)
        if first+u*y>v:return True
        extra=F(int(y*u*u*500000),10**6)
    return False

todo=[((F(9,40),F(11,10)),(F(9,20),F(57,100)),(F(0),F(31,100)))]
n=0
while todo:
    box=todo.pop()
    n+=1
    if reject(box):continue
    i=max(range(3),key=lambda j:box[j][1]-box[j][0])
    a,b=box[i]
    if b-a<F(1,100000):raise ValueError(box)
    m=(a+b)/2
    for interval in ((a,m),(m,b)):
        todo.append(box[:i]+(interval,)+box[i+1:])
print('PASS contact',n)
