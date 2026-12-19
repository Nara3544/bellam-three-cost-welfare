"""Inactive mass transfer, exact subdivision."""
from fractions import Fraction as F
from verify_inactive_mass import K,L,bounds

def reject(box):
    (t,T),(q,Q),(c,b)=box
    C=bounds(t)[0]
    z=T*(1-c)
    if q>F(69,200)*bounds(T)[1] or C>=3*Q or C>L*z:return True
    h=(C-1-t+t*c+(1-Q)*c)/(K*Q)
    if h>=b:return True
    mu=(1-Q)*c
    D=1-mu+z-C/(2*L)-C/(L*T)
    if D<=0:return True
    H=(C/Q+C/D)/(L-C/Q)
    beta=h+(max(c,h)-h)/L
    N=K*(1-h/b)
    W=max(F(0),1-N*z/C)**2*C/(L*D)
    return beta*C*(1+H)>N*(z-q*(h*H+max(F(0),c-h)*W))

todo=[((F(9,40),F(11,10)),(F(9,20),F(1)),(F(0),F(3,5)))]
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
print('PASS block',n)
