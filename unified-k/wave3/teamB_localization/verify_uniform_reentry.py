"""Uniform upper bound on the reactivation remainder."""
from fractions import Fraction as F
from verify_inactive_mass import K,L,bounds

def reject(box):
    (t,T),(q,Q),(c,v)=box
    C=bounds(t)[0]
    z=T*(1-c)
    if C>=3*Q or C>L*z:return True
    mu=(1-Q)*c
    h=(C-1-t+t*c+mu)/(K*Q)
    if h>=v:return True
    D=1-mu+z-C/(2*L)-C/(L*T)
    if D<=0:return True
    H=(C/Q+C/D)/(L-C/Q)
    if h*C*(1+H)>K*(1-h/v)*(z-q*h*H):return True
    a=T/q
    return max(a-h*H/(1-c),a*a*(1+1/H)/4)<F(2,3)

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
print('PASS remainder',n)

step=F(3,8)
assert step-F(2,3)*step**2/(1-step)==F(9,40)
assert 1-F(2,3)/(1/step-1)==F(3,5)
