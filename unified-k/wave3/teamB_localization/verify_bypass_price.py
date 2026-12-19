"""First price motion with bypasses, exact rational boxes."""
from fractions import Fraction as F
from verify_inactive_mass import K,L,bounds

def reject(box):
    (t,T),(q,Q),(c,v)=box
    C=bounds(t)[0]
    z=T*(1-c)
    if Q<=F(69,200)*C or C>L*z:return True
    mu=(1-Q)*c
    b=(t+1-Q+(C-1-t)/v)/(K*Q)
    b=max(b,(1-(1-q)/c)/q)
    if b>=1:return True
    D=1-mu+z-C/(2*L)-C/(L*T)
    if D<=0:return True
    H=(C/Q+C/D)/(L-C/Q)
    a=C/L
    if 1-mu+a/2-a/T<=0:return True
    Hs=a/(1-mu+a/2-a/T)
    H=max(H,Hs)
    e=z-q*c*Hs
    A=c*C*(1+H)
    if A>K*e*(1-b):return True
    # (Q1+R+f) A <= f K Q1 e
    return (1+min(1+F(50,63)*c/(1-c),q/((1-q)*(1-c))))*A>K*e

todo=[((F(9,40),F(11,10)),(F(9,20),F(1)),(F(1,5),F(3,5)))]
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
print('PASS price',n)
