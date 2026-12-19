"""Exclude a single live root edge using only rational bounds."""
from fractions import Fraction as R
K=R(91,20)

def reject(box):
    (b,B),(u,U),(q,Q)=box
    if b>=1 or Q*(1+K)<=1:return True
    C=1/(1-b)
    z=B*(1-u)
    if C>(K+1)*z:return True
    n=C/z
    d0=b*b*C+b*u
    mu=d0*(1-Q)/((1+K)*Q-1)
    d=d0+mu
    D=U-mu
    if d>=K*Q*U or D<=0:return True
    if (K+1-C/Q)*K*z<d*(C/Q+C/D):return True
    return n*q*u+d>K*D

todo=[((R(0),R(1)),)*3]
count=0
while todo:
    box=todo.pop()
    count+=1
    if reject(box):continue
    i=max(range(3),key=lambda j:box[j][1]-box[j][0])
    a,b=box[i]
    if b-a<R(1,10000):raise ValueError(box)
    m=(a+b)/2
    for interval in ((a,m),(m,b)):
        todo.append(box[:i]+(interval,)+box[i+1:])
print("PASS",count)
