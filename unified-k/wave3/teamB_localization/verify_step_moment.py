from fractions import Fraction as F
from math import isqrt
from verify_inactive_mass import bounds
K=F(501,124);L=1+K
def reject(t,T,z,Z,U,u,v):
    C=bounds(t)[0];D=bounds(T)[1]
    h=max((1+z)/U,(C-1-Z)/K)
    H=(D-1-z)/4
    if H<h:return True
    A=1-h*(1+v)
    if Z+H*(1+u)<C/L or z>A*T:return True
    den=1+Z-C/(2*L)-C/(L*T)
    if den<=0:return True
    budget=T-max(F(0),z-D/L)/A
    if budget<=0:return True
    tau=C/(2*L*(1+Z)-C)
    j=2*tau*(1+tau*tau/3+tau**4/5)
    if budget<=j:return True
    mass=(C+max(C/den,L*budget*j/(budget-j)))/(L-C)
    d=1+Z/2-z/T
    if d<=0:return True
    W=z/d
    s=F(1+isqrt(int(2*A*(A*T-z)*10**12)),10**6)
    if s<z:
        M=H*(1+u)+s
        w=(z-s)/(2*M+z-s)
        W=max(W,s/M+2*w*(1+w*w/3+w**4/5)+s**3/(3*M*M*(1+M)))
    tax=max(F(0),C/K+h*max(mass,W)-A*T)
    mass=max(mass,W+tax/(1+Z))
    E=max(1+u,Z/h-mass-v*W)
    return C*(1+mass)>K*E*u/(1+u)**2
def run(U,u,v):
    todo=[(F(9,40),F(11,10),F(0),F(11,10))];n=0
    while todo:
        t,T,z,Z=todo.pop();n+=1
        if reject(t,T,z,Z,U,u,v):continue
        if max(T-t,Z-z)<F(1,100000):raise ValueError((t,T,z,Z))
        if T-t>Z-z:
            m=(t+T)/2;todo.extend([(t,m,z,Z),(m,T,z,Z)])
        else:
            m=(z+Z)/2;todo.extend([(t,T,z,m),(t,T,m,Z)])
    print('PASS',U,u,n,flush=True)
for U,u,v in [(29,225,140),(30,215,135),(24,320,185),(20,460,250)]:run(U,F(u,1000),F(v,1000))
