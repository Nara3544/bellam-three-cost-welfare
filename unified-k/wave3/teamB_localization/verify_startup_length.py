"""Rational lower bound on the first active hole length when K<=501/124."""
from fractions import Fraction as F

K=F(501,124)
L=1+K

def reject(t,T):
    term=C=F(1)
    for j in range(1,12):
        term*=t/j
        C+=term
    h=max(C/59,(C-1-t)/(K-t))
    z=T*(1-h)
    if C>L*z or C>=L:return True
    D=1+z-C/(2*L)-C/(L*T)
    if D<=0:return True
    H=(C+C/D)/(L-C)
    E=K*(z-h*H)
    return E<=0 or h*C*(1+H)>F(16500,284089)*E

def verify_length():
    if not __debug__:raise RuntimeError('assertions required')
    todo=[(F(9,40),F(11,10))]
    n=0
    while todo:
        t,T=todo.pop()
        n+=1
        if reject(t,T):continue
        if T-t<F(1,10**6):raise ValueError((t,T))
        m=(t+T)/2
        todo.extend(((t,m),(m,T)))
    print('PASS length',n,flush=True)

if __name__=='__main__':
    verify_length()
