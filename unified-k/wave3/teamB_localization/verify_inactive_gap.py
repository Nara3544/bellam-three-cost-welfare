"""Uniform separation in the inactive case. Run with python3 -B."""
from fractions import Fraction as R
from verify_inactive_mass import bounds, K, L

def reject(t,T):
    C=bounds(t)[0]
    if C>L*T:return True
    d=C-1-t
    h=d/(K-t)
    z=T*(1-h)
    if C>L*z:return True
    D=1+z-C/(2*L)-C/(L*T)
    if D<=0:return True
    H=(C+C/D)/(L-C)
    # W is an upper bound on K_actual*z - d_actual*H_actual
    W=K*z-(d+t*h)*H
    B=W-h*C*(1+H)
    if B<=0:return True
    g=h*h*C*(1+H)/B
    return g>R(1,5000) and g>(1-h)*bounds(T)[1]/6500

todo=[(R(0),R(11,10))]
count=0
while todo:
    t,T=todo.pop()
    count+=1
    if reject(t,T):continue
    if T-t<R(1,1000000):raise ValueError((t,T))
    m=(t+T)/2
    todo.extend([(t,m),(m,T)])
print('PASS gap',count)
