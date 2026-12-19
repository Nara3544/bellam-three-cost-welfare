"""All live counts. Exact arithmetic."""
from fractions import Fraction as F
from verify_inactive_mass import K,L,bounds
def reject(box):
    (t,T),(q,Q),(c,v)=box
    from math import isqrt
    C=bounds(t)[0]
    D0=C-1-t+t*c
    a=D0*(1-Q)/v
    phi=1+2*a+2*F(isqrt(int(a*(1+a)*10**12)),10**6)
    jump=(1-Q)*phi/(Q*L)
    z=T*(1-c)
    if Q<=F(69,200)*C or C>L*z:return True
    first=extra=W=F(0)
    Z=C/L
    for _ in range(12):
        mu=(1-Q)*first+extra
        h=(C-1-t+t*c+mu)/(K*Q)
        if h>=v or mu>=v:return True
        D=1-mu+z-C/(2*L)-C/(L*T)
        if D<=0:return True
        P=C/Q*(1+(1-Q)*(h+(v-h)/L)/(v-mu))
        P=max(P,C/Q*(1+jump))
        if P>=L:return True
        H=(P+C/D)/(L-P)
        den=1-mu+Z/2-Z/T
        if den<=0:return True
        W=max(W,Z/den)
        shift=F(1+isqrt(int(2*(1-c)*(z-Z)*10**12)),10**6)
        if shift<Z:
            M=v-mu+shift
            r=(Z-shift)/(2*M+Z-shift)
            W=max(W,shift/M+2*r*(1+r*r/3+r**4/5)+shift**3/(3*M*M*(1-c+M)))
        W=F(int(W*10**6),10**6)
        nb=min(L,K*(v-mu-q*h)/(q*v))
        if nb<=0:return True
        charge=(P-C/Q)/nb
        room=K-(1-Q)-2*F(isqrt(int(K*a*10**12)),10**6)
        if room<=0:return True
        charge=max(charge,C*(1-Q)*phi/(Q*L*room))
        if charge>=1:return True
        H=max(H,(W+charge)/(1-charge))
        E=K*(z-q*(h*H+max(0,first-h)*W))
        Z=max(Z,F(int((C-1+mu)/(1+K*K*Q/(4*C*(1+H)+K*Q*H))*10**6),10**6))
        if Z>z:return True
        if E<=0:return True
        r=h*C*(1+H)/E
        if 4*r>1:return True

        root=F(1+isqrt(int((1-4*r)*10**12)),10**6)
        first=F(int(2*h/(1+root)*10**6),10**6)
        if first>v:return True
        Hmax=(K*(z-q*max(first-h,0)*W)-4*h*C)/(4*h*C+K*q*h)
        if Hmax<=0:return True
        y=4*h*C*(1+1/Hmax)/(K*Q)
        charge*=1+1/Hmax
        if charge>=1:return True
        y+=charge*max(0,y-v+first)**2/((1-charge)*y)
        loss=min(v,E*(1+root)/(2*C*(1+H)))*(1-2*F(isqrt(int(r*10**12)),10**6))
        u=max(0,1-Q-Q*loss/y)
        if first+u*y>v:return True
        extra=F(int(y*u*u*(1+u/3)*500000),10**6)
    return False

todo=[((F(9,40),F(11,10)),(F(59,100),F(119,200)),(F(0),F(31,100)))]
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
print('PASS weight',n)
