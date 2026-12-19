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
    z=T*(1-c)
    if Q<=F(69,200)*C or C>L*z:return True
    first=extra=W=bonus=F(0)
    Z=C/L
    for _ in range(16):
        mu=(1-Q)*first+extra
        h=(C-1-t+t*c+mu)/(K*Q)
        if h>=v or mu>=v:return True
        D=1-mu+z-C/(2*L)-C/(L*T)
        if D<=0:return True
        P=C/Q*(1+(1-Q)*(h+(v-h)/L)/(v-mu))
        x=F(int(mu/v*10**6),10**6)
        if x>=1:return True
        ph=phi
        if x*x+2*a*x>=a and x>0:
            ph=max(ph,(1+a/x)/(1-x))
        P=max(P,C/Q*(1+(1-Q)*ph/(Q*L)))
        P=C/Q+(P-C/Q)/(1-bonus)
        if P>=L:return True
        tau=C/(2*L*(1-mu+z)-C)
        J=2*tau*(1+tau*tau/3+tau**4/5)
        J=F(int(J*10**7),10**7)
        if J>=T:return True
        joint=L*J*T/(T-J)
        H=(P+max(C/D,joint))/(L-P)
        den=1-mu+Z/2-Z/T
        if den<=0:return True
        W=max(W,Z/den)
        vv=Z/(2*(1-mu)+Z)
        jw=2*vv*(1+vv**2/3+vv**4/5)
        if jw>=T:return True
        W=max(W,T*jw/(T-jw))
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
        if K*x*x>=a and x>0:room=min(room,K*(1-x)-(1-Q)-a/x)
        if room<=0:return True
        charge=max(charge,C*(1-Q)*ph/(Q*L*room))
        if charge>=1:return True
        H=max(H,(W+charge)/(1-charge))
        E=K*(z-q*(h*H+max(0,first-h)*W))
        Z=max(Z,F(int((C-1+mu)/(1+K*K*Q/(4*C*(1+H)+K*Q*H))*10**6),10**6))
        if Z>z:return True
        if E<=0:return True
        r=h*C*(1+H)/E
        if 4*r>1:return True

        root=F(1+isqrt(int((1-4*r)*10**12)),10**6)
        if v-mu-q*h<=q*v:
            bonus=max(bonus,F(int((1-Q)*max(0,1-root)/(2*L*(1-x))*10**6),10**6))
            if bonus>=1:return True
        first=F(int(2*h/(1+root)*10**6),10**6)
        if first>v:return True
        Hmax=(K*(z-q*max(first-h,0)*W)-4*h*C)/(4*h*C+K*q*h)
        if Hmax<=0:return True
        y=4*h*C*(1+1/Hmax)/(K*Q)
        charge*=1+1/Hmax
        if charge>=1:return True
        y+=charge*max(0,y-v+first)**2/((1-charge)*y)
        loss=min(v,E*(1+root)/(2*C*(1+H)))*(1-2*F(isqrt(int(r*10**12)),10**6))
        ceiling=min(1-first,K/(K+1+H)-first,(v-first+Q*loss)/(1-Q))
        if ceiling<=0:return True
        total=K*z/(C*(1+H))
        room=K*(z-q*first*W)/(C*(1+H))
        if room<=2*first:return True
        ratio=F(int(first/ceiling*10**6),10**6)
        if total<first*(2+ratio)*(1+q*ratio) or room<first*(2+ratio):return True
        y=max(y,F(int(first**2/(room-2*first)*10**6),10**6))
        cap=min(total/((2+ratio)*(1+q*ratio)),room/(2+ratio))
        loss=min(loss,cap*(1-2*F(isqrt(int(r*10**12)),10**6)))
        u=max(0,1-Q-Q*loss/y)
        if first+u*y>v:return True
        extra=F(int(y*u*u*(1+u/3)*500000),10**6)
    return False

todo=[((F(9,40),F(11,10)),(F(597,1000),F(299,500)),(F(0),F(31,100)))]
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
print('PASS harmonic',n)
