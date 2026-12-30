"""Exact checks of the free-prefix Hessians and the two-selection expansion.
All three independent calculations below use rational arithmetic.
"""
import sys,itertools,random
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'wide'))
from direct import J,R,direct

def data(r,a):
    v,P=[R(0)],[R(1)]
    for b in a:
        v.append(v[-1]+b)
        P.append(P[-1]*(1-b))
    return v,P

def tree(r,a,K,u,w):
    """Actual moving row recurrence with an infinitesimal prefix of length B."""
    v,P=data(r,a)
    dx=u+w
    r=J(r,dx,dx*dx/(1+r))
    B=J(0,-u)
    C=(1+r)*(1+B+B*B/2)/P[-1]
    Q=r+B+v[-1]
    d=C-1-Q
    k=K-d/r
    def W(i,t):
        if not i:
            return -d+k*B*B/2+t*(k*B+(d/(r*r)-k)*B*B/2)
        b=a[i-1]
        y=b*(1-t)
        return W(i-1,b+(1-b)*t)+b*t*(K+W(i-1,y)/(r+B+v[i-1]+y))
    return (1+Q-W(len(a),R(1))).y

def moments(r,a,major):
    """Depth expansion with all coordinates shifted together."""
    v,P=data(r,a)
    H=J()
    G=J()
    # J and Z use only paths for which there is room to add a selection.
    Y=J(1)
    Z=J()
    def step(i,t,o,h,paid):
        nonlocal H,G,Y,Z
        if i==0:
            if o:
                H+=h
                G+=h*paid
                if not major or o<2:Y+=t*h;Z+=(1-t)*h
            return
        u=a[i-1]
        y=u*(1-t)
        step(i-1,t+y,o,h,paid)
        if t and (not major or o<2):
            b=J(r+v[i-1]+y,1)
            step(i-1,y,o+1,h*t*u/b,b)
    step(len(a),R(1),0,J(1),J())
    return H,G,Y,Z

def mat(r,a,K,major):
    v,P=data(r,a)
    H,G,Y,Z=moments(r,a,major)
    g=1/P[-1];al=g-1;de=al-v[-1];d=(1+r)*al-v[-1]
    k=K-d/r
    M=1+H.c
    p=(g+al*H.c+d*H.x-K*G.x)/(1+r)
    aa=(r-1)*g*M+(2*g+d/r**2)*Y.c-k*Z.c
    ab=-g*(M+r*H.x)+k*Y.x+de*Y.c/r**2
    cc=d*H.y+2*al*H.x-K*G.y
    return aa+p,ab+p,cc+p

def pairs(r,a,K):
    """Matrix difference using exactly the first two selected branches.
    V2 and V3 are restored here for an identity rather than an inequality.
    """
    v,P=data(r,a)
    g=1/P[-1];al=g-1;de=al-v[-1];d=(1+r)*al-v[-1]
    m=K*r-d
    ac=(-(1+r)*(1+K)-v[-1],-1-K,0)
    bc=(0,r*(1+K)-de,-2*al)
    c=(0,0,2*d)
    result=[R(0)]*3
    G3=J()
    def row(n,t):
        if not n:return J(1),J()
        b=a[n-1];y=b*(1-t)
        u,g0=row(n-1,t+y)
        h,z=row(n-1,y)
        q=J(r+v[n-1]+y,1)
        return u+b*t*h/q,g0+b*t*(1+z/q)
    for i,b in enumerate(a):
        p=r/(r+v[i])
        for j in range(i):
            t=1-P[i]/P[j+1]
            if not t or not a[j] or not b:continue
            z=a[j]*(1-t);y=v[j]+z;q=r+y
            h,G=row(j,z)
            G3+=b*a[j]*t*G/(J(q,1)*J(r+v[i],1))
            f=b*a[j]*t/(r+v[i])
            s=r/q
            l=p+s;u=1-s
            base=((2*g*r*r+d)*u-m*(s-r*u),u*(de-m*l),0)
            for k in range(3):
                A=r*r*(ac[k]+al/(1+r))
                B=r*(bc[k]-d/(1+r))
                C=c[k]
                result[k]+=f*(base[k]+(h.c-1)/q*(A+l*B+(p*p+p*s+s*s)*C)
                                     -r*h.x/q*(B+l*C)+r*r*h.y/(2*q)*C)/r**2
    return tuple(t-K*G3.x/(1+r)-(k==2)*K*G3.y for k,t in enumerate(result))

def main():
    rng=random.Random(8442)
    directions=[(R(1),R(0)),(R(0),R(1)),(R(1),R(1)),(R(-7,11),R(8,5))]
    n0=count=0
    for n in range(1,9):
        for rep in range(4):
            a=[R(rng.randint(rep%2,20),96) for _ in range(n)]
            if rep==0:a[0]=R(0)
            if rep%2:a.sort()
            r=R(rng.randint(2,31),100)
            for K in (R(403,100),R(436,100)):
                M=mat(r,a,K,False)
                N=mat(r,a,K,True)
                assert pairs(r,a,K)==tuple(i-j for i,j in zip(M,N))
                for u,w in directions:
                    def value(H):return H[0]*u*u+2*H[1]*u*w+H[2]*w*w
                    assert value(M)==tree(r,a,K,u,w)
                    assert value(N)==direct(r,a,K,u+w,-u,[R(0)]*n)
                    count+=2
                n0+=1
    print('PASS exact rational endpoint directional derivatives',count,'and two-selection matrix identities',n0)

if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    main()

