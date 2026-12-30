"""Rational regressions for the unrestricted comparisons and the change of variable.
The integral values in the step identities are formal inputs, not approximations.
"""
from math import comb
from check import Q,Jet,jetrow,actual,ratio,measure,prod,Random
from joint import point


def step(q,a,v,t,p,I,L,Ev,Ea):
    Z=q+a
    g=1-Ev
    j=g-v*Ev
    U=q*g-j
    x=a*(1-t)
    T=t+x
    discrete=p*(q+T)-U+a*t*(1+(p*(q+x)-U)/(q+x))
    dp=L-(1+v-q)*Ev*I
    gp=1-Ev*Ea
    Up=Z*gp-(gp-(v+a)*Ev*Ea)
    continuous=(p+dp)*(Z+t)-Up
    c1=a-1+Ea
    f=1-Ea-(Z+t)*I+a*t/(Z-a*t)
    # Direct integral on the right side of (S49).
    J0=(Z+t)*(L-(1-q)*I-1+Ea)-(a-2+(2+a)*Ea)
    B=(1-t)*c1+J0
    assert U*f+B==continuous-discrete
    # (S52) using the antiderivative from the ODE.
    w=1-U/q
    W=Z*dp-Up+U
    V=dp-a*w+W
    assert (1-t)*W+t*V-a*a*t*(1-t)*U/(q*(q+x))==continuous-discrete
    # (S47) check finite partial sums including the uncancelled last term.
    c=1-Ea
    left=right=Q(0)
    for n in range(13):
        m=a**(n+1)-(n+1)*c
        left+=(a**(n+1)*t**(n+1)-m-t*c)/Z**(n+1)
        right+=c*(Z*(t**n-1)+(n+1)*t**(n+1)-t)/Z**(n+1)
        assert left-right==m*(t**(n+1)-1)/Z**(n+1)
        c=m


def kernel(b,Z,t):
    x=b*(1-t)
    T=x+t
    S=Z+b
    def p(n,z,w):
        return z*w**n+(n+1)*w**(n+1)-z-w
    for n in range(1,13):
        left=p(n,Z,T)+b*t*p(n,Z,x)/(Z+x)
        right=sum(comb(n,k)*b**(n-k)*(1-b)**k*p(k,S,t) for k in range(n+1))
        defect=b*(n*T**(n-1)*(b+(1-b)*t*(2-t))-t*(T**n-x**n)+n*t*x**(n+1)/(Z+x))
        assert left-right==defect>=0


def endpoint(a,X):
    # Mixed t,X derivative obtained from three directional second derivatives.
    D=X-sum(a)
    assert D>0
    t=min(Q(1),D)
    dt=int(D<=1)
    def rays(rt,rx):
        return [Jet.cast(x) for x in actual(a,Jet(t,Q(rt)),-Jet(X,Q(rx)))]
    rows=[]
    for u,v,w in zip(rays(1,0),rays(0,1),rays(1,1)):
        tx=(w.e-u.e-v.e)/2
        rows.append(Jet(u.x+(D-t)*u.d,v.d+u.d+(D-t)*(tx+dt*u.e)))
    M,G=rows
    return M.x,G/M


def leading(a,X):
    assert sum(a)<X<=Q(3,2) and sum(a)<=1
    old=Q(0)
    b=Q(1);slope=Q(0)
    triples=0
    for i,t in enumerate(a):
        b*=1+t
        slope+=t*b
        z=a[:i+1]
        v=sum(z)
        D=X-v
        s=max(z)
        F=(1-s)*(1-v+s)+8*s*s*(1-v+s)**2/(9*(1+s))
        M,C=endpoint(z,X)
        assert M>=F>0
        assert old+t*b*D<=C.x<=(v*D+(v*v-s*s)/2)/F
        assert C.d>=slope
        old=C.x
        yy=min(1,1/D)
        P=[point(z,X,yy*r) for r in (0,Q(1,3),Q(1,2),1)]
        for c in (C.x,C.x+1):
            h=[(c*u-g)/D**2 for m,f,u,g in P]
            assert min(h)>=Q(11,20)*(1-v)*max(h)>=0
            assert max(h)<=2*c*v*s/D**2
            triples+=1
    return triples


def source(a,r):
    P=prod(1-x for x in a)
    R=Jet(r,Q(1))
    M,G=[Jet.cast(x) for x in actual(a,Q(1),R)]
    H=M-1
    C=(1+R)/P
    A=sum(a)
    N=C+(C-1-R-A)*H
    K=N/G
    b=-H.e/(2*H.d)
    c=-G.d/G.x
    assert 0<=c<1/(r+1)<b
    assert K.e+2*(b-c)*K.d>=2*b/(P*G.x)
    for k in (0,Q(5),K.x,Q(1000)):
        T=N-k*G
        assert T.e+2*b*T.d>=2*b/P
    return 1


def poles(a,r):
    law=measure(a)
    xsorted=sorted(law)
    old=0
    for x in xsorted:
        u,w=law[x]
        cur=w/u
        assert cur>=old
        if x<=1:old=cur
    W=[sum(u/(r+x)**j for x,(u,h) in law.items()) for j in range(5)]
    V=[sum(h/(r+x)**j for x,(u,h) in law.items()) for j in range(5)]
    for j in range(4):
        z=W[j]/W[j+1]-r
        assert 0<=z<1 and V[j]*W[j+1]>=W[j]*V[j+1]
    return len(law)


def main():
    if not __debug__:raise ValueError("requires assertions")
    rng=Random(908317)
    for i in range(64):
        x=[Q(rng.randrange(1,100),100) for _ in range(9)]
        for t in (Q(0),x[3],Q(1)):
            x[3]=t
            step(*x)
            kernel(x[1],x[0],t)
    print('PASS (S46) kernel identities',64*3*12,'(S47) boundary terms',64*3*13,
          '(S49),(S52) local gain steps',64*3)
    cases=triples=masses=jets=0
    for n in range(1,8):
        for i in range(4):
            u=[rng.randrange(1,45) for _ in range(n)]
            if i==0:u[0]=500
            if i==1:u[-1]=200
            den=sum(u)+i*50
            z=[Q(k,den) for k in u]
            for w in (Q(1,5),Q(1)):
                X=sum(z)+(Q(3,2)-sum(z))*w
                triples+=leading(z,X)
                cases+=1
            big=[Q(rng.randrange(80 if i==1 else 1,100),100) for _ in range(n)]
            masses+=poles(big,Q(3,2))
            for r in (Q(1,99),Q(2,3),Q(100)):
                jets+=source(big,r)
    print('PASS (S61)-(S66) prefixes, systems',cases,'curvature comparisons',triples)
    print('PASS unrestricted pole comparisons',masses,'original two-branch objective jets',jets)

if __name__=='__main__':main()

