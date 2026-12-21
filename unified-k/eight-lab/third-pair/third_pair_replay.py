"""Exact third-pair swap tree/prefix reconstruction, standard library only."""
from fractions import Fraction as Q
from random import Random
from math import prod

def tail(b,c,r,s):
    d=r+b+c
    p1=b*c+b*(1-c)*s
    p2=c*s
    p3=b*c*(1-s)
    w1=p1/(r+b-p1)
    w2=p2/(d-p2)
    w3=w2*p3/(r+b-p3)
    H=1+w1+w2+w3
    G=p1+p2+w2*p3
    return H,G

def pair(b,c,u,v,r,t):
    d=r+b+c
    y=u*(1-v)*t
    z=v*t
    j=u+(1-u)*z
    h=u*(1-z)
    w1=(u-y)/(d+y)
    w2=(v-z)/(d+u+z)
    w3=w2*u*z/(d+h)
    weights=(w1,w2,w3)
    H,G=zip(*(tail(b,c,r,i) for i in (y,j,h)))
    return sum(w*h for w,h in zip(weights,H)), u-y+v-z+w2*u*z+sum(w*g for w,g in zip(weights,G))

def tree(a,r):
    p=[sum(a[:i]) for i in range(len(a))]
    def rec(j,z,w):
        H=G=0
        for i in range(j):
            s=(1-z)*prod(1-ai for ai in a[i+1:j])
            zz=a[i]*s; gw=w*(a[i]-zz); nw=gw/(r+p[i]+zz)
            h,g=rec(i,zz,nw)
            H+=nw+h; G+=gw+g
        return H,G
    return rec(len(a),Q(1),Q(1))

def replay(a,r):
    b,c,u,v=a[:4]
    A=sum(a);L=b+c; d=r+L; n=len(a)
    R=u*v*(u-v)/(d*(d+u)*(d+v)); U=(1-u)*(1-v); S=sum(a[4:])
    z0=pair(b,c,u,v,r,Q(0)); z1=pair(b,c,v,u,r,Q(0))
    hroot=z1[0]-z0[0]; groot=z1[1]-z0[1]
    assert hroot < 0
    assert groot > 0
    nH=nG=flow=Q(0)
    def rec(j,z,w):
        if j<n:
            nonlocal nH,nG,flow
            t=(1-z)*prod(1-a_i for a_i in a[4:j])
            h0,g0=pair(b,c,u,v,r,t); h1,g1=pair(b,c,v,u,r,t)
            T=(d+u+v+1-t)/U
            assert g1-g0 >= -groot*T
            nH+=w*(h1-h0);nG+=w*(g1-g0);flow+=w*(d+u+v+1-t)
        for i in range(4,j):
            s=(1-z)*prod(1-a_i for a_i in a[i+1:j])
            zz=a[i]*s; nw=w*(a[i]-zz)/(r+sum(a[:i])+zz)
            rec(i,zz,nw)
    rec(n,Q(1),Q(1))
    assert flow==S
    H,G=tree(a,r);H2,G2=tree([b,c,v,u]+a[4:],r)
    assert (H2-H,G2-G)==(hroot+nH,groot+nG)
    assert H2 < H and G2 > G

if __name__=='__main__':
    if not __debug__: raise RuntimeError("assertions required")
    rng=Random(1441)
    for _ in range(90):
        a=[Q(rng.randint(1,55),500) for i in range(7)]
        a[2],a[3]=max(a[2:4]),min(a[2:4])
        if a[2]==a[3]: a[2]+=Q(1,1000)
        r=Q(rng.randint(19,234),1000)
        replay(a,r)
    print("PASS 90 exact third-pair tree, local comparison and flow replays")
