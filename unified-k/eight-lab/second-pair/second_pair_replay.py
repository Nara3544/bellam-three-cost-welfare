"""Exact Fraction regression against the literal normalized tree."""
from fractions import Fraction as Q
import random

if not __debug__:
    raise RuntimeError("Enable assertions; do not run with -O")

def pair(b,u,v,d,t):
    z1=u*(1-v)*t; z2=v*t; z3=u*(1-z2)
    w1=(u-z1)/(d+z1); w2=(v-z2)/(d+u+z2); w3=w2*u*z2/(d+z3)
    args=((w1,z1),(w2,u+(1-u)*z2),(w3,z3))
    H=sum(w*d/(d-b*s) for w,s in args)
    G=u-z1+v-z2+w2*u*z2+b*sum(w*s for w,s in args)
    return H,G
def tree(a,r):
    p=[sum(a[:i]) for i in range(len(a))]
    def rec(j,z,w):
        h=g=0
        for i in range(j):
            s=1-z
            for aa in a[i+1:j]: s*=1-aa
            zz=a[i]*s; ng=w*(a[i]-zz); nw=ng/(r+p[i]+zz)
            hh,gg=rec(i,zz,nw)
            h+=nw+hh; g+=ng+gg
        return h,g
    return rec(len(a),Q(1),Q(1))
def prefix(a,r):
    b,u,v=a[:3]; n=len(a); d=r+b; V=(1-u)*(1-v); S=sum(a[3:])
    hr=gr=mass=Q(0)
    R=u*v*(u-v)/(d*(d+u)*(d+v))
    def rec(j,z,w):
        t=1-z
        for aa in a[3:j]: t*=1-aa
        h,g=pair(b,u,v,d,t); hh,gg=pair(b,v,u,d,t)
        T=(d+u+v+1-t)/V
        assert hh-h<=R*T and gg-g>=-b*d*R*T
        nonlocal hr,gr,mass
        hr+=w*(hh-h); gr+=w*(gg-g)
        if j<n: mass+=w*(d+u+v+1-t)
        for i in range(3,j):
            s=1-z
            for aa in a[i+1:j]: s*=1-aa
            zz=a[i]*s
            nw=w*(a[i]-zz)/(r+sum(a[:i])+zz)
            rec(i,zz,nw)
    rec(n,Q(1),Q(1))
    assert mass==S
    assert hr<=-R*(1-b-S/V)<0
    assert gr>=b*d*R*(1-S/V)>0
    return hr,gr
rng=random.Random(2081)
for _ in range(60):
    a=[Q(rng.randint(1,55),500) for i in range(7)]
    a[1],a[2]=max(a[1:3]),min(a[1:3])
    if a[1]==a[2]: a[1]+=Q(1,1000)
    r=Q(rng.randint(2,300),1000)
    b,u,v=a[:3]; d=r+b; R=u*v*(u-v)/(d*(d+u)*(d+v)); S=sum(a[3:])
    h,g=pair(b,u,v,d,Q(0)); hh,gg=pair(b,v,u,d,Q(0))
    root=-1+b*d*(d-b*(d+u+v))/((d-b*u)*(d-b*v))
    assert hh-h==R*root and gg-g==b*d*R
    h,g=tree(a,r); hh,gg=tree([b,v,u]+a[3:],r)
    assert prefix(a,r)==(hh-h,gg-g)
print("PASS 60 exact tree/flow and root checks")
