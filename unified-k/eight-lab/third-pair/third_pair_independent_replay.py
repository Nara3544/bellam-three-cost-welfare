from fractions import Fraction as Q
from math import prod
from random import Random
rng=Random(122)
def tail(a,r,s):
    G=H=Q(0)
    for i,b in enumerate(a):
        c=b*prod(1-z for z in a[i+1:]);y=c*(1-s);g=b-y
        W=g/(r+sum(a[:i])+y);gg,hh=tail(a[:i],r,y);G+=g+W*gg;H+=W*(1+hh)
    return G,H
def pair(b,c,u,v,r,t):
    d=r+b+c;y=u*(1-v)*t;z=v*t;j=u+(1-u)*z;k=u*(1-z)
    U=(u-y)/(d+y);V=(v-z)/(d+u+z);W=V*(u-k)/(d+k)
    G=(u-y)+(v-z)+V*(u-k);H=Q(0)
    for w,s in ((U,y),(V,j),(W,k)):
        g,h=tail([b,c],r,s);G+=w*g;H+=w*(1+h)
    return G,H
# Deterministic exact branch reconstruction in the paper's admissible domain,
# including probes at rate and hazard caps and at arbitrarily close u,v.
def check(a,r):
    b,c,u,v=a[:4]
    d=r+b+c;e=r+b;p=b*c;L=b+c;S=sum(a[4:]);U=(1-u)*(1-v)
    R=u*v*(u-v)/(d*(d+u)*(d+v));Phi=(1-c)*((1-b)*r+b*(1-b-2*c))/(e-p)
    h0=e/(e-p);alpha=c/d;beta=p/(e-p);ell0=b*(1-c)/(e-p)
    P0=pair(b,c,v,u,r,Q(0));Q0=pair(b,c,u,v,r,Q(0));g0=P0[0]-Q0[0];hroot=P0[1]-Q0[1]
    assert 0<beta<=min(d,alpha) and 0<ell0<1 and Phi>0
    assert Phi==1-d*(ell0+alpha)
    assert S/U <= sum(a)-L < Q(4,5)-L,(a,r,S/U,sum(a)-L)
    assert alpha**2*beta/Phi*(S/U)/4 < 1-S/U
    assert g0>0 and hroot<0
    def walk(j,z,w):
        diff=[Q(0),Q(0)];flow=Q(0)
        if j<len(a):
            t=(1-z)*prod(1-a[i] for i in range(4,j))
            T=(d+u+v+1-t)/U
            p1=pair(b,c,v,u,r,t);q1=pair(b,c,u,v,r,t)
            diff=[w*(p1[i]-q1[i]) for i in range(2)]
            assert diff[0] >= -w*g0*T
            assert diff[1] <= w*(-hroot+h0*alpha**2*beta*R/4)*T
            flow=w*(d+u+v+1-t)
        for k in range(4,j):
            s=(1-z)*prod(1-a[i] for i in range(k+1,j));y=a[k]*s
            w0=w*(a[k]-y)/(r+sum(a[:k])+y)
            c1,c2=walk(k,y,w0);flow+=c2
            for i in range(2):diff[i]+=c1[i]
        return diff,flow
    dflow,flow=walk(len(a),Q(1),Q(1));assert flow==S
    e0=tail(a,r,Q(1));e1=tail([b,c,v,u]+a[4:],r,Q(1))
    dG,dH=(e1[0]-e0[0],e1[1]-e0[1])
    assert (dG,dH)==(dflow[0]+g0,dflow[1]+hroot)
    assert dG>=g0*(1-S/U)>0
    assert dH <= h0*R*(-Phi*(1-S/U)+alpha**2*beta*(S/U)/4)<0
for n in range(144):
    a=[Q(rng.randint(1,200),1000) for k in range(7)]
    a=[x*Q(rng.randint(200,300),1000) for x in a] if n<24 else a
    scale=min(Q(3,10)/max(a),Q(403,512)/sum(a))
    a=[scale*x for x in a]
    u,v=sorted(a[2:4],reverse=True)
    if n%5==0: v=u-min(u/1000,Q(1,10**5))
    if u==v: v/=2
    a[2:4]=[u,v]
    aa=min(Q(3,10)/max(a),Q(403,512)/sum(a))
    a=[aa*x for x in a]
    r=Q(19,1000) if n%3==0 else Q(15,64) if n%3==1 else Q(rng.randint(20,234),1000)
    check(a,r)
print("PASS 144 independently derived exact Fraction swap and slack comparisons")
