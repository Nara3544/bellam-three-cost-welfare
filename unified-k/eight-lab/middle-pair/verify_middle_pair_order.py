"""Exact independent spot checks for the middle-pair proof, not domain coverage."""
from fractions import Fraction as Q
from math import prod
from random import Random

RNG=Random(141012)

def n(a,t,r,D,diff=0):
    # Raw prefix recursion, analytic Taylor coefficients up to degree diff.
    e=r+sum(a)+t
    q=[e-D]+([Q(1)] if diff else [])+[Q(0)]*max(0,diff-1)
    for j,b in enumerate(a):
        h=b*prod(1-z for z in a[j+1:])
        y=h*(1-t);g=b-y
        child=n(a[:j],y,r,D,diff)
        power=1
        for k in range(diff+1):
            q[k]+=g*power*child[k]
            if k<diff:q[k+1]+=h*power*child[k]
            power=-h*power
    for k in range(diff+1):
        q[k]=(q[k]-(q[k-1] if k else 0))/e
    return q

def n0(a,t,r,D):
    return n(a,t,r,D)[0]

def score(a,r,D):
    return sum(b*n0(a[:i],0,r,D) for i,b in enumerate(a))

def tree(a,r):
    G,H=Q(0),Q(0)
    def visit(i,t,m):
        nonlocal G,H
        den=r+sum(a[:i])+t
        weight=m/den;G+=m;H+=weight
        prod1=Q(1)-t
        for j in reversed(range(i)):
            b=a[j];y=b*prod1;g=b-y
            if g:
                visit(j,y,weight*g)
            prod1*=1-b
    for i,b in enumerate(a):
        visit(i,0,b)
    return G,H

def odds(a,r):
    q=prod(1-b for b in a);c=(1+r)/q;d=c-1-r-sum(a)
    G,H=tree(a,r)
    return (c+d*H)/G

def check(a,u,v,w,z,r,K=None):
    assert v<u and v<=w and max(a+[u,v,w,z])<=Q(3,10)
    full=a+[u,v,w,z]; switched=a+[v,u,w,z];A=sum(full)
    if A>Q(403,512):return False
    if K is None:
        K=odds(full,r)
        if K>Q(91,20):return False
    q=prod(1-b for b in full);d=(1+r)*(1/q-1)-A
    D=d/K
    if D>r:return False
    npre=lambda s:n0(a,s,r,D)
    e=r+sum(a); t=1-w; E=e+u+v+w
    Y=1-(1-u)*(1-v)*t
    H=E-D+(e+Y)*npre(Y)-(e+Y)+D
    def M(u,v):
        y=u*(1-v)*t; j=u+(1-u)*v*t; x=u*(1-v*t)
        c=v*w*u*v*t/(e+u+v*t)
        return (u-y)*npre(y)+v*w*npre(j)+c*(1+npre(x)-npre(j))
    assert E*n0(a+[u,v],w,r,D)==H+M(u,v)
    assert E*n0(a+[v,u],w,r,D)==H+M(v,u)
    J=u+(1-u)*v*t
    for place in [Q(0),J/3,2*J/3,J]:
        _,slope,curvature,third=n(a,place,r,D,3)
        assert slope>0 and curvature<0 and third>0
    g,h=tree(full,r); gp,hp=tree(switched,r)
    ds=score(switched,r,D)-score(full,r,D)
    assert ds==gp-g-D*(hp-h)
    F=(npre(v)-npre(0))/v-(npre(u)-npre(0))/u
    wloss=w*(npre(u*(1-v))-npre(v*(1-u)))/(e+u+v)
    direct=z*t*(npre(u*(1-v)*t)-npre(v*(1-u)*t))/E
    ys=u*(1-v)*t; yv=v*(1-u)*t
    sec=lambda a,b:(npre(b)-npre(a))/(b-a)
    transport=z*w*(sec(yv,yv+u)-sec(ys,ys+v))/E
    zloss=z*(M(u,v)-M(v,u))/(u*v*E)
    chain=zloss-direct-transport
    assert ds/(u*v)==F-wloss-zloss
    assert F>0 and ds/(u*v)>=Q(43,490)*F
    assert wloss<=w*F
    assert direct<=z*e*F/(E*(1-u)*(1-v))
    assert transport<=z*w*F/(E*(1-u)**2)
    assert chain<=50*z*v*w*F/(49*E)
    return True

def run():
    checked=near_tie=own=0
    while checked<160:
        p=sorted(Q(RNG.randrange(1,170),1000) for _ in range(3))
        v=Q(RNG.randrange(1,120),1000)
        u=v+(Q(1,10**10) if checked%5==0 else Q(RNG.randrange(1,120),1000))
        w=v+Q(RNG.randrange(1,120),1000);z=w+Q(RNG.randrange(1,40),1000)
        r=Q(RNG.randrange(19,235),1000)
        if max(u,v,w,z)>Q(3,10):continue
        if check(p,u,v,w,z,r,Q(91,20)):
            if checked%5==0:near_tie+=1
            checked+=1
    # Rational searches with own odds in the certified range near a known eight-cost minimizer.
    points=[Q(x,100000) for x in [4761,5984,6920,7606,8135,8577,8981]]
    for _ in range(75):
        p=[points[j]+Q(RNG.randrange(-5,6),100000) for j in range(3)]
        u=points[4]+Q(RNG.randrange(-40,41),100000); v=points[3]+Q(RNG.randrange(-40,41),100000)
        w=points[5]+Q(RNG.randrange(-40,41),100000);z=points[6]+Q(RNG.randrange(-40,41),100000)
        own+=check(p,u,v,w,z,Q(909,10000))
    assert own>0
    print("PASS",checked,"fixed-K cases, including",near_tie,"near ties;",own,"own-odds cases")
if __name__=="__main__":run()
