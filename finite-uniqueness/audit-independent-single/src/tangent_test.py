"""Exact tests at profit ties, including edges that have zero weight at the tie.

Uses Fraction and derivatives, never finite differences. No claim that the
trial sellers minimize the game. Run as 'python3 -B tangent_test.py'.
"""
from fractions import Fraction as Q
from types import SimpleNamespace as Rec
from identity import J, rows
from plateau_test import parameters, cutoff, vary, val

one,zero=Q(1),Q(0)

def full(p,K,old=None,mark=0,beta=zero):
    """Keep all paths, using actual costs and probabilities at each vertex."""
    flat=[]
    def branch(i,v,w):
        t=Rec(i=i,v=v,w=w,kids={})
        if i<=p.m:flat.append(t)
        gains=[p.C*f*(v-c) for f,c in zip(p.f[:i],p.c[:i])]
        assert all(val(g)>=0 for g in gains)
        den=sum(gains)
        assert val(den)>0
        t.den=den
        t.g=gains
        total=zero
        for j in range(1,i):
            s=p.c[j]-p.f[j]/p.F[j-1]*(v-p.c[j])
            if old and j<=mark:s=val(s)
            assert val(p.c[j-1])<=val(s)<=val(p.c[j])
            child=branch(j,s,one)
            t.kids[j]=child
            total+=gains[j]*child.n
        t.n=(K+(total-p.d-p.C*beta)/den if i<=p.m else
             total-p.C*(1+beta))
        return t
    root=branch(p.m+1,one,one)
    def weights(node):
        for j,kid in node.kids.items():
            kid.w=node.w*node.g[j]/kid.den
            weights(kid)
    weights(root)
    H=sum(t.w for t in flat)
    G=sum(t.w*t.den for t in flat)
    expr=K*G-(p.d+p.C*beta)*H-p.C*(1+beta)
    assert val(root.n)==val(expr)
    if isinstance(expr,J):
        assert expr.y==root.n.y
    return root,flat,G,H

def tangent(a,r,l):
    m=len(a)
    y=[one]*m
    K=Q(91,20)
    p=parameters(r,a,y)
    root,flat,G,H=full(p,K)
    P=sum(a[:l])
    b=sum(a[l:])
    D=r+P
    marked=root.kids[l+1]
    assert marked.v==p.c[l] and marked.w>0 and marked.kids[l].w==0
    t=J(0,1)
    ps=vary(r,a,y,l,'suffix',t)
    S,nodes,_,_=full(ps,K)
    X,xnodes,_,_=full(ps,K,p,l)
    assert X.n.x==S.n.x==root.n
    assert X.kids[l+1].g[l].y==-a[l-1]
    q,_,_,W,M=rows(r,a[:l],K,p.d)
    d=sum(a[j-1]*s.n for j,s in root.kids.items() if j>l)+b*H
    extra=zero
    for s in flat:
        if s.i<=l:continue
        d+=s.w*(p.d-(1+D)*(K-s.n)-
                sum(a[j-1]*s.kids[j].n for j in range(1,l+1)))
        for j in range(1,l+1):
            scale=p.x*p.P[j-1]
            z=1-(1-s.kids[j].v)/scale
            score,grad,_=M(j-1,z)
            assert score==s.kids[j].n
            extra+=s.w*s.g[j]*grad*a[j-1]*(1-s.v)/((1-a[j-1])*scale)
    assert X.n.y==d
    assert S.n.y-X.n.y==extra>=0
    pp=vary(r,a,y,l,'prefix',t)
    Y,_,_,_=full(pp,K)
    assert Y.kids[l+1].g[l].y==-a[l-1]
    assert Y.n.x==root.n
    d2=zero
    for i in range(1,l+1):
        tmp=zero
        for s in [root]+flat:
            if s.i<=i:continue
            v=1-(1-s.v)/(p.x*p.P[i])
            z=a[i-1]*(1-v)
            score,sl,_=M(i-1,z)
            tmp+=s.w*((1-v)*(W(i-1,v+z)[1]-score)+v*(1+z)*sl)
        d2+=a[i-1]*(tmp-p.C*(1+H)/(1-a[i-1]))
    assert d2==Y.n.y
    # Repeat with x=x' the new maximum, so y'_1=1.  The scale factor
    # in S^ref=(x'/x)S survives at a trial seller with nonzero score.
    p2=parameters((1+r)*(1+t)-1,[v*(1+t) for v in a[:l]]+a[l:],
                  [one]*l+[1+t]*int(m-l))
    U,_,_,_=full(p2,K)
    assert U.n.x==Y.n.x and U.n.y-U.n.x==Y.n.y
    return int(extra>0),sum(1 for k in flat if not k.w)

def bids(p,price,v):
    """Actual optimum, from the full list of admissible bids."""
    profit,F,index=zero,zero,-1
    for j,c in enumerate(p.c):
        if j<p.m and price>=p.c[j+1]:continue
        b=max(c,price)
        a=p.F[j]*(v-b)
        if a>profit:
            profit,F,index=a,p.F[j],j
    return index

def response(a,r,mask):
    y=[one]
    for i in range(len(a)-1):
        y.append(y[-1]-(Q(i+1,2000) if mask & (1<<i) else 0))
    p=parameters(r,a,y)
    beta=Q(1,130)
    scale=Q(17,11)
    c=[scale*(z+beta) for z in p.c]
    radius=min((p.F[j]*c[j]-p.F[j-1]*c[j-1])/p.f[j] for j in range(2,p.m+1))
    assert radius==scale*(1+beta)
    _,_,G,H=full(p,Q(4))
    K=(p.C*(1+beta)+(p.d+p.C*beta)*H)/G
    root,flat,_,_=full(p,K,beta=beta)
    assert root.n==0
    live=[node for node in flat if node.w]
    assert len({t.v for t in live})==len(live)==(1<<(p.m-1))+mask
    assert all(0<t.v<p.c[-1] for t in live)
    # Verify using the actual auction cutoff, the bid at the threshold and
    # in the next open interval, including ties that continue over ranks.
    for t in [root]+live:
        for j,s in t.kids.items():
            if s.w==0:continue
            assert cutoff(p,j,t.v)==s.v
            assert bids(p,s.v,t.v)<j
            assert bids(p,(s.v+p.c[j])/2,t.v)>=j
    # R6 including translation, and its derivative from the left in v.
    v=J(1,-1)
    x=(v-p.c[1])/(v*p.P[1])
    yv=[(v-p.c[i])/(v*x*p.P[i]) for i in range(1,p.m+1)]
    pp=parameters(1/x-1,a,yv)
    w,_,_,_=full(pp,K,beta=beta/v)
    def high(i,u):
        gain=[f*(u-c0) for f,c0 in zip(p.f[:i],p.c[:i])]
        total=zero
        for j in range(1,i):
            z=u-p.F[j]*(u-p.c[j])/p.F[j-1]
            total+=gain[j]*high(j,z)
        if i>p.m:return u+beta-total
        return K+(total-p.d/p.C-beta)/sum(gain)
    direct=high(p.m+1,v)
    test=-v*p.F[0]*x*w.n
    assert direct.x==test.x==0 and direct.y==test.y
    return len(live)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("requires assertions")
    tests=corrections=zeros=responses=live=0
    for m in range(2,8):
        for scheme in range(2):
            a=[Q(5+(j*3+scheme)%5,100) for j in range(m)]
            r=Q(2+scheme,12)
            for l in range(1,m):
                e,z=tangent(a,r,l)
                tests+=1
                corrections+=e
                zeros+=z
            for mask in range((1<<(m-1))-1):
                live+=response(a,r,mask)
                responses+=1
        print("PASS m",m,"supports",1+(1<<(m-1)),"to",(1<<m)-1,flush=True)
    print("PASS",tests,"boundary derivatives,",corrections,
          "positive cutoff corrections,",zeros,"zero-weight nodes")
    print("PASS",responses,"seller responses,",live,"positive edges, bids and R6 derivatives")
