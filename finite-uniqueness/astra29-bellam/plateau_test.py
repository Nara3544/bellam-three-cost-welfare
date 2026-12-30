"""Rational tests of the three economic variations in PLATEAU.md.

Build costs, bids, feasible trees and their scores directly. The tree need not
be optimal; compare the actual derivatives before applying stationarity.
"""
from fractions import Fraction as Q
from types import SimpleNamespace as Rec
from identity import J, rows

def parameters(r, a, y):
    m = len(a)
    x = 1 / (1+r)
    P = [Q(1)]
    for b in a:
        P.append(P[-1]*(1-b))
    F = [P[m]/p for p in P]
    mass = [F[0]] + [F[i]-F[i-1] for i in range(1,m+1)]
    c = [Q(0)] + [1-x*P[i]*y[i-1] for i in range(1,m+1)]
    C = 1/(F[0]*x)
    d = C*sum(f*z for f,z in zip(mass,c))
    return Rec(m=m,x=x,P=P,F=F,f=mass,c=c,C=C,d=d)

def val(t):
    return t.x if isinstance(t,J) else t

def cutoff(p, i, v):
    # Direct static auction among all bids, including the zero cost.
    best = max(p.F[h]*(v-p.c[h]) for h in range(i,p.m+1))
    return max((v-best/p.F[h] for h in range(i)
                if p.F[h]*(v-p.c[h])>=best),default=Q(0))

def build(p, l, interior):
    def make(i,v):
        ed={}
        for j in range(1,p.m+1):
            if v>p.c[j]:
                w=cutoff(p,j,v)
                assert 0<w<p.c[j]
                if j>l:
                    assert w>p.c[l]
                    if interior:
                        w=(4*w+p.c[l])/5
                ed[j]=make(j,w)
        return Rec(rank=i,v=v,edges=ed)
    return make(p.m+1,Q(1))

def vary(r,a,y,l,mode,step):
    a,y=list(a),list(y)
    if mode=='first':
        r-=step
        a[0]+=step
    if mode=='prefix':
        for j in range(l):
            a[j]*=1+step
            y[j]/=1+step
    if mode=='suffix':
        for j in range(l,len(a)):
            y[j]*=1+step
    return parameters(r,a,y)

def evaluate(p,orig,l,mode,step,tree,K):
    nodes=[]
    def solved(t,v,amount,root=False):
        # All denominators and gains from masses and physical costs.
        gains=[p.C*f*(v-c) for f,c in zip(p.f,p.c)]
        for j,g in enumerate(gains):
            if j:
                assert (val(g)>0)==(j in t.edges)
                if val(g)==0 and isinstance(g,J):
                    assert g.y==0
        den=sum(g for g in gains if val(g)>0)
        weight=Q(1) if root else amount/den
        if step==0:
            t.w,t.den=weight,den
            nodes.append(t)
        total=0
        for j,s in t.edges.items():
            if j>l:
                scale=1+step if mode=='suffix' else (p.x*p.P[l])/(orig.x*orig.P[l])
                w=1-(1-s.v)*scale
            elif mode=='suffix':
                w=s.v
            else:
                w=p.c[j]-p.f[j]/p.F[j-1]*(v-p.c[j])
            if not isinstance(step,J):
                assert 0<w<=cutoff(p,j,v)
                assert root or w<v
                if not step:
                    assert w==s.v
            n=solved(s,w,weight*gains[j])
            total+=gains[j]*n
        ans=total-p.C if root else K+(total-p.d)/den
        if step==0:
            t.n=ans
        return ans
    return solved(tree,Q(1),1,True),nodes

def run(r,a,y,l,interior):
    m=len(a)
    K=Q(91,20)
    p=parameters(r,a,y)
    assert all(p.c[j]>p.c[j-1] for j in range(1,m+1))
    tree=build(p,l,interior)
    base,nodes=evaluate(p,p,l,'prefix',Q(0),tree,K)
    tnodes=nodes[1:]
    H=sum(t.w for t in tnodes)
    G=sum(t.den*t.w for t in tnodes)
    assert base==K*G-p.d*H-p.C
    def derivative(mode):
        for step in [Q(1,10**7)]+([] if mode=='suffix' else [-Q(1,10**7)]):
            t=vary(r,a,y,l,mode,step)
            evaluate(t,p,l,mode,step,tree,K)
        dt=J(0,1)
        t=vary(r,a,y,l,mode,dt)
        result,_=evaluate(t,p,l,mode,dt,tree,K)
        assert result.x==base
        return result.y
    u,R=a[0],r+a[0]
    P=sum(a[:l])
    D=r+P
    width=sum(b*z for b,z in zip(a,y))
    Z=p.C*(1+H)/K
    q,_,_,W,M=rows(r,a[:l],K,p.d)
    def argument(j,t):
        return 1-(1-t.v)/(p.x*p.P[j])
    def measure(j):
        return [(argument(j,t),t.w) for t in tnodes if t.rank>j]
    e=sum(v*w for v,w in measure(1))
    assert G-width<=sum(a)*e
    assert width-r*H==sum(v*w for v,w in measure(0))
    assert (1-u-u*u/r)*e<=width-R*H+u*u/r<=(1-u)*e
    de=R*(1/r**2+sum(w*v/(R-u*v)**2 for v,w in measure(1)))
    assert derivative('first')==K*(1+e)-p.d*de-p.C*R*(1+H)/((1+r)*(1-u))

    ds=0
    for i in range(1,l+1):
        mu=measure(i)
        assert sum(w*(q[i]+v) for v,w in mu)==width-sum(a[:i])
        row=0
        for t,w in [(Q(1),Q(1))]+mu:
            z=a[i-1]*(1-t)
            score,slope,_=M(i-1,z)
            row+=w*((1-t)*(W(i-1,t+z)[1]-score)+t*(1+z)*slope)
        ds+=a[i-1]*(row-K*Z/(1-a[i-1]))
    assert derivative('prefix')==ds

    b=width-P
    suffix=[t for t in tnodes if t.rank>l]
    direct=sum(a[j-1]*y[j-1]*child.n for j,child in tree.edges.items() if j>l)
    loss=direct+b*H
    for t in suffix:
        correction=sum(a[j-1]*child.n for j,child in t.edges.items() if j<=l)
        loss+=t.w*(p.d-(1+D)*(K-t.n)-correction)
    assert derivative('suffix')==loss
    assert sum(t.w*(1+D-(1-t.v)/(p.x*p.P[l])) for t in suffix)==b
    return len(tnodes)

if __name__=="__main__":
    if not __debug__:raise RuntimeError("requires assertions")
    runs=0
    for m in range(2,8):
        subtotal=0
        for l in range(1,m):
            for scheme in range(3):
                for interior in [False,True]:
                    a=[Q(8+(4*j+scheme)%5,100) for j in range(m)]
                    y=[Q(1)]*l+[Q(95 if scheme==0 else
                              (97-j if scheme==1 else 93+3*(j%2)),100) for j in range(m-l)]
                    subtotal+=run(Q(1,4),a,y,l,interior)
                    runs+=1
        print("PASS ranks",m,"nonroots",subtotal,flush=True)
    print("PASS",runs,"trees, first/prefix/suffix exact derivatives")
