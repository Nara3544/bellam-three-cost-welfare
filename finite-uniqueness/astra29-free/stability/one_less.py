"""Exact finite algebra check for ONE-LESS.md. These are rational examples,
not enclosures of the optimizing seller. Standard library only.
"""
from fractions import Fraction as F
from math import prod
from support_check import need

def test(m):
    r=F(7,100)
    a=[F(0)]+[F(4*m+2*i,10*m*m) for i in range(1,m+1)]
    rho=[x/(1-x) for x in a]
    P=[F(1)]
    q=[r]
    for u in a[1:]:
        P.append(P[-1]*(1-u))
        q.append(q[-1]+u)
    c=[F(0)]+[1-t/(1+r) for t in P[1:]]
    f=[P[-1]]+[P[-1]*a[i]/P[i] for i in range(1,m+1)]
    s=r/(1+r)
    M=sum(x*y for x,y in zip(c,f))
    def E(v):return sum(y*max(v-x,0) for x,y in zip(c,f))
    nodes=[((),F(1),F(1))]
    for path,v,w in nodes:
        for i in range(1,m+1):
            if c[i]>=v:break
            t=c[i]-rho[i]*(v-c[i])
            ell=(v-c[i])/(1-c[i])
            b=f[i]*(v-c[i])/E(t)
            need(b==a[i]*ell/(q[i-1]+a[i]*(1-ell)),'edge')
            nodes.append((path+(i,),t,w*b))
    nodes.sort(key=lambda p:p[1])
    n=1+2**(m-1)
    need(len(nodes)==n,'count')
    A=(m,)+tuple(range(m-2,0,-1))
    h=m-1-m%2
    Y=(h,)+tuple(range(h-2,0,-1))
    j=next(i for i,t in enumerate(nodes) if t[0]==A)
    _,x,wx=nodes[j]
    path,y,wy=nodes[j-1]
    need(Y==path and s<y<x<c[1],'predecessor')
    d=prod(rho[1:m-1])*(c[m-1]-c[m-2])/(rho[m-1] if m%2 else 1)
    need(d==x-y,'distance')
    W=prod(a[i]**2/q[i-1] for i in range(1,m+1))
    Pi=prod(rho[1:])
    need(all(v-u>m*Pi/4 for (_,u,_),(_,v,_) in zip(nodes,nodes[1:])),'spacing')
    need(W*m**3/32<wx<W*m**3*32,'longest path mass')
    need(min(w for p,_,w in nodes if p!=A)>wx*m**2/4,'other masses')
    # Check the transferred loss at every jump by tracking the unbalanced
    # increments. Before deletion all increments balance independently.
    mu={v:E(v)*w for p,v,w in nodes if p}
    eta={}
    loc={p:(v,w) for p,v,w in nodes}
    for p,v,w in nodes:
        if not p:continue
        u,z=loc[p[:-1]]
        i=p[-1]
        eta[v]=f[i]*(u-c[i])*z
    need(eta==mu,'flow')
    mu[y]+=mu.pop(x)
    imbalance=F(0)
    for p,v,w in nodes[:-1]:
        imbalance+=mu.get(v,F(0))-eta[v]
        need(imbalance==(wx*E(x) if y<=v<x else 0),'gap slack')
    # Compute the gamma difference with unnormalized masses. The dual
    # integral uses density lambda M/(f0 R^2) in the first interval.
    B=M*sum(w for _,_,w in nodes)
    L=sum(eta.values())
    D=B+L+E(1)
    newD=M*(sum(w for p,_,w in nodes if p!=A)+wx*x/y)+sum(mu.values())+E(1)
    b=M*wx*d/y
    need(newD==D+b,'welfare denominator')
    lam=L/D
    diff=lam-L/newD
    dual=lam*M/f[0]*(1/y-1/x)*wx*E(x)
    need(diff==lam*b/(D+b)==dual/newD,'upper and dual')
    print('PASS m',m,'nodes',len(nodes),'predecessor',Y,'gap',format(float(d),'.6e'),
          'normalized excess',format(float(diff),'.6e'))

if __name__=='__main__':
    for m in range(7,13):
        test(m)

