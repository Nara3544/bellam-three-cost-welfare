"""Exhaustive bid cells and rational matching checks for (Q13)-(Q17), (Q19)."""
from bisect import bisect_right
from fractions import Fraction as F
from collections import defaultdict
from tree import Tree

U=F(3,4)
def gain(f,c,x):
    return sum(p*max(0,x-y) for p,y in zip(f,c))
def direct(T,c,V):
    # Compare prices directly. Include threshold points with adverse ties,
    # one point in each open cell and one point beyond the highest value.
    f,P=T.f,T.P
    def loss(v,R):
        levels=[(F(0),0)]
        if R<v:
            j=bisect_right(c,R)
            if j:levels.append((P[j-1]*(v-R),-j))
            for i in range(j,len(P)):
                if v<=c[i]:break
                levels.append((P[i]*(v-c[i]),-i-1))
        h=-max(levels)[1]
        return sum(f[i]*max(0,v-c[i]) for i in range(h,len(P)))
    crit={F(0),U,F(2),*c,*V}
    for v in V:
        for i,p in enumerate(P):
            for j in range(i+1,len(P)):
                if v<=c[j]:break
                R=v-(v-c[j])*P[j]/p
                if c[i]<=R<=c[i+1]:crit.add(R)
    x=sorted(crit)
    cases=sorted(crit|{(a+b)/2 for a,b in zip(x,x[1:])})
    return {R:sum(p*loss(v,R) for v,p in V.items()) for R in cases}

def coupling(A,B):
    # Common quantiles, with unbalanced totals allowed.
    a=sorted(A.items(),reverse=True);b=sorted(B.items(),reverse=True)
    while a and b:
        i,p=a.pop();j,q=b.pop()
        u=min(p,q)
        if u:yield i,j,u
        if p>u:a.append((i,p-u))
        if q>u:b.append((j,q-u))
def scenario(T,j):
    m=T.m;c=T.actual.copy()
    W=T.normalized();V=defaultdict(F)
    eps=F(1,100*T.m**3)
    if j==7:
        # A second equal-profit seller with the same masses and smaller profit.
        c=[F(0)]+[z+eps/T.P[i] for i,z in enumerate(c) if i]
        def grow(x,w):
            V[x]+=w
            for i in range(1,m+1):
                if x>c[i]:
                    y=c[i]-T.b[i]*(x-c[i])
                    grow(y,w*T.f[i]*(x-c[i])/gain(T.f,c,y))
        grow(F(1),F(1))
        total=sum(V.values())
        return c,{v:w/total for v,w in V.items()}
    if j==6:
        # Delay a rank-1 deadline by moving its parent slightly down.
        # Keep the balance equations at every moved target.
        def move(x,mass):
            V[x]+=mass
            for i in range(1,m+1):
                if x>c[i]:
                    y=T.t(i,x)-(eps if x==1 and i==m else 0)
                    move(y,mass*T.f[i]*(x-c[i])/T.E(y))
        move(F(1),F(1))
        total=sum(V.values())
        return c,{v:w/total for v,w in V.items()}
    for i in range(0,len(c)):
        if j:c[i]+=eps*((i*j+1)%3-1 if i else j%2)
    for k,(x,w) in enumerate(sorted(W.items())):
        if x==1 or not j:y=x
        elif j%3==1 and x==T.star:y=T.left
        else:y=x+eps*((j+3*k)%5-2)
        V[y]+=w
    if j>=3:
        first,second=sorted(V)[:2]
        move=V[first]*eps
        V[first]-=move;V[second]+=move
    assert max(c)<U and all(a<b for a,b in zip(c,c[1:]))
    return c,V

def check(T,j):
    W=T.normalized()
    c,V=scenario(T,j)
    m,f,z,b=T.m,T.f,T.actual,T.b
    ev=direct(T,c,V)
    J=min(ev.values())
    eta={};dest={}
    for v,p in V.items():
        for i in range(1,len(c)):
            if v<=c[i]:continue
            t=max(c[0],c[i]-b[i]*(v-c[i]))
            key=(t,v,i)
            eta[key]=p*f[i]*(v-c[i]);dest[v,i]=key
    cap={v:p*gain(f,c,v) for v,p in V.items() if v<=U}
    assert J<=min(sum(cap.values()),sum(eta.values()))
    for R,h in ev.items():
        if c[0]<R<U:
            assert h<=sum(p for y,p in cap.items() if y<=R)+sum(g for (t,v,i),g in eta.items() if t>=R)
    if not j:
        assert J==sum(eta.values())==sum(cap.values()) and all(ev[y]>=J for y in W)
        assert {t:g for (t,v,i),g in eta.items()}==cap
        assert len(eta)==len(cap)
    discard=sum(eta.values())-J
    kept={}
    for key,p in sorted(eta.items()):
        used=min(discard,p)
        discard-=used
        if p>used:kept[key]=p-used
    assert not discard
    allocation=defaultdict(list)
    tot=cost=F(0)
    for key,y,w in coupling(kept,cap):
        t,v,i=key
        assert y<=t
        allocation[key].append((y,w))
        tot+=w;cost+=w*(t-y)
    assert tot==J
    assert cost==sum(t*w for (t,v,i),w in kept.items())-sum(y*w for a in allocation.values() for y,w in a)
    coupling_parents=list(coupling(V,W))
    shift={y:max([F(0)]+[(1+b[i])*(c[i]-z[i]) for i in range(1,len(c)) if abs(y-z[i])<=F(1,m)]) for y in cap}
    Y={max(0,y-h) for y,h in shift.items()}|{F(1)}
    assert len(Y)<=len(V)
    matched=defaultdict(F)
    up=down=bound=total=F(0);pieces=corrections=0
    for v,w,p in coupling_parents:
        for i in range(1,len(c)):
            if w<=z[i] or v<=c[i]:continue
            x=T.t(i,w)
            key=dest[v,i];t=key[0]
            assert abs(t-x)<=(1+b[i])*abs(c[i]-z[i])+b[i]*abs(v-w)
            g=f[i]*p*min(v-c[i],w-z[i])
            for y,u in allocation[key]:
                g1=g*u/eta[key]
                pieces+=1;corrections+=int(shift[y]>0 and y>x)
                yy=max(0,y-shift[y])
                assert yy in Y and yy-x<=b[i]*abs(v-w)
                assert x-yy<=abs(t-x)+t-y+shift[y]
                matched[x]+=g1
                up+=g1*max(0,yy-x)
                down+=g1*max(0,x-yy)
                total+=g1
                bound+=g1*(abs(t-x)+t-y+shift[y])
    assert up<=max(b)*sum(p*abs(v-w) for v,w,p in coupling_parents)
    assert down<=bound and total<=J
    assert all(matched[x]<=p*T.E(x) for x,p in W.items())
    if not j:assert total==J and up==down==0
    return len(ev),pieces,corrections,int(up>0),int(total<J)

def merged(T):
    A=direct(T,T.actual,T.W)
    V=T.merge()
    B=direct(T,T.actual,V)
    J=min(A.values())
    assert J==min(B.values())
    x,L=T.star,T.left
    assert all(B[R]-A[R]==(T.W[x]*T.E(x) if L<=R<x else 0) for R in B.keys()&A.keys())
    D=sum((T.mean+T.E(v))*w for v,w in T.W.items())
    D1=sum((T.mean+T.E(v))*w for v,w in V.items())
    inc=T.W[x]*T.mean*(x-L)/L
    assert D1==D+inc and J/D-J/D1==J*inc/(D*(D+inc))
    return len(A)+len(B)
def main():
    count=extra=0;tot=[0]*5
    for m in range(3,7):
        for kind in (0,1):
            T=Tree(m,kind)
            extra+=merged(T)
            for j in range(8):
                tot=[u+v for u,v in zip(tot,check(T,j))]
                count+=1
    assert min(tot)>0,tot
    print('PASS rational bids and deadline matching, cases=%d reserves=%d pieces=%d corrections=%d upward=%d partial=%d'%(count,*tot))
    print('PASS adjusted merger, exact change in loss and denominator, reserve evaluations=%d'%extra)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
