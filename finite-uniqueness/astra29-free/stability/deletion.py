"""Rational finite checks of the discrete dual, missed-edge accounting and
weight recursion of DELETION.md. Examples need not be optimizing sellers.
"""
from bisect import bisect_right
from fractions import Fraction as F
from functools import lru_cache
from math import prod
from support_check import need

def check(m,tilt,move):
    r=F(7,100)
    a=[F(0)]+[F(4*m+2*i,10*m*m) for i in range(1,m+1)]
    P=[prod(1-t for t in a[:i+1]) for i in range(m+1)]
    c=[F(0)]+[1-P[i]*(1-(i-1)*tilt)/(1+r) for i in range(1,m+1)]
    f=[P[-1]]+[P[-1]*a[i]/P[i] for i in range(1,m+1)]
    M=sum(u*v for u,v in zip(c,f))
    @lru_cache(None)
    def E(x):
        return sum(b*max(x-t,F(0)) for b,t in zip(f,c))
    def edges(x):
        for i in range(1,m+1):
            if x<=c[i]:break
            yield i,c[i]-a[i]/(1-a[i])*(x-c[i]),f[i]*(x-c[i])
    # Enumerate all positive branches including secondary ones at tilted costs.
    tree=[((),F(1),F(1))]
    actual={():F(1)}
    A=(m,)+tuple(range(m-2,0,-1))
    for p,x,w in tree:
        for i,u,g in edges(x):
            h=p+(i,)
            tree.append((h,u,w*g/E(u)))
            if p in actual and (len(p)!=1 or p[0]-i>=2) and h!=A:
                actual[h]=c[i]-a[i]/(1-a[i])*(actual[p]-c[i])-move
    true={p:(x,w) for p,x,w in tree}
    root=F(1)
    XA,wA=true[A]
    XY=max(true[p][0] for p in actual if true[p][0]<XA)
    Y=next(p for p in actual if true[p][0]==XY)
    H=sum(w for p,x,w in tree if p)
    L=sum(w*E(x) for p,x,w in tree if p)
    B=M*wA*(XA-XY)/XY
    K=(root+M*H+B)/L
    slots=sorted(actual.values())[:-1]
    need(len(slots)==2**(m-1)-1,'slots')
    def target(t):
        j=bisect_right(slots,t)
        need(j>0,'lower slot')
        return slots[j-1]
    # Affine score N(K,x) = u*K+v. Use independent recurrences for true and
    # projected thresholds, then verify a direct expansion of their difference.
    @lru_cache(None)
    def score(x,proj):
        u,v=(F(0),F(0)) if x==root else (E(x),-M)
        for i,t,g in edges(x):
            a,b=score(target(t) if proj else t,proj)
            u+=g*a
            v+=g*b
        return (u,v) if x==root else (u/E(x),v/E(x))
    def value(pair):return pair[0]*K+pair[1]
    prev=(0,0)
    for x in slots:
        ns=score(x,True)
        need((ns[0]-prev[0])*K>prev[1]-ns[1],'strict scores')
        prev=ns
    need(value(prev)<K+1,'mass at T')
    need(score(root,False)==(L,-M*H),'full root')
    need(value(score(root,False))==1+B,'D5')
    omega={x:F(0) for x in slots}
    omega[root]=F(1)
    dl=[F(0),F(0)]
    extra=0
    for p in sorted(actual,key=actual.get,reverse=True):
        x=actual[p]
        for i,t,g in edges(x):
            j=target(t)
            if p+(i,) in actual:
                need(j==actual[p+(i,)],'regular target')
            elif p+(i,)==A:
                need(j==actual[Y],'deleted target')
            else:
                need(j==max(z for z in slots if z<x),'extra target')
                extra+=1
            w=omega[x]*g
            omega[j]+=w/E(j)
            src=score(t,False)
            dst=score(j,False)
            for l in range(2):dl[l]+=w*(src[l]-dst[l])
    u,v=score(root,True)
    need((u+dl[0],v+dl[1])==score(root,False),'D7')
    need((u,v)==(sum(omega[x]*E(x) for x in slots),-M*sum(omega[x] for x in slots)),'projected root')
    need((value((u,v))==1 if tilt==move==0 else value((u,v))<1),'D6')
    need(extra==(m-1 if tilt else 0),'extra count')
    # At every dual reserve, compare trading gains using actual bid profits.
    Fcum=[sum(f[:j+1]) for j in range(m+1)]
    def lost(x,R):
        if R>=x:return E(x)
        bids=[R]+[y for y in c if R<y<x]
        def profit(y):return (x-y)*Fcum[bisect_right(c,y)-1]
        chosen=max(bids,key=lambda y:(profit(y),-y))
        return sum(b*max(0,x-y) for y,b in zip(c,f) if y>chosen)
    all_t={t for x in omega for _,t,_ in edges(x)}|set(slots)|{F(0)}
    reserves=[(v+max(t for t in all_t if t<v))/2 for v in slots]+[c[-1]]
    for x in omega:
        prev=(0,0)
        u=v=F(0)
        for R,b in zip(reserves,slots+[None]):
            ns=score(b,True) if b else (1,1)
            l=lost(x,R)
            u+=(ns[0]-prev[0])*l
            v+=(ns[1]-prev[1])*l
            prev=ns
        expected=score(root,True) if x==root else (0,M+E(x))
        need((u,v)==expected,'direct dual')
    print('PASS m',m,'positive nodes',len(tree),'retained',len(actual),
          'extras',extra,'slack',bool(move),'direct reserve cases',len(reserves)*len(omega))

if __name__=='__main__':
    for m in (7,8):
        for tilt,move in [(0,0),(F(1,10**16),0),(F(1,10**16),F(1,10**18))]:
            check(m,F(tilt),F(move))

