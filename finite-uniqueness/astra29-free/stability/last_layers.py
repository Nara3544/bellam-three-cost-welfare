"""Exact path enumeration, neighbor and collapsed-flow checks for LAST-LAYERS.
The staircases are rational examples, not numerical estimates of the optimum.
"""
from bisect import bisect_right
from fractions import Fraction as F
from itertools import combinations
from math import prod
from support_check import need


def test(m):
    r=F(7,100)
    a=[F(0)]+[F(4*m+2*i,10*m*m) for i in range(1,m+1)]
    rho=[u/(1-u) for u in a]
    surv=[prod(1-h for h in a[:i+1]) for i in range(m+1)]
    c=[F(0)]+[1-p/(1+r) for p in surv[1:]]
    f=[surv[-1]]+[surv[-1]*a[i]/surv[i] for i in range(1,m+1)]
    M=sum(u*v for u,v in zip(c,f))
    def E(x): return sum(w*max(x-y,0) for y,w in zip(c,f))
    root=()
    X={root:F(1)}
    W={root:F(1)}
    gains={root:E(F(1))}
    order=[root]
    out={}
    height={}
    for p in order:
        v=X[p]
        out[p]=[]
        for i in range(1,m+1):
            if c[i]>=v: break
            b=p+(i,)
            y=c[i]-rho[i]*(v-c[i])
            height[b]=f[i]*(v-c[i])
            X[b]=y
            gains[b]=E(y)
            W[b]=W[p]*height[b]/gains[b]
            order.append(b)
            out[p].append(b)
    paths=sorted(order,key=X.__getitem__)
    xm=[X[p] for p in paths]
    need(len(paths)==1+2**(m-1)==len(set(xm)),'path count')
    A=(m,)+tuple(range(m-2,0,-1))
    B=(m-1,)+tuple(range(m-3,0,-1))
    D=(m-2,)+tuple(range(m-4,0,-1))
    C={i:tuple(j for j in A if j!=i) for i in range(1,m-1)}
    P=C[1]
    bs=[B]+list(C.values())
    need(set(bs)=={p for p in paths if len(p)==m-2},'next layer')
    need([A]==[p for p in paths if len(p)>=m-1],'deepest')
    need(out[P]==[A] and all(not out[p] for p in bs if p!=P),'leaves')
    noA=[p for p in paths if p!=A]
    pred={b:x for b,x in zip(noA[1:],noA[:-1])}
    d0=prod(rho[1:])*(1-c[m-1])/rho[m]
    need(abs(X[B]-X[A])==d0,'gap AB')
    Z=pred[B]
    need(Z==(D if m%2 else C[m-2]),'target B')
    need(X[B]-X[Z]==d0/(a[m-1] if m%2 else rho[m-2]),'gap B')
    need(max(X[p] for p in noA if p!=B and X[p]<X[A])==X[Z],'target A')
    for i,b in C.items():
        need(X[b]-X[pred[b]]==d0/rho[i]/(1 if m%2 else rho[m-1]),'gap C')
        if i<m-2:need(len(pred[b])<=m-3,'destination C')
    # Check (L29) against weights from primitive cost probabilities and E.
    q=[r+sum(a[:i+1]) for i in range(m+1)]
    e=[F(0) for _ in a]
    for i in range(m-2,0,-1):e[i]=a[i+1]*(1-e[i+1])
    for l,b in C.items():
        val=(1-a[l])*(q[l]-a[l]*e[l])/(a[l]**2*e[l])
        delta=e[l]
        for i in range(l-1,0,-1):
            val*=(1+delta/e[i])/(1-a[i]*delta/(q[i]-a[i]*e[i]))
            delta*=-a[i]
        need(val==W[b]/(W[A]*rho[l]),'exact selector identity L29')
    need(out[pred[P]]==[B if m%2 else D],'parent destination')
    if m>=11:
        print('PASS m',m,'all paths',len(paths),'neighbor identities and L29')
        return
    H=sum(W.values())-1
    L=sum(W[p]*gains[p] for p in paths[:-1])
    K=(1+M*H)/L
    # Score on the true tree, used only to audit the telescoping sum.
    N={}
    for p in paths[:-1]:
        N[p]=K+(sum(height[b]*N[b] for b in out[p])-M)/gains[p]
    need(sum(height[b]*N[b] for b in out[root])==1,'true root')
    def choices():
        yield {A,B}
        for size in range(m-2):
            v=[C[i] for i in range(2,m-1)]
            for s in combinations(v,size):
                yield {A,B,P,*s}
                if m>=9:break
    edges=cases=0
    for cut in choices():
        cases+=1
        slots=[p for p in paths if p not in cut]
        need(len(slots)+len(cut)==len(paths),'number')
        vs=[X[p] for p in slots]
        omega={p:F(0) for p in slots}
        omega[root]=F(1)
        fee=F(0)
        shifts={}
        for p in reversed(slots):
            for b in out[p]:
                edges+=1
                j=bisect_right(vs,X[b])-1
                need(j>=0 and vs[j]<X[p],'direction')
                dst=slots[j]
                z=omega[p]*height[b]
                omega[dst]+=z/gains[dst]
                if dst!=b:
                    shifts[b]=dst
                    fee+=z*(N[b]-N[dst])
        need(all(q>0 for q in omega.values()),'positivity')
        # Compare unnormalized gains against the dual loss at every gap.
        in_g={p:F(0) for p in paths}
        for p in slots:
            for b in out[p]:
                in_g[b]+=omega[p]*height[b]
        gap=F(0)
        for p in paths[:-1]:
            gap+=omega.get(p,0)*gains[p]-in_g[p]
            need(gap>=0,'primal lower bound on loss')
        need(gap==0,'loss at T')
        L1=sum(in_g.values())
        need(L1==sum(omega[p]*gains[p] for p in slots[:-1]),'mass balance')
        K1=(1+M*(sum(omega.values())-1))/L1
        need((K1-K)*L1==fee,'L6')
        if C[m-2] not in cut:
            need(shifts[B]==Z,'two and three B')
            if P in cut:
                need(shifts[P]==pred[P],'three P')
                for i in range(2,m-2):
                    if C[i] in cut:
                        need(shifts[C[i]]==pred[C[i]],'interior')
            else:need(shifts[A]==Z,'two A')
            # Audit the affine coefficient at K1 and its extra flow into B.
            total=F(0)
            for p,v in shifts.items():
                w=W[p]*gains[p]
                if p==B and m%2 and P in cut:
                    w+=W[P]*gains[P]*height[B]/gains[pred[P]]
                nf=N[p]-N[v]
                if p==P:
                    nf+=(K1-K)*(height[A]/gains[P]-height[out[v][0]]/gains[v])
                total+=w*nf
            need((K1-K)*L==total,'affine contracted tree')
    print('PASS m',m,'all paths and L29',len(paths),'cuts',cases,'directed edges',edges)


if __name__=='__main__':
    for m in range(7,14):test(m)

