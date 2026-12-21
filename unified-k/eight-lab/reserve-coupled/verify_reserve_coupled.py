#!/usr/bin/env python3
"""Exact rational check for a reserve-coupled deletion screen."""
from fractions import Fraction as F

def seller(a,Y):
    q=F(1);P=[q]
    for i in a:q*=1-i;P.append(q)
    c=[F(0)]+[1-p*y for p,y in zip(P[1:],Y)]
    if not all(x<y for x,y in zip(c,c[1:])):return None
    FF=[q/p for p in P];f=[FF[0]]+[b-a for a,b in zip(FF,FF[1:])]
    return c,FF,f

def theta(o,v):
    c,ff,f=o
    p=[u*(v-a) for a,u in zip(c,ff)]
    res=[]
    for i in range(1,len(c)):
        if c[i]>=v:break
        M=max(p[i:])
        L=[j for j in range(i) if p[j]>=M]
        t=min(c[i],v-M/ff[L[-1]]) if L else F(0)
        res.append(t)
    return res

def geometry(o,K):
    c,Fj,f=o
    M=sum(cj*fj for cj,fj in zip(c,f))
    E=lambda v:sum(fj*max(F(0),v-cj) for cj,fj in zip(c,f))
    T=theta(o,F(1))
    active=[(i,t) for i,t in enumerate(T,1) if K*E(t)>M]
    if not active:return None
    weights=[(t,f[i]*(1-c[i])*(1+M/E(t))) for i,t in active]
    h=max(t for t,_ in weights)
    w=max(1+sum(val for t,val in weights),(K+1)/(K-M/E(h)))
    return M,E,weights,h,w

def signed_cut(o,K,D,g,add_uncoupled=False):
    c,Fj,f=o;n=len(c)
    geom=geometry(o,K)
    if geom is None:return None
    M,E,weights,h,total=geom
    pi=[]
    for j in range(n):
        if j in D:
            pi.append([sum(f[i]*pi[i][ell] for i in range(j))/Fj[j-1] for ell in range(n)])
        else:
            pi.append([F(int(j==ell)) for ell in range(n)])
    def score(v,cut):
        debit=sum(f[j]*(max(v,c[j])-sum(pi[j][ell]*max(v,c[ell]) for ell in range(j))) for j in D)
        gain=sum(f[j]*((max(v-c[j],0) if cut<j else 0)
            -sum(pi[j][ell]*max(v-c[ell],0) for ell in range(max(0,cut+1),j))) for j in D)
        return (gain-(1-g)*debit)/(M+E(v))
    def affine_clip(a,b,conds):
        # Each condition U*v>=V.
        for U,V in conds:
            if U>0: a=max(a,V/U)
            elif U<0: b=min(b,V/U)
            elif V>0:return None
            if a>b:return None
        return a,b
    def root_cells():
        for t in range(n):
            l=c[t];u=c[t+1] if t<n-1 else F(1)
            peak=max((Fj[j]*(1-c[j]) for j in range(t+1,n)),default=F(0))
            barrier=1-peak/Fj[t]
            lo,hi=l,min(u,barrier)
            if lo<=hi:yield t,t,lo,hi
            lo,hi=max(l,barrier),u
            if lo<=hi:
                for r in range(t+1,n):
                    if Fj[r]*(1-c[r])==peak:yield t,r,lo,hi
    def low_cells(t,lo,hi,cap):
        yield -1,F(0),min(hi,cap)  # v<=R chooses opt-out.
        pair=[(Fj[t]-Fj[j],Fj[t]*lo-Fj[j]*c[j]) for j in range(t+1,n)]
        box=affine_clip(lo,cap,pair)
        if box is not None and box[0]<=box[1]:yield t,*box
        for j in range(t+1,n):
            pair=[(Fj[j]-Fj[r],Fj[j]*c[j]-Fj[r]*c[r]) for r in range(t+1,n)]
            pair.append((Fj[j]-Fj[t],Fj[j]*c[j]-Fj[t]*hi))
            box=affine_clip(c[j],cap,pair)
            if box is not None and box[0]<=box[1]:yield j,*box
    def capscore(t,lo,hi,cap):
        return max(score(v,i) for i,L,U in low_cells(t,lo,hi,cap)
                   for v in [L,U,*[cj for cj in c if L<cj<U]])

    def coarse(v):
        peak=u=F(0)
        for j in range(n-1,0,-1):
            z=f[j]*max(v-c[j],0)
            u=(u+z if j in D else u*Fj[j-1]/Fj[j])
            peak=max(peak,u)
        # cut=n−1 has zero gain decrement exactly, so score is its signed debit.
        return score(v,n-1)+peak/(M+E(v))

    def lift(s,root,branch):
        diff=root-s-sum(w*(s-branch(z)) for z,w in weights)
        return s+max(F(0),diff)/total

    cells=list(root_cells())
    full=[(t,c[t],c[t+1] if t<n-1 else F(1)) for t in range(n)]
    glob=lambda cap:max(capscore(t,lo,hi,cap) for t,lo,hi in full)
    old=lift(coarse(h),coarse(F(1)),coarse)
    flat=max(F(0),lift(glob(h),max(score(F(1),r) for _,r,_,_ in cells),glob))
    ans=None
    for t,r,lo,hi in cells:
        s=capscore(t,lo,hi,h)
        root=score(F(1),r)
        bound=lift(s,root,lambda z:capscore(t,lo,hi,z))
        ans=bound if ans is None else max(ans,bound)
    coupled=max(F(0),ans)
    assert coupled<=flat<=max(F(0),old)
    return (old,flat,coupled,score,root_cells,low_cells,capscore) if add_uncoupled else coupled


def adverse_cut(o,R,v):
    c,Fj,_=o
    if v<=R:return -1
    t=max(i for i,cj in enumerate(c) if cj<=R)
    bids=[(Fj[t]*(v-R),t)]+[(Fj[j]*(v-c[j]),j) for j in range(t+1,len(c))]
    return max(bids,key=lambda b:(b[0],-b[1]))[1]

def regression():
    from random import Random
    rng=Random(10403)
    root_count=low_count=0
    for n in range(3,9):
        for _ in range(6):
            a=[F(rng.randrange(15,200),1000) for _ in range(n-1)]
            yy=rng.randrange(820,980)
            Y=[F(yy+rng.randrange(-17,18),1000) for _ in a]
            o=seller(a,Y)
            if o is None: continue
            c,Fj,f=o
            K=F(9,2);D={j for j in range(1,n) if rng.random()<0.4} or {n-1}
            g=F(1) if len(D)==n-1 else F(4,5)
            out=signed_cut(o,K,D,g,True)
            if out is None:continue
            old,flat,coup,score,root_cells,low_cells,capscore=out
            for t,j,L,U in root_cells():
                middle=(L+U)/2
                for cap in (F(1,10),F(2,7),F(1,2),F(1)):
                    B=capscore(t,L,U,cap)
                    assert all(x<=y<=cap for _,x,y in low_cells(t,L,U,cap))
                    for R in [L,middle,U]:
                        # Closed interval ends may belong to a neighboring
                        # reserve cell, or a different tie-selected root.
                        if R==1 or max(i for i,cj in enumerate(c) if cj<=R)!=t:continue
                        root=adverse_cut(o,R,F(1))
                        if root!=j:continue
                        root_count+=1
                        probes={cap*x/6 for x in range(7)} | {x for x in c if x<=cap}
                        probes|={R} if R<=cap else set()
                        for v in probes:
                            cut=adverse_cut(o,R,v)
                            assert any(i==cut and l<=v<=u for i,l,u in low_cells(t,L,U,cap))
                            assert score(v,cut)<=B
                            low_count+=1
            for R in {F(j,15) for j in range(15)}|set(c):
                t=max(i for i,cj in enumerate(c) if cj<=R)
                j=adverse_cut(o,R,F(1))
                assert any(tt==t and jj==j and l<=R<=u for tt,jj,l,u in root_cells())
    assert root_count>200 and low_count>2000
    print("PASS exact reserve and buyer feasibility probes",root_count,low_count)

def examples():
    K=F(113,20);g=F(67,77);gap=g-K/(1+K)
    o=seller([F(i,1000) for i in (328,156)],[F(i,1000) for i in (713,718)])
    x=[signed_cut(o,K,{j},g,True)[:3] for j in (1,2)]
    assert all(z[0]>gap for z in x)
    assert x[1][1]==x[1][2]==F(12420399716205507,619873028564453125)<gap
    print("PASS strict feasible-cut improvement in a bypass three-cost seller")

    K=F(204903,45097);g=F(231,281);gap=g-K/(1+K)
    o=seller([F(i,1000) for i in (65,76,32,103,51,98,21)],
             [F(i,1000) for i in (937,927,939,944,950,949,933)])
    x=[signed_cut(o,K,{j},g,True)[:3] for j in range(1,8)]
    assert all(z[1]>gap for z in x)
    assert x[6][0]==x[6][1]==F(3042253150699020444258025481329237786350,
                             1026351806323199199379702615294748748378713)
    assert x[6][2]==F(1783228813193215932965348995325351198941596215134446238929778744129707,
                      783990351259052344411232875266121389643296690463759016783098147924375000)
    assert F(22,10000)<x[6][2]<F(23,10000)<gap<F(29,10000)<x[6][1]
    print("PASS strict root/branch reserve coupling in an eight-cost bypass seller, deletion rank 7")

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    regression()
    examples()
