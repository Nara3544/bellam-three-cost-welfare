"""Direct rational tests of reserve averaging and the derivative in (J18)."""
from fractions import Fraction as F
from bisect import bisect_right
from tree import Tree
def evaluate(T,style):
    m,b,f,Z=T.m,T.b,T.f,T.actual
    X=[u for u in T.X if u!=T.star]
    edges={u:[] for u in X}
    parent={}
    for u in X:
        for i in range(1,m+1):
            if Z[i]>=u:continue
            a=T.t(i,u)
            y=T.left if a==T.star else a
            edges[u].append((i,y))
            if a!=T.star:parent[y]=(u,i)
    g0=min(v-u for u,v in zip(T.X,T.X[1:]))
    eps=g0/(100*m)
    cut=1+style%(m-1)
    avg=sum(T.a[cut+1:])/sum(T.a)
    dc=[eps if style==1 else F(0)]+[(int(i>cut)-avg)*eps/T.P[i] if style>=2 else F(0) for i in range(1,m+1)]
    assert sum(f[i]*dc[i] for i in range(1,m+1))==0
    dv={F(1):F(0)}
    for k,u in enumerate(reversed(X[:-1])):
        v,i=parent[u]
        slack=eps if style in (1,3) and k%3==0 else F(0)
        dv[u]=(1+b[i])*dc[i]-b[i]*dv[v]-slack
    c=[a+t for a,t in zip(Z,dc)]
    V={u:u+dv[u] for u in X}
    M=sum(p*z for p,z in zip(f,c));dM=sum(p*z for p,z in zip(f,dc))
    E={};extra={};dE={};W={u:F(int(u==1)) for u in X};dW={u:F(0) for u in X}
    h={};dh={}
    for u in X:
        E[u]=f[0]*(V[u]-c[0])
        dE[u]=f[0]*(dv[u]-dc[0])
        for i,y in edges[u]:
            assert V[u]>c[i]
            h[u,i]=f[i]*(V[u]-c[i])
            dh[u,i]=f[i]*(dv[u]-dc[i])
            E[u]+=h[u,i];dE[u]+=dh[u,i]
        extra[u]=sum(p*max(0,V[u]-z) for p,z in zip(f,c))-E[u]
        assert extra[u]>=0 and E[u]>0
        if extra[u]>0:assert u in Z and extra[u]==f[Z.index(u)]*(V[u]-c[Z.index(u)])
    # Forward derivative through every recursively defined weight.
    for u in reversed(X):
        for i,y in edges[u]:
            term=W[u]*h[u,i]/E[y]
            W[y]+=term
            dW[y]+=(dW[u]*h[u,i]+W[u]*dh[u,i]-term*dE[y])/E[y]
    assert E[1]+M==1
    Y=sum(W[u]*E[u] for u in X[:-1])
    dY=sum(dW[u]*E[u]+W[u]*dE[u] for u in X[:-1])
    K=(1+M*(sum(W.values())-1))/Y
    derivative=(dM*(sum(W.values())-1)+M*sum(dW.values())-K*dY)/Y
    n={}
    for u in X:n[u]=K+(sum(h[u,i]*n[y] for i,y in edges[u])-M)/E[u]
    assert n[1]==1+K
    assert n[X[0]]>0 and all(n[u]<n[v] for u,v in zip(X,X[1:]))
    D=[sum(W[u]*(1+K-n[u]) for u in X)]+[sum(W.values())]*m
    A={u:(K-n[u])*f[0] for u in X}
    for u in X:
        for i,y in edges[u]:
            D[i]+=W[u]*(K-n[u]+n[y])
            A[u]+=f[i]*(K-n[u]+n[y])
    assert all(A[u]>0 for u in X[:-1])
    assert derivative*Y==sum(p*t*r for p,t,r in zip(f,dc,D))-sum(W[u]*A[u]*dv[u] for u in X)
    if style:assert derivative>0
    else:assert derivative==0 and W==T.merge()
    # The gap after L is sampled after the missing point.
    R=[X[0]/2]+[((T.star if u==T.left else u)+v)/2 for u,v in zip(X,X[1:])]
    inc=[n[X[0]]]+[n[v]-n[u] for u,v in zip(X,X[1:])]
    # Full best responses, including any positive self gains.
    def bid_loss(u,r):
        v=V[u];j=bisect_right(c,r)
        opts=[(F(0),0)]
        if v>r:
            if j:opts.append(((v-r)*T.P[j-1],-j))
            opts.extend(((v-c[i])*T.P[i],-i-1) for i in range(j,m+1) if c[i]<=v)
        index=-max(opts)[1]
        return sum(f[i]*max(0,v-c[i]) for i in range(index,m+1))
    J=[F(0)]*len(R)
    for u in X:
        total=F(0)
        for t,r in enumerate(R):
            loss=bid_loss(u,r)
            upper=extra[u]+E[u]*(r>V[u])+sum(h[u,i] for i,y in edges[u] if r<V[y])
            assert loss<=upper
            if not style:assert loss==upper
            J[t]+=W[u]*loss
            total+=inc[t]*loss
        assert total<=M+E[u]+(1+K)*extra[u]
        if not style:assert total==M+E[u]
    if not style:assert all(val==Y for val in J)
    return len(R)*len(X),sum(int(extra[u]>0) for u in X),K,Y,sum(W[u]*extra[u] for u in X)

def run():
    count=positive=cells=0
    for m in range(4,8):
        T=Tree(m,2)
        for style in range(4):
            tests,pos,K,Y,U=evaluate(T,style)
            if style==0:base=K
            else:assert K*Y/(Y+U)>base
            count+=1;positive+=pos;cells+=tests
    assert positive>0
    print('PASS exact balance, strict dual, direct bid inequalities, cases=%d comparisons=%d extra-gains=%d'%(count,cells,positive))
    print('PASS forward weight derivative vs adjoint formula and exact strict comparisons in %d perturbations'%(count*3//4))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run()
