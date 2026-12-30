"""Independent rational checks of the inactive-block comparisons.

Scores use a maximum over finite sets of arguments closed under the chosen
maps to the modified seller. No equality at the true optimal odds is assumed.
"""
from bisect import bisect_right
from fractions import Fraction as Q
from itertools import accumulate
from types import SimpleNamespace
from plateau_test import cutoff

K=Q(4)
zero=Q(0)
one=Q(1)

class Auction:
    def __init__(self,V,c,f,j,grid):
        self.V,self.c,self.f,self.j=V,c,f,j
        self.F=list(accumulate(f))
        self.m=len(c)-1
        self.D=sum(x*y for x,y in zip(c,f))
        self.x=[zero]
        self.path=[(zero,zero)]
        for v in sorted(set(grid)-{zero}):
            assert v <= c[-1]
            raw=K+(self.low(v)+self.live(v)-self.D)/self.E(v)
            self.path.append(max((raw,v),self.path[-1]))
            self.x.append(v)

    def value(self,v):return self.path[bisect_right(self.x,v)-1]
    def n(self,v):return self.value(v)[0]
    def E(self,v):return sum(p*max(v-c,zero) for c,p in zip(self.c,self.f))
    def flow(self,i,v):return self.f[i]*max(v-self.c[i],zero)
    def low(self,v):
        return sum((self.flow(i,v)*self.n(cutoff(self,i,v))
                    for i in range(1,self.j+1) if v>self.c[i]),zero)
    def live(self,v):
        return sum((self.flow(i,v)*self.n(cutoff(self,i,v))
                    for i in range(self.j+1,self.m+1) if v>self.c[i]),zero)
    def L(self,v):
        return sum(self.flow(i,v)*self.n(self.c[i]) for i in range(1,self.j+1))
    def tree(self):
        nodes=[]
        def expand(v,weight,dep):
            for i in range(self.j+1,self.m+1):
                if v<=self.c[i]:continue
                strength=weight*self.flow(i,v)
                sc,s=self.value(cutoff(self,i,v))
                assert sc>0 and zero<s<self.c[i]
                child=strength/self.E(s)
                nodes.append((dep+1,i,v,s,child,strength))
                expand(s,child,dep+1)
        expand(self.V,one,0)
        return nodes

def data(j,r,kind):
    B=Q(7+(j+r)%4,40)
    V=B+1+Q(kind%2,32)
    c=[B*i/j for i in range(j+1)]
    f=[1-B]+[B/j]*j
    F=one
    widths=[];y=[]
    for i in range(r):
        w=Q(5+(i+kind)%4,80)
        z=1-Q(0 if (i+kind)%3==0 or i==r-1 else 1,24)
        F/=1-w
        f.append(w*F)
        c.append(V-z/F)
        widths.append(w);y.append(z)
    assert all(x<z for x,z in zip(c,c[1:]))
    grid=[c[-1]*i/25 for i in range(26)]+c+[V-1]
    tmp=SimpleNamespace(m=len(c)-1,F=list(accumulate(f)),c=c)
    grid+=[cutoff(tmp,i,V) for i in range(1,len(c))]
    return Auction(V,c,f,j,grid),widths,y

def process(p,widths,y,stats):
    j,r,V=p.j,len(widths),p.V
    c,f=p.c,p.f
    B=c[j];M=sum(x*h for x,h in zip(c[:j+1],f[:j+1]))
    C=sum(f);b=B-M;R=V-1-M;rho=b/B
    d=p.D/K
    if d>=b:return
    assert p.low(V)==0 and cutoff(p,j+1,V)==V-1
    phi=[a*x for a,x in zip(widths,y)]
    A,a=sum(widths),sum(phi)
    u=1-a/A
    assert p.D==(C-1)*(1+R)-a+C*M
    nodes=p.tree()
    stats[0]+=1;stats[1]+=len(nodes)
    W=Wr=Wd=G=J=raw=mean=zero
    for dep,i,v,s,w,inc in nodes:
        place=max(B,s);wt=inc/p.E(place)
        assert wt<=w
        W+=wt;mean+=wt*place
        raw+=w*(K*p.E(s)+p.low(s)-p.D)
        J+=wt*p.low(s)
        assert w*(p.low(s)-p.D)<=wt*(p.L(place)-p.D)
        l=i-j-1
        assert p.E(place)<=p.E(c[i])==R+1+sum(phi[:l+1])-y[l]
        if dep==1:
            assert p.E(place)<=R+1+sum(phi[:l])-max(y[l:])
            Wr+=wt
        else:
            G+=inc;Wd+=wt
            if p.E(place)>R+1+sum(phi[:l])-max(y[l:]):stats[2]+=1
    assert raw==p.live(V)
    z=a/W;w=1/W
    assert mean==W*M+a and b<=z<1+R
    assert (1+Wr/r)**r>=1+a/(R+u) and Wd*(R+a+u)>=G
    assert (R+u+A*(1-u))>0
    beta=Q(max(0,r-2),max(1,r-1))
    gain=sum(widths[i]*sum(widths[:i])**2/(2*(R+sum(widths[:i]))) for i in range(r))
    assert a+G<=A+beta*gain-A*u*(R+u*(1+A))/(R+A+u)
    def ceiling(q):
        return K*max(zero,q-d)**2/(4*(d*q-Q(4,27)*M*(q-d)))
    for s in p.x+[M+z,B,V]:
        if s<=B:assert b*p.low(s)<=p.E(s)*p.L(B)
        if s>=B:assert p.L(s)<=M*ceiling(rho*s)
    assert J<=W*p.L(M+z)
    if p.L(B)>M*C:return
    stats[3]+=1
    iomega=(1+R-b)*w/(1+R-z)
    cg=1-rho*min(1,iomega)
    ratio=cg/(1+w)
    vcomb=(ratio*(M+z)+rho*B)/(ratio+rho)
    assert ratio*p.L(M+z)+rho*p.L(B)==(ratio+rho)*p.L(vcomb)
    assert p.L(vcomb)<=M*ceiling(rho*vcomb)
    for tau in (zero,Q(1,4),Q(3,5),Q(7,8)):
        delta=1-tau*(1-rho)-(1-tau)*M/V
        lam=rho/delta;xi=(1-tau*(1-rho))/delta
        ph=tau*xi/lam
        if ph>1:continue
        def T(v):return V-xi*(V-v)
        def move(v):return T(v) if v>=B else lam*v
        assert T(B)==lam*B
        fc=[1-tau*(1-f[0])]+[tau*t for t in f[1:j+1]]+f[j+1:]
        q=Auction(V,[move(x) for x in c],fc,j,[move(x) for x in p.x])
        # At tau=0 the dummy ranks have zero mass. Retain them for indexing only.
        assert q.D==xi*p.D-(xi-1)*C*V
        for v in p.x+[V]:
            if v>=B:
                assert q.E(T(v))==xi*p.E(v)
                x=B+ph*(v-B)
                if tau>0:
                    assert delta*q.low(T(v))>=rho*(p.low(x)-(1-tau)*p.low(B))
                    for i in range(1,j+1):
                        if x>c[i]:assert cutoff(q,i,T(v))>=lam*cutoff(p,i,x)
                for i in range(j+1,p.m+1):
                    if v>c[i]:assert cutoff(q,i,T(v))==T(cutoff(p,i,v))
            if v<=B:
                assert q.E(lam*v)>=xi*p.E(v)
                assert q.n(lam*v)>=p.n(v)
        lower=xi*raw+q.low(V)
        for dep,i,v,s,wt,inc in nodes:
            if s>=B:lower+=wt*(q.low(T(s))-xi*p.low(s)+(xi-1)*C*V)
            else:lower+=inc/b*(1-tau)*(M*C-p.low(s))/delta
        assert q.low(V)+q.live(V)>=lower
        stats[4]+=1

if __name__=="__main__":
    if not __debug__:raise RuntimeError("requires assertions")
    stats=[0]*5
    for j in range(1,5):
        for r in range(1,6):
            for h in range(4):
                process(*data(j,r,h),stats)
    n,edges,higher,nc,checks=stats
    assert n>=40 and nc>=20 and higher>0 and checks>=80
    print("PASS direct auctions",n,"live edges",edges,"descendants above root bound",higher)
    print("PASS partial collapse",nc,"sellers",checks,"transformed auctions")
