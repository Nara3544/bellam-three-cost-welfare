"""Rational, directly enumerated comparisons for (Q1)-(Q9) and (Q19)-(Q26)."""
from fractions import Fraction as F
from itertools import combinations,accumulate
from math import prod

class Tree:
    def __init__(self,m,kind=0):
        self.m=m
        self.r=r=F(1,12) if kind==0 else F(3,40)
        self.a=a=[F(0)]+[F(1,2*m) if kind==0 else F(m+i,3*m*m) for i in range(1,m+1)]
        if kind==2:
            h=F(1,m)
            self.r=r=(68+151*h)/1000
            A=(573-453*h)/1000
            def R(t):return A*(17*t+22*t*t-7*t**3)/32
            self.a=a=[F(0)]+[R(i*h)-R((i-1)*h) for i in range(1,m+1)]
        self.q=q=list(accumulate([r]+a[1:]))
        self.c=c=[1-prod(1-u for u in a[:i+1])/(1+r) for i in range(m+1)]
        self.f=f=[prod(1-u for u in a[1:])]+[a[i]*prod(1-u for u in a[i+1:]) for i in range(1,m+1)]
        self.actual=[F(0)]+c[1:]
        self.P=P=list(accumulate(f))
        self.b=b=[F(0)]+[f[i]/P[i-1] for i in range(1,m+1)]
        self.C=1/(1-c[-1])
        self.mean=sum(p*t for p,t in zip(f,self.actual))
        assert P[-1]==1 and self.C*self.mean==self.C-1-q[-1]
        assert all(self.E(t)*self.C==q[i] for i,t in enumerate(c))
        self.weight=self.W={}
        self.path={}
        def grow(x,u,path):
            assert x not in self.W
            self.W[x]=u
            self.path[x]=path
            for i in range(1,m+1):
                if x>c[i]:
                    y=self.t(i,x)
                    assert c[i-1]<=y<c[i] and y==c[i-1]+b[i]*(1-x)
                    grow(y,u*f[i]*(x-c[i])/self.E(y),path+(i,))
        grow(F(1),F(1),())
        self.X=sorted(self.W)
        assert self.X[0]==c[0] and len(self.X)==2**(m-1)+1
        self.star=next(x for x in self.X if self.path[x]==(m,)+tuple(range(m-2,0,-1)))
        self.left=self.X[self.X.index(self.star)-1]
    def t(self,i,x):
        return self.c[i]-self.b[i]*(x-self.c[i])
    def E(self,x):
        return sum(p*max(0,x-y) for p,y in zip(self.f,self.actual))
    def normalized(self):
        M=sum(self.W.values())
        return {x:self.W[x]/M for x in self.X}
    def merge(self):
        w=self.W.copy()
        x,y=self.star,self.left
        w[y]+=w.pop(x)*self.E(x)/self.E(y)
        return w

def check_tree(T):
    m,c,a,b,q,X,W=T.m,T.c,T.a,T.b,T.q,T.X,T.W
    words=[()]
    for i in range(m-1,0,-1):
        words=[(i,)+p for p in reversed(words)]+words
        assert [x for x in X if c[i-1]<=x<=c[i]]==[T.t(i,x) for x in reversed(X) if c[i]<=x]
    G=1-c[m-1]
    assert len(set(words))==len(words)
    assert [y-x for x,y in zip(X,X[1:])]==[G*prod(b[i] for i in p) for p in words]
    assert all(len(set(p)^set(t))==1 for p,t in zip(words,words[1:]))
    for i,x in enumerate(X[1:-1],1):
        P=T.path[x]
        p=P[0]-1
        B=b[p+1] if p<m-1 else 1
        assert x-X[i-1]==G*B*(b[p] if len(P)%2 else 1)*prod(b[u] for u in P[1:])
    eps=int(m%2==0)
    x,L=T.star,T.left
    assert x-L==G*prod(b[1:m-1+eps])
    eta=F(0);mass=a[m]/q[m-1]
    for i in range(m-2,0,-1):
        eta=a[i+1]*(1-eta)
        mass*=a[i]*eta/(q[i]-a[i]*eta)
    assert W[x]==mass
    assert x-L==prod(a[1:m-1])/(1+T.r)*(a[m-1] if eps else 1-a[m-1])
    if m>=3:
        assert x<c[1] and L>=c[0]
        inc=W[x]*T.mean*(x-L)/L
        assert inc==(T.merge()[L]-W[L])*(T.mean+T.E(L))-W[x]*(T.mean+T.E(x))
    return len(X),min(w for y,w in W.items() if y!=x)/(mass*m*m)

def dp(T):
    # Both directions of (Q8), independently against each consecutive partition.
    X,W,m=T.X,T.W,T.m
    N=len(X)
    P=[F(0)]+list(accumulate(W[x] for x in X))
    M=[F(0)]+list(accumulate(x*W[x] for x in X))
    def down(i,j):
        return M[j]-M[i]-X[i]*(P[j]-P[i])
    def asym(i,j):
        return min(down(k,j)+m*(X[k]*(P[k]-P[i])-(M[k]-M[i])) for k in range(i,j))
    def calculate(cost):
        grid=[[cost(i,j) if i<j else F(0) for j in range(N+1)] for i in range(N)]
        old=grid[0]
        yield old[-1]
        for h in range(2,N+1):
            old=[F(0)]*h+[min(old[i]+grid[i][j] for i in range(h-1,j)) for j in range(h,N+1)]
            yield old[-1]
    D,A=list(calculate(down)),list(calculate(asym))
    assert D[-1]==A[-1]==0 and all(u>=v>0 for u,v in zip(D[:-1],A[:-1]))
    assert D[-2]==min(W[y]*(y-x) for x,y in zip(X,X[1:]))
    maximum=F(1);count=0
    for i,j in combinations(range(N),2):
        if j==i+1:continue
        for l,u in [(i,j),(j,i)]:
            B=sum(W[x]*abs(x-X[l]) for x in X[i+1:j])
            H=sum(W[x]*min(abs(x-X[l]),m*abs(X[u]-x)) for x in X[i+1:j])
            maximum=max(maximum,B/H);count+=1
    brute=0
    if m<=4:
        for k in range(1,N+1):
            opt=[None,None]
            for Y in combinations(X,k):
                brute+=1
                v=sum(W[x]*min(max(0,x-y)+m*max(0,y-x) for y in Y) for x in X)
                if opt[1] is None or v<opt[1]:opt[1]=v
                if Y[0]==X[0]:
                    u=sum(W[x]*(x-max(y for y in Y if y<=x)) for x in X)
                    if opt[0] is None or u<opt[0]:opt[0]=u
            assert opt==[D[k-1],A[k-1]]
    return count,brute,maximum,max(u/v for u,v in zip(D[:-1],A[:-1]))

def main():
    nodes=intervals=brute=sizes=0
    minmass=F(1);maxpair=maxopt=F(0)
    for m in range(2,12):
        for kind in (0,1):
            T=Tree(m,kind)
            n,ratio=check_tree(T)
            minmass=min(minmass,ratio)
            nodes+=n
            if m<=7:
                count,choices,pair,opt=dp(T)
                intervals+=count;brute+=choices;sizes+=n
                maxpair=max(maxpair,pair);maxopt=max(maxopt,opt)
    print('PASS exact trees m=2..11, two width families, nodes=%d'%nodes)
    print('PASS smallest ratio of remaining weight to m^2 times deepest weight %.8g'%float(minmass))
    print('PASS both orientations=%d, DP sizes=%d, exhaustive sets=%d'%(intervals,sizes,brute))
    print('PASS largest observed cost ratios, two ends %.8g, optimal %.8g'%(float(maxpair),float(maxopt)))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
