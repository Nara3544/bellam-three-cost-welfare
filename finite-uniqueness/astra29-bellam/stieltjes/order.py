"""Check the three scalar inequalities in the proof for all derivative orders.
All arithmetic used in the proof is integer arithmetic, with unit 1/S."""
from functools import lru_cache
from math import isqrt
from fractions import Fraction as Q
S=1<<44

def up(n,d):
    return -(-n//d)

@lru_cache(None)
def expneg(x):
    # (1-z/N)^N <= exp(-z) <= (1+z/N)^(-N) for z=x/S.
    assert 0<=x<=16*S
    N=1<<18
    a=S-up(x,N)
    b=up(S*S*N,S*N+x)
    for _ in range(18):
        a=a*a//S
        b=up(b*b,S)
    return a,b

@lru_cache(None)
def gj(x):
    l,h=expneg(x)
    return S-h,S-l,max(0,S-up((S+x)*h,S)),S-(S+x)*l//S

def expdown(x):
    # Round input up to a multiple of 1/4096.
    return expneg(up(x,S>>12)*(S>>12))[0]

def passes(A,B,C,eta):
    assert A>=0 and B>=0 and eta>=0
    # sqrt(A)+sqrt((1+eta)B) > sqrt(C)
    return (isqrt(S*A)+isqrt((S+eta)*B))**2>S*C

def large(box,n):
    c,C,m,M=box
    M=min(M,up(10*(S-c),3))
    if m>M:return True
    A=B=0
    for i in range(n):
        z=up(M*(i+1),n)
        w=(2*n-2*i-1)*expdown(z)
        A+=w
        B+=w*max(0,c-up(z,2))
    return passes(3*A//(20*n*n),B//(2*n*n*S),C,m)

def clip(box,second):
    v,V,a,A,d,D=box
    gl,gh,jl,jh=gj(V)
    ph=min(up(V,2), up(S*jh,gl)) if gl>0 else up(V,2)
    if second:
        start=254*S//1000+v
        a=max(a,(start-3*ph)//2)
        D=min(D,up(3*S*S,start))
        d=max(d,S*S//(up(26*S,100)+V))
    else:
        start=776*S//1000+v
        a=max(a,(start-4*ph)//3)
        D=min(D,up(4*S*S,start))
    if a>A or d>D:return
    return v,V,a,A,d,D

def small(box,n,second):
    v,V,a,A,d,D=box
    C=gj(V)[1]-d*gj(v)[2]//S
    eta=d*a//S
    U=H=0
    for i in range(n):
        l=a*i//n
        h=up(A*(i+1),n)
        w=(2*n-2*i-1)*expdown(up(D*h,S))
        e=D
        if second:
            den=V+up(26*S,100)
            e=up(D*den,den+l)
        g,_,j,J=gj(v+l)
        f,_,_,K=gj(V+h)
        U+=w*j
        H+=w*max(0,min(g-up(e*J,S),f-up(e*K,S)))
    return passes(U//(2*n*n*S),H//(2*n*n*S),C,eta)

def prove(kind,maxn=128):
    if kind==1:
        init=(0,S,0,up(10*S,3))
    else:
        init=(0,3*S//4,0,S,0,(12 if kind==2 else 6)*S)
    stack=[(init,0)]
    kept=removed=nodes=depth=cells=0;peak=0
    while stack:
        box,level=stack.pop()
        depth=max(depth,level)
        nodes+=1
        if kind!=1:
            box=clip(box,kind==2)
            if box is None:
                removed+=1
                continue
        n=min(maxn,1<<max(3,min(7,level//4+1)))
        ok=large(box,n) if kind==1 else small(box,n,kind==2)
        if ok:
            kept+=1
            cells+=n
            peak=max(n,peak)
            continue
        assert level<54,(kind,n,[x/S for x in box])
        if kind==1:
            t=[3,1]
        else:
            t=[20,4,1]
        i=max(range(0,len(box),2),key=lambda k:t[k//2]*(box[k+1]-box[k]))
        z=(box[i]+box[i+1])//2
        assert box[i]<z<box[i+1]
        stack.append((box[:i]+(z,)+box[i+1:],level+1))
        stack.append((box[:i+1]+(z,)+box[i+2:],level+1))
    assert nodes+1==2*(kept+removed)
    print('PASS case',kind,'nodes',nodes,'discarded',removed,'accepted',kept,
          'integral cells',cells,'peak',peak,'depth',depth,flush=True)

def constants():
    # Directed rational enclosures of phi and phi-prime, via exp(x).
    def e(x):
        t=y=Q(1)
        for i in range(1,60):
            t=t*x/i
            y+=t
        assert 1<=x<=5
        return y,y+t*x/60/(1-x/61)
    def phi(x):
        l,h=e(x)
        return 1-x/(l-1),1-x/(h-1)
    assert phi(Q(3,2))[0]>Q(569,1000)
    # 1 - (3/4)/(exp(3/4)-1) > 3/10.
    assert sum(Q(3,4)**i/den for i,den in enumerate([1,1,2,6]))>1+Q(15,14)
    steps=[(2,'1.035658479401893193351340'),
           (3,'1.632306592717480565389208'),
           (4,'2.049096986926213058800674'),
           (5,'2.368062296245544758223969'),
           (10,'3.332860523651998051030647'),
           (20,'4.258650462718585384466049')]
    def dp(x):
        l,h=e(x)
        return ((x-1)*l+1)/(h-1)**2,((x-1)*h+1)/(l-1)**2
    for n,xx in steps:
        x=Q(xx)
        y=x+Q(1,10**24)
        assert dp(x)[0]*(n+1)>1 and dp(y)[1]*(n+1)<1
        lo=(n+1)*phi(x)[0]-x
        hi=(n+1)*phi(y)[1]-x
        if n==2:
            assert Q(254,1000)<lo<hi<Q(26,100)
        a,b=lo*10**20//1,up((hi*10**20).numerator,(hi*10**20).denominator)
        assert b==a+1
        print('PASS r',n,'in units 1e-20',a,b)

if __name__=='__main__':
    if not __debug__: raise ValueError('run with assertions')
    constants()
    for kind in [1,2,3]:
        prove(kind)

