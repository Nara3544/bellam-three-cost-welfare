from math import isqrt
U=10**9
A=405*U//100
SAFE=10**7*U
NBOX=NCELL=DEPTH=0
MBOUND=0

def up(x,y):return (x+y-1)//y
def md(x,y): assert x>=0 and y>=0; return x*y//U
def mu(x,y): assert x>=0 and y>=0; return up(x*y,U)
def dd(x,y): assert x>=0 and y>0; return x*U//y
def du(x,y): assert x>=0 and y>0; return up(x*U,y)
def sd(x):return isqrt(x*U)
def su(x):return sd(x)+1
def el(x):
    assert 0<=x<=2*U
    v=U
    for j in range(16,0,-1):v=U+md(x,v)//j
    return v

def phi(x):
    assert 0<=x<=2*U
    v=2*U
    for j in range(16,1,-1):v=U+up(mu(x,v),j)
    return v
def logone(l):
    y=U+l;b=U;k=0
    while y>=2*b:b*=2;k+=1
    w=du(y-b,y+b);v=mu(w,w);s=U//16
    for j in range(19,0,-2):s=up(U,j)+mu(v,s)
    return 2*mu(w,s)+k*693147181

def opt(beta,d,P,cap,lam):
    if not d or not cap or mu(beta,P)<=lam:return 0
    if cap<P and md(md(sd(beta),d),P-cap)>mu(su(mu(lam,P)),d+cap):
        return mu(cap,max(0,du(mu(beta,d),d+cap)-dd(lam,P-cap)))
    t=max(0,su(mu(beta,P))-sd(lam))
    return mu(mu(t,t),du(d,P+d))

def integral(box,beta,price,err,N):
    global NCELL,MBOUND
    p,P,k,K,r,R,l,L=box
    qhi=du(P,U+r);c=U+qhi;del_=du(mu(P,R),U+R)
    base=md(price,el(k));lm=md(base,U+dd(U,qhi));rhs=md(base,r)-err+max(0,l-logone(l))
    if rhs<=0:return False
    total=0
    for i in range(N):
        a=l*i//N;b=l*(i+1)//N;top=up(L*(i+1),N)
        corr=U+du(mu(top,top),2*p)
        cap=del_+up(L*(2*i+1),2*N)
        v1=up(L*(N-i),N);v2=up(L*(N-i-1),N)
        h1=mu(v1,phi(min(K,du(v1,p))));h2=mu(v2,phi(min(K,du(v2,p))))
        assert h1>=h2
        w=dd(U+a,2*(U+up(l*(i+1),N)))
        h=h1-md(h1-h2,w)
        lam=dd(md(lm,md(U+a,U+a)),corr)
        val=opt(beta,mu(c,h),P,cap,lam)
        mult=du(mu(up(L,N),corr),md(U+a,U+b))
        total+=mu(mult,val);NCELL+=1
        MBOUND=max(MBOUND,total)
        if total>=rhs:return False
    return total<rhs

def prove(box,band,depth=0):
    global NBOX,DEPTH
    NBOX+=1;DEPTH=max(DEPTH,depth);assert NBOX<=50_000_000
    p,P,k,K,r,R,l,L=box
    lo,hi,price,err=band
    lo=(lo-1)*U;hi=(hi-1)*U
    if md(p,U+k)>hi or mu(P,U+K)<lo:return
    P=min(P,du(hi,U+k));p=max(p,dd(lo,U+K))
    if p>P:return
    k=max(k,dd(U+dd(md(U+l,U+A),P),A))
    K=min(K,du(hi,p)-U)
    if k>K:return
    if mu(A,K)<=U:return
    L=min(L,du(mu(P,mu(A,K)-U),U+A)-U)
    if l>L:return
    ex=el(k);gap=max(0,ex-U-k)
    if md(U+r,ex)+md(p,gap)>U+A:return
    R=min(R,du(U+A-md(p,gap),ex)-U)
    if r>R:return
    beta=du(mu(mu(K,P)-l,U+R),U+R+P)
    base=dd(U+dd(md(p,k),U+p),A)
    if beta<U:
        if mu(mu(beta,P),L)<md(base,ex):return
        if mu(mu(mu(beta,P),R),U+L)<md(U-beta,l)//2:return
        if not err and mu(mu(beta,P),L)<md(price,ex):return
    widths=[mu(du(P-p,p),14*U//10),du(K-k,k),du(R-r,U//20+r),mu(du(L-l,U//4+l),12*U//10)]
    j=max(range(4),key=lambda j:widths[j]);sp=widths[j]
    N=4 if sp>15*U//100 else 8 if sp>55*U//1000 else 16 if sp>22*U//1000 else 32 if sp>7*U//1000 else 64
    box=[p,P,k,K,r,R,l,L]
    chosen=max(price,base);chosenerr=err if price>base else 0
    if integral(box,beta,chosen,chosenerr,N) or (chosenerr and integral(box,beta,base,0,N)):return
    if depth>=68 or sp<100:
        assert integral(box,beta,chosen,chosenerr,2048) or (chosenerr and integral(box,beta,base,0,2048)), (box,band,depth)
        return
    j*=2;mid=(box[j]+box[j+1])//2
    low=box.copy();high=box.copy();low[j+1]=high[j]=mid
    prove(low,band,depth+1)
    prove(high,band,depth+1)

bands=((1,20,0,0),(20,24,60,3),(24,29,70,3),(29,30,80,1),(30,32,80,0),(32,36,90,0),(36,42,100,0),(42,48,115,0),(48,54,130,0))
for lo,hi,price,err in bands:
    NBOX=NCELL=DEPTH=0
    prove([8*U//10,43*U,24*U//100,163*U//100,0,41*U//10,0,20*U],(lo,hi,price*U//100,err*U//100))
    print(lo,hi,"PASS",NBOX,NCELL,DEPTH,flush=True)
print("Max sum (scaled)",MBOUND)
