"""Ordered profit-drop exclusion strengthened, exact integer arithmetic."""
K,T=462573,100000
D=1<<32
R=3*D//4
DELTA=11000
C=(K+T)*D//T+1
M=K*D//T+1
def lo(x,y):return x*D//y
def hi(x,y):return -lo(-x,y)
def ml(x,y):return x*y//D
def mh(x,y):return -ml(-x,y)
def root(j,s,u):
    if j==1:return lo(s,u)
    l=D;h=8*D
    for _ in range(21):
        m=(l+h)//2
        if m**j*u<=(u+s)*D**j:l=m
        else:h=m
    return j*(l-D)
def check(j,box,depth=0):
    global calls,md
    calls+=1;md=max(md,depth)
    if depth>112:raise ArithmeticError(('undecided',j,[tuple(v/D for v in row) for row in box]))
    n=6-j
    (a,A),(b,B),(t,u),(h,H)=box
    p=(j*D-a)**j; P=(j*D)**j
    r=(n*D-b)**n; Q=(n*D)**n
    lower=lo(P*Q,p*r)
    y=D-t
    Y=D-u
    S=mh(A,y)
    s=ml(a,Y)
    g=ml(h,Y);G=mh(H,y)
    V=mh(B,G)
    v=ml(b,g)
    if (K+T)*(S+V)<=T*lower:return 1
    d=max(0,lower-D-mh(a,y)-mh(b,G))
    if d*T>K*u:return 1
    tax=lo(P*(Q-r),p*r)
    delta=max(0,tax-mh(b,G))
    L=root(j,s,u)
    TK=mh(C,V)
    gate=ml(DELTA*D//T,s)+tax+ml(delta,L)
    if gate>=TK:return 1
    x=hi((n-1)*V,2*n*D)
    z=D+S-g+x
    if j<=4:
        m=S+x
        f=hi(2*m+3*hi((D-g)*m,(D-g+m)*D),5*Y) if Y else D
        TK=min(TK,mh(V,max(0,M+mh(C,f)-lo(d,z))))
        us=D-hi(mh(R,y)*p,D*P)
        TK=min(TK,mh(V,max(0,M+C-lo(ml(C-1,us)+d,z))))
    if gate>=TK:return 1
    cap=C
    if h>0:
        w=ml(h,Y)
        s0=lo(w,R)
        u0=D-hi(s0*p,D*P)
        cap=min(C,max(0,M+C-lo(ml(C-1,u0)+d,D+S-s0)))
    if j==5:
        gst=S-g+hi(g*p,D*P)
        w=mh(cap,gst)-d
        TK=min(TK,mh(V,max(0,M+hi(w,(D+s-G) if w>=0 else (D+S-g)))))
        if gate>=TK:return 1
    x=hi((j-1)*S,2*j*D)
    if j==1:g1=0
    else:g1=hi((j-2)*x+j*hi(u*x,(u+x)*D),2*(j-1)*D)
    H1=mh(A,g1)
    penalty=ml(d,L)
    if K*D>=T*mh(cap,u):
        H1=max(0,H1-ml(d*T//K,max(0,s-mh(u,L))))
    if mh(M,S)+mh(cap,H1)-penalty+TK<=lower:return 1
    k=max(range(4),key=lambda l:(box[l][1]-box[l][0])*[8,8,8,1][l])
    v,w=box[k];h=(v+w)//2
    assert v<h<w
    xx,yy=box[:],box[:];xx[k]=(v,h);yy[k]=(h,w)
    return check(j,xx,depth+1)+check(j,yy,depth+1)
for j in range(1,6):
    calls=0;md=0
    print(j,check(j,[(0,j*D),(0,(6-j)*D),(0,D),(0,R)]),calls,md,flush=True)
