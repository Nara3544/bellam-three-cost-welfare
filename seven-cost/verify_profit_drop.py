"""Seven-cost ordered profit drop exclusion; Python integers only."""
K,T=462573,100000
R,H=5,8
D=1<<32
DELTA=11000
def lo(x,y):return x*D//y
def hi(x,y):return -lo(-x,y)
def ml(x,y):return x*y//D
def mh(x,y):return -ml(-x,y)
def check(j,box,depth=0):
    global calls,md
    calls+=1;md=max(md,depth)
    if depth>85:raise ArithmeticError(('undecided',j, [tuple(v/D for v in row) for row in box]))
    n=6-j
    (a,A),(b,B),(t,u)=box
    p=(j*D-a)**j; P=(j*D)**j
    r=(n*D-b)**n; Q=(n*D)**n
    lower=lo(P*Q,p*r)
    y=D-t
    S=mh(A,y)
    s=ml(a,D-u)
    V=hi(B*y*R,H*D*D)
    if (K+T)*(S+V)<=T*lower:return 1
    d=max(0,lower-D-ml(a,y)-hi(b*y*R,H*D*D)-1)
    if d*T>K*u:return 1
    l=D;h=8*D
    for _ in range(24):
        m=(l+h)//2
        if m**j*u<=(u+s)*D**j:l=m
        else:h=m
    L=j*(l-D)
    tax=lo(P*(Q-r),p*r)
    assert tax>=lo(b*R*y,H*D*D)-1
    if DELTA*s+T*tax+T*ml(max(0,tax-V),L)>=(K+T)*V:return 1
    X=hi((j-1)*A,2*j*D)
    if (K*S+(K+T)*(V+mh(S,X))-T*ml(d,L))<=T*lower:return 1
    if u<D:
        x=hi((j-1)*S,2*j*D)
        g=hi(2*x+3*hi(u*x,(u+x)*D),5*(D-u))
        J=mh(S,g)
        if K*S+(K+T)*(V+J)-T*ml(d,L)<=T*lower:return 1
    k=max(range(3),key=lambda l:box[l][1]-box[l][0])
    v,w=box[k];h=(v+w)//2
    assert v<h<w
    xx,yy=box[:],box[:];xx[k]=(v,h);yy[k]=(h,w)
    return check(j,xx,depth+1)+check(j,yy,depth+1)
for j in range(1,6):
    calls=0;md=0
    print(j,check(j,[(0,j*D),(0,(6-j)*D),(0,D)]),calls,md,flush=True)
