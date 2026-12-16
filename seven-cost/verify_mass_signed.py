"""Seven-cost necessary mass constraints; exact integer enclosures."""
D=1<<36
K,T=462573,100000
M=(K*D+T-1)//T
C=D+M
def lo(x,y):return x*D//y
def hi(x,y):return -lo(-x,y)
def ml(x,y):return x*y//D
def mh(x,y):return -ml(-x,y)
def gate(box,z,depth=0):
    global calls,md
    calls+=1;md=max(md,depth)
    if depth>80:raise ArithmeticError(('undecided',z,[tuple(v/D for v in row) for row in box]))
    (a,A),(t,u)=box
    if z:
        assert z<=a<=A<=6*z
        Q=D*(5*D)**5
        q=(D-z)*(5*D-a+z)**5
    else:
        Q=(6*D)**6
        q=(6*D-a)**6
    LQ=lo(Q,q)
    s=ml(a,D-u);S=mh(A,D-t)
    if mh(C,S)<=LQ:return 1
    d=max(0,LQ-D-mh(a,D-t))
    if d*T>K*u:return 1
    r=d*T//K
    x=hi(5*S,12*D)
    if z and S:
        w=max(0,z-mh(A,u)+ml(a-z,r)-hi(S,6*D))
        x-=lo(3*w*w,5*S*D)
        assert x>=0
    b=D;h=8*D
    for _ in range(22):
        m=(b+h)//2
        if m**6*u<=(u+s)*D**6:b=m
        else:h=m
    L=6*(b-D)
    F1=mh(A,hi(2*x+3*hi(u*x,(u+x)*D),5*D))-ml(r,s-mh(u,L))
    c1=mh(r,u)
    base=mh(M,S)-ml(d,L)
    if mh(C,c1)<=d:
        if base+mh(C,max(0,F1))<=LQ:return 1
        if u<D:
            # alpha*t <= max(t, beta*(t+.172))
            At=max(u,hi(2*(u+hi(172,1000)),5*D))
            c0=hi(2*mh(u,u)+5*hi(At*(S+u),b*D),5*(D-u))
            pos=mh(S,max(0,x-t))-ml(s,max(0,t-x))+mh(mh(u,u),L)
            F0=hi(2*max(0,pos),5*(D-u))
            if F0<F1:
                if mh(C,c0)<=d:mix=F0
                else:
                    assert c0>c1
                    theta=lo(d*D-C*c1,C*(c0-c1))
                    mix=F1-ml(theta,F1-F0)
                if base+mh(C,max(0,mix))<=LQ:return 1
    i=int(A-a<u-t)
    v,w=box[i];m=(v+w)//2
    assert v<m<w
    left,right=box[:],box[:];left[i]=(v,m);right[i]=(m,w)
    return gate(left,z,depth+1)+gate(right,z,depth+1)
for z,l,h,t,u in [(0,0,3*D//8,0,D),(0,3*D//4,6*D,0,D),(0,3*D//8,3*D//4,9*D//32,D),(D//4,3*D//8,3*D//4,0,9*D//32)]:
    calls=0;md=0
    print(z/D,l/D,h/D,t/D,u/D,gate([(l,h),(t,u)],z),calls,md,flush=True)
