"""Seven-cost tiny-atom deletion. Integers and fractions only."""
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
        assert 6*z<=a<=A
        Q=D*(5*D)**5
        q=(D-z)*(5*D-a+z)**5
    else:
        Q=(6*D)**6
        q=(6*D-a)**6
    LQ=lo(Q,q)
    s=ml(a,D-u);S=mh(A,D-t)
    if s*20>7*D and max(0,LQ-D-mh(a,D-t))*25>3*D:return 1
    if mh(C,S)<=LQ:return 1
    d=max(0,LQ-D-mh(a,D-t))
    if d*T>K*u:return 1
    r=d*T//K
    x=hi(5*S,12*D)
    if z and S:
        w=max(0,s//6-mh(z,D-r))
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
calls=0;md=0
print(gate([(3*D//8,3*D//4),(0,9*D//32)],-(-D//125)),calls,md)
from fractions import Fraction as Q
z=Q(1,125);d=Q(3,25);E=Q(7,20)
k=Q(462573,100000);δ=Q(2367,500)-k;C=k+1
U=(δ/z-k/(1-z))*(E-z)
assert δ/z-k/(1-z)>0
assert U+E-z>0
for a,b in [(U+E-z,k),(U+(E-z)*d/(1+E),k+C*(E-z)/(1+E))]:
    assert a>0 and b>0
    assert a-k-d>=0 or 4*d*b>(k+d-a)**2

print("PASS 1/125")
