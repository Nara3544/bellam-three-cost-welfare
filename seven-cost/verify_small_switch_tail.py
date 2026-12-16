"""Ordered small-s exclusion. Standard Python only; integer enclosures."""
K,T=462573,100000
R=38
BASE=1<<36
def lo(x,y):
    return x*BASE//y
def hi(x,y):
    return -((-x*BASE)//y)
def mult(x,y):
    return x*y//BASE
def mulh(x,y):
    return -((-x*y)//BASE)
def bound(box,dep=0):
    global calls,depth
    depth=max(depth,dep);calls+=1
    if dep>82:raise ArithmeticError(('unresolved box',box))
    (a,A),(b,B),(t,u)=box
    D=(BASE-a)*(5*BASE-b)**5
    Q=BASE*(5*BASE)**5
    q=hi(D,Q)
    v=mult(b,BASE-u)
    n=mulh(B,BASE-t)
    r=max(0,lo((lo(Q,D)-BASE-a-mulh(b,BASE-t))*T,K*BASE-a*T))
    if r*R>BASE or r>u:return 1
    m=mulh(A,BASE-r)
    S=m+n
    if (K+T)*mulh(q,S)<=BASE*T:return 1
    U=BASE;H=4*BASE
    for _ in range(24):
        W=(U+H)//2
        if W**5*(u+m)<=(u+m+v)*BASE**5:U=W
        else:H=W
    L=5*(U-BASE)
    h=m+hi(2*n,5*BASE)
    J=hi(R*mulh(n,hi(2*h+3*hi(u*h,(u+h)*BASE),5*BASE)),(R-1)*BASE)-mult(r,v)
    g=BASE-hi((K+T)*u*R,(R-1)*K*BASE)
    first=(R-1)*a
    if q*(K*S+(K+T)*n-K*mult(r,first))<=T*BASE**2:return 1
    if g>=0 and q*(K*S+(K+T)*J-K*mult(r,first+mult(g,L)))<=T*BASE**2:return 1
    j=max(range(3),key=lambda i:box[i][1]-box[i][0])
    l,h=box[j];m=(l+h)//2
    x,y=box[:],box[:]
    x[j]=(l,m);y[j]=(m,h)
    return bound(x,dep+1)+bound(y,dep+1)
assert 12**6*T*R>11**6*(T*R*3//2+K)
calls=0;depth=0
print("PASS",R,bound([(0,hi(1,2))]*2+[(0,BASE)]),"leaves",depth,"depth",calls,"calls")
