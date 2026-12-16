"""One-file small-s proof for seven costs; Python >=3.9, no imports."""
K,T=462573,100000
R=44
BASE=1<<36
def lo(x,y):
    return x*BASE//y
def hi(x,y):
    return -((-x*BASE)//y)
def mult(x,y):
    return x*y//BASE
def mulh(x,y):
    return -((-x*y)//BASE)
def bound(a,b,t,u,dep=0):
    # A in [a,b], t in [t,u]
    global calls,depth
    depth=max(depth,dep);calls+=1
    if dep>60:raise ArithmeticError("unresolved box")
    q=hi((6*BASE-a)**6,(6*BASE)**6)
    S=mulh(b,BASE-t)
    if (K+T)*mulh(q,S)<=BASE*T:return 1
    d=lo((6*BASE)**6,(6*BASE-a)**6)-BASE-mulh(a,BASE-t)
    if d*R*T>BASE*K:return 1
    s=lo(d*T,BASE*K)
    if s>u:return 1
    d=max(d,0);s=max(s,0);assert d>=0 and u>0
    v=mult(a,BASE-u)
    U=BASE
    H=4*BASE
    for _ in range(28):
        W=(U+H)//2
        if W**6*u<=(u+v)*BASE**6:U=W
        else:H=W
    L=6*(U-BASE)
    M=hi(5*S,12*BASE)
    # replace 1/(1-s0) by R/(R-1) only for positive terms
    first=mulh(S,hi(2*M+3*hi(u*M,(u+M)*BASE),5*BASE))
    J=hi(R*first,(R-1)*BASE)-mult(s,v)
    # negative coefficient of L is at most -d0*(1-(K+1)t/((1-1/R)K))
    g=BASE-hi((K+T)*u*R,(R-1)*K*BASE)
    if g>=0 and q*(K*S+(K+T)*J-T*mult(mult(d,g),L))<=T*BASE**2:return 1
    if (b-a)>(u-t):
        m=(a+b)//2
        return bound(a,m,t,u,dep+1)+bound(m,b,t,u,dep+1)
    m=(t+u)//2
    return bound(a,b,t,m,dep+1)+bound(a,b,m,u,dep+1)
assert (6*5)**6*T*R>(5*6-2)**6*(T*R*7//5+K)
calls=0;depth=0
print("PASS",R,bound(0,hi(2,5),0,BASE),"leaves",depth,"depth",calls,"calls")
