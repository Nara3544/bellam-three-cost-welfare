"""Rational tests for (M3)--(M7), with the suffix evaluated without truncation.
The starting continuous row is allowed synthetic values. No C++ dependencies.
"""
from direct import R,J
from random import Random
from math import factorial

def moments(a,S):
    # Each entry contains values at the first argument t and derivatives in S.
    # Degree counts how often a second branch was chosen, including the K source.
    def row(i,t):
        if not i:return [[J(1),J(t),J(t*t),J(0)]]
        b=a[i-1];x=b*(1-t)
        d=S+sum(a[:i-1])+x
        L=row(i-1,t+x)+[[J(0) for k in range(4)]]
        right=row(i-1,x)
        for j,line in enumerate(right):
            for k,z in enumerate(line):
                L[j+1][k]+=b*t*z/d
        L[1][3]+=b*t
        return L
    rows=row(len(a),R(1))
    rows.extend([[J(0) for k in range(4)] for _ in range(max(0,3-len(rows)))])
    return rows

def validate_prefix(a,S,t):
    def at(i,t):
        if not i:return R(1),R(0)
        b=a[i-1];x=b*(1-t);v=sum(a[:i-1])
        m,g=at(i-1,t+x)
        w,z=at(i-1,x)
        den=S+v+x
        u=m+b*t*w/den
        h=g+b*t*(1+z/den)
        assert 1<=u<=(S+v+b+t)/S
        assert 0<=h<=(v+b)*t+(v+b)**2/2
        return u,h
    return at(len(a),t)

def case(a,S,K,d,rng):
    D=sum(a)
    Q=S+D
    assert S>D*D/8
    rows=moments(a,J(S,1))
    (M,Jt,Rt,G),(M1,J1,R1,G1),(M2,J2,R2,G2)=(
        [sum(k,J(0)) for k in zip(*rows)],rows[1],rows[2])
    def same(t,x=0):
        assert t.c==0 and t.x==x
    same(J(S,1)*M+Jt-(1+J(Q,1)))
    same(J(S,1)*M1+J1+G2-D)
    assert G1.c==D and G1.x==0
    assert D/(S*Q)<=-M1.x<=-M.x<=D/(S*S)
    assert 0<=-G2.x<=-G.x<=D/2*(1+D/4)*(D/Q)**2<=D/2
    assert all(x.x<=0 for row in rows for x in row)
    assert validate_prefix(a,S,R(1))==(M.c,G.c)
    validate_prefix(a,S,R(0))
    validate_prefix(a,S,R(rng.randrange(1,32),32))
    # Differentiate 1+Q minus the entire suffix applied to the continuous row.
    # Negative sign gives H. d'=-1. Symbols for endpoint integral values.
    P,W,L,E,I=(R(rng.randrange(1,40),40) for j in range(5))
    u,p,u1,p1=(R(rng.randrange(-25,26),18) for j in range(4))
    A0=K+u/S-p;A1=K-d/S-p1
    U=S*p-u;U1=S*p1-u1
    Uj=J(u,p+E+S*P);Pj=J(p,A0+P)
    root=(Uj*M+Pj*Jt+K*G).x-1
    total=(1+Q)*P+E*M.c
    H=total-1+K+u/S+A0*(Jt.c-1)-U*M.x+K*G.x
    assert root==H
    Uj=J(u1,p1+L-W);Pj=J(p1,A1+W)
    # coefficient two, evaluated at t=1, has derivative u1/S+I.
    root=(J(-d,1)*(1+M1+M2)+Uj*(1+M1)+Pj*(1+J1)+K*(G1+G2)).x+u1/S+I-1
    total=L+I+(1+L-W)*M1.c+W*J1.c+M2.c
    Hhat=total+K+(u1-d)/S+A1*J1.c-(d+U1)*M1.x-d*M2.x+(K-p1)*G2.x
    assert root==Hhat
    # Apply an ordinary width at the current q=S and take the second derivative
    # with respect to that width before subtracting continuous advancement.
    def local(t,depth):
        x=J(0,1);w=x*(1-t)
        if depth==0:return R(0)
        if depth==1:
            return (x*t*(K-d/(S+w))).y-(A1+(d/S**2-A1)*t)
        if depth==2:
            # p2 cancels from the suffix evaluated at t=1.
            assert t==1
            return (x*t*(u1+p1*w)/(S+w)).y-U1/(S*S)
        return (x*t*(K+(u+p*w)/(S+w))).y-(A0+(U/S**2-A0)*t)
    def apply(row,deg):
        if deg==2:return local(R(1),deg)
        a,b,c=(local(x,deg) for x in (R(0),R(1,2),R(1)))
        second=2*(a+c-2*b)
        return a*row[0].c+(c-a-second)*row[1].c+second*row[2].c
    h=H-apply((M,Jt,Rt),-1)
    ht=Hhat-apply(rows[0],2)-apply(rows[0],1)-apply(rows[1],1)
    # Independently differentiate the closed expressions for the position.
    q=J(S,1)
    m=J(M.c,-Jt.c/S);j=J(Jt.c,Jt.c-M.c);z=J(Rt.c,2*(Rt.c-Jt.c))
    m1=J(M1.c,-1/S);j1=J(J1.c,J1.c-M1.c);z1=J(R1.c,2*(R1.c-J1.c))
    e=J(U,S*A0)/q; y1=J(U1,S*A1)
    hq=H+(K-e)*(m-j)+e/q*(2*z-j)
    htq=Hhat+(K-J(p1,A1)-d/q)*(m1-j1)+(d+y1+d*(2*z1-j1))/(q*q)
    assert h==hq.c and ht==htq.c,(a,S,h-hq.c,ht-htq.c,local(R(1),-1),local(R(1),2),local(R(1),1))
    assert h+S*hq.x/2==H+K*(M.c-Jt.c)-(K+U/S)*(Jt.c-Rt.c)
    assert ht+S*htq.x/2==Hhat+(K-p1)*(M1.c-J1.c)-2*d/S*(J1.c-R1.c)

def sign():
    # r=.1, B=.4, no suffix. d/r<1.5. The upper constant .33
    # in a swapped version of (W4) would be false.
    B=R(2,5);k=R(403,100);slack=R(33,100)
    upper=sum(B**n/factorial(n) for n in range(4))+B**4/factorial(4)/(1-B/5)
    assert upper<R(3,2)
    assert (1-B)*(k-R(3,2))>slack
    print("PASS signed integral error, old reversed upper bound excluded at r=1/10 B=2/5")

def main():
    if not __debug__:raise ValueError('requires assertions')
    rng=Random(742028)
    ncase=0
    for n in range(9):
        for k in (403,436):
            for i in range(4):
                a=[R(rng.randrange(0,24),160) for _ in range(n)]
                if i==0:a.sort()
                elif i==1:a.sort(reverse=True)
                elif i==2 and n:a[0]=R(0)
                else:a=a[::-1]
                S=max(R(1,32),sum(a)**2/8+R(1,128))+R(i,24)
                case(a,S,R(k,100),R(rng.randrange(1,30),50),rng)
                ncase+=1
    print('PASS exact suffix and position formulas M3-M7, synthetic continuous rows, lengths 0..8, cases',ncase)
    sign()
if __name__=='__main__':main()

