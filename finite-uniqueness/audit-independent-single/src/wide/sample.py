"""Compare the two-tail formula against jets of the original function using exact rational data."""
import sys
from direct import R,J

def quadratic(n,k,mode,x):
    r=R(n+3,128)
    B=R(n+1,64)
    a=R((3*n)%14,64);b=R(14+n%6,64)
    S=r+B;K=R(k,100)
    p=R(3*n+5,40);w=R(4*n+2,53);l=R(n+8,16);m2=R(n+7,83)
    e=R(67-n,67)
    dr,ds,da,db=x
    rr=dr*dr/(1+r)
    r=J(r,dr,rr);S=J(S,ds,rr)
    B=S-r
    a=J(a,da,-da*da/(1-a)); b=J(b,db,-db*db/(1-b))
    E=J(e,-e*B.x,e*B.x**2)
    L=J(l,ds/S.c-dr/r.c,(rr/S.c-ds*ds/S.c**2)-(rr/r.c-dr*dr/r.c**2))
    # Endpoint derivative rules, differentiated using first order jets.
    dp=(p-1/r.c)*dr+e*ds/S.c
    dw=-e*dr/r.c+(1/S.c-w)*ds
    dP=(J(p,dp)-1/r)*J(dr,rr)+E/S*J(ds,rr)
    dW=-E/r*J(dr,rr)+(1/S-J(w,dw))*J(ds,rr)
    dM2=(J(p,dp)-L)/r*J(dr,rr)+(L-J(w,dw))/S*J(ds,rr)
    assert dP.c==dp and dW.c==dw
    P=J(p,dp,dP.x);W=J(w,dw,dW.x);M2=J(m2,dM2.c,dM2.x)
    D=a+b;Q=S+D;R1=S+a
    C=(1+r)/(E*(1-a)*(1-b));d=C-1-Q
    H=a/S+b/R1;Y=a*b/R1
    # Act on the two continuous prefix rows by the two discrete layers.
    mc=E+(1+S)*P
    gc=(r-1)*(mc-1)+(1+S)*L-B
    root=K*gc-d*mc
    slope=K*L-(d+K*(1-r))*P
    u=root-slope
    T=1+Q-root-u*H-slope*Y-K*D
    mh=1+L+M2
    gh=2*B-(1+r)*L+P
    rh=K*gh-d*mh
    ph=K*(1-E)-d*W
    u1=K*B-d*L-ph
    HAT=1+Q-rh-(u1-d)*H-ph*Y-K*D
    return (HAT if mode==0 else T if mode==1 else T-HAT/4).y

def main():
    seen=set()
    N=0
    margin=R(0)
    for row in sys.stdin:
        parts=row.split()
        assert len(parts)==23
        n,k,mode=map(int,parts[:3])
        assert (n,k,mode) not in seen
        seen.add((n,k,mode))
        a=list(map(R.from_float,map(float,parts[3:])))
        def basis(i,j):return [R(int(t in (i,j))) for t in range(4)]
        d=[quadratic(n,k,mode,basis(i,i)) for i in range(4)]
        for i in range(4):
            for j in range(i,4):
                v=d[i] if i==j else (quadratic(n,k,mode,basis(i,j))-d[i]-d[j])/2
                lo,hi=a[:2];del a[:2]
                assert lo<=v<=hi,(n,k,mode,i,j,v,lo,hi)
                margin=max(margin,(hi-lo)/(1+abs(v)))
                N+=1
    assert seen=={(n,k,m) for n in range(1,33) for k in (403,436) for m in range(3)}
    assert margin<R(1,10**8)
    print("PASS rational jets enclosed by actual two-tail matrix, synthetic integral values",len(seen),"matrices",N,"entries")
if __name__=='__main__':
    if not __debug__:raise ValueError("requires assertions")
    main()
