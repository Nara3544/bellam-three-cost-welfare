"""Check fixed-point arithmetic against Python integers; check the polynomial
adjoint against exact differentiation by a different recurrence and the full
finite tree. The analytical tail bound is very loose for these small tests."""
from fractions import Fraction as Q
from math import comb,prod
from identity import J,rows
import sys,subprocess

unit=1<<96

def direct(n,d,K,r,a):
    if d>=96:
        return 1+r+sum(a)-rows(r,a,K)[3](n,Q(1))[0]
    # Coefficients from a binomial shift, not the in-place shift algorithm.
    q=r
    w=[1+r+sum(a)-(1+r)/prod(1-b for b in a)]+[0]*d
    for b in a:
        q+=b
        row=[sum(comb(i,j)*w[i]*b**(i-j) for i in range(j,d+1))
             for j in range(d+1)]
        h=[v*(1-b)**j for j,v in enumerate(row)]
        h[1]=h[1]+b*K
        for j in range(d):
            h[j+1]=h[j+1]+b/q*sum(row[i]*(-b)**i*(b/q)**(j-i) for i in range(j+1))
        w=h
    return 1+q-sum(w)

def jet(n,d,values):
    def bound(v,j,e=0):
        assert len(values)==2*(n+3)
        assert values[2*j]-e<=unit*v<=values[2*j+1]+e,(n,d,j,float(v))
    for j in range(n+2):
        r=J(Q(3,32),int(j==0))
        a=[J(Q(10+i,256),int(i==j)) for i in range(1,n+1)]
        K=J(Q(17,4),int(j==n+1))
        loss=direct(n,d,K,r,a)
        tail=d==96
        if tail:
            assert Q(1,16)<r.x<Q(1,10) and sum(b.x for b in a)<Q(59,100)
            assert all(b.x<Q(1,10) for b in a)
            # The same Cauchy estimate applies to K by |K|<4.56.
            theta=max(b.x/(r.x+sum(t.x for t in a[:i+1])) for i,b in enumerate(a))+Q(1,1<<14)
            assert (1<<106)*theta**d<=1
        bound(loss.x,0,4 if tail else 0)
        bound(-loss.y if j==n+1 else loss.y,1 if j==n+1 else 2+j,(1<<22) if tail else 0)
    return n+2

if __name__=='__main__':
    if not __debug__:raise RuntimeError("requires assertions")
    count={};der=0
    for line in subprocess.check_output([sys.argv[1]],text=True).splitlines():
        op,*arr=line.split()
        x=list(map(int,arr))
        count[op]=count.get(op,0)+1
        if op=='floor':
            a,b,y=x
            assert a*b//unit==y
        elif op=='mul':
            l,h,r,s,a,b=x
            c=[v*w for v in (l,h) for w in (r,s)]
            assert min(c)//unit==a and max(c)//unit+1==b
        elif op=='rec':
            c,l,h=x
            assert 0<c and l*c<=(unit**2)<=h*c
        elif op=='jet':
            der+=jet(x[0],x[1],x[2:])
        else:raise ValueError(op)
    assert count==dict(floor=10000,mul=10000,rec=10000,jet=15)
    print('PASS integer floor, signed interval products and reciprocals',30000)
    print('PASS polynomial/recurrent full-tree derivatives',der,'orders 4,12,96 through m=9')
