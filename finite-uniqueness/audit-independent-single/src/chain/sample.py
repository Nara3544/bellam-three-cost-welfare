"""Cross-check the source and prefix in the C++ proof against the unsimplified jets."""
import sys
from fractions import Fraction as R
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from wide.direct import kernel


def main():
    records=0
    for line in sys.stdin:
        X=line.split()
        assert len(X)==23
        n=int(X[0])
        r,v,a,b,g,u,W,Y,k=[R(int(x),1024) for x in X[1:10]]
        assert n*v*v/(2*(1-v))<=R(74,1000)
        q=r+n*v
        Z=q+a
        p=Z+g
        z=1-(1-b)*Y
        def source(s,alpha):
            y=u*(1-s)
            A,B,At,Bt=kernel(q,a,y)[3:7]
            c=alpha*q/a
            return Z*(A+c*B)/a,Z*(At+c*Bt)/(a*(1-s))
        def pref(s):
            return (1-s)/(1-k*s)**2,-1/(1-k*s)**2+2*k*(1-s)/(1-k*s)**3
        def row(f):
            t,d=f(0)
            D=(f(b)[0]-t)/b
            tail=W*Y*f(z)[1]
            return t/p-D+tail,(p+b)*(d-D)/b+tail
        out=row(lambda s:source(s,0))+row(lambda s:source(s,1))+row(pref)
        data=[R(float(x)) for x in X[10:]]
        for i,x in enumerate(out):
            assert data[2*i]<=x<=data[2*i+1],(records,i,x,data[2*i:2*i+2])
        total=0
        for j in range(1,n+1):
            t=(1-v)**(n-j)
            delta=v/(r+j*v)
            total+=Z*u*delta*t/(1-delta+delta*t*(1-a)*u)**2
        assert total<=data[-1]
        records+=1
    assert records==512
    print('PASS independent rational source, prefix and mass',records,'records',7*records,'enclosures')


if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    main()
