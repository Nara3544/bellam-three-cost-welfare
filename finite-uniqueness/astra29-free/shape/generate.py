"""Build the exact polynomial and tail tables for the mesh certificate."""
import sys
import collections
from polynomials import coefficients, P, X as L, Y as W
from math import comb
from majorants import major, S
from fractions import Fraction as F

def emit(d=8):
    if not __debug__: raise RuntimeError("Python assertions are required")
    assert 4<=d<=11
    p=coefficients(d)
    # Both third-order tests share the same degree-two polynomial, with L or R.
    ref={(2,q,t,l,0,c):v for c,row in enumerate(p[0]) for (k,q,t,l,r),v in row.items() if k==2}
    for i,tbl in enumerate(p):
        vals={}
        for c,row in enumerate(tbl):
            for (k,q,t,l,r),v in row.items():
                assert k>=2
                if k==2:
                    assert not (l if i==2 else r)
                    vals[(2,q,t,r if i==2 else l,0,c)]=v
        assert vals==ref
    # Check the handwritten formula for A+B L, with component 0=R(0),
    # 1=q^2 P(0)/2, 2=q^2 kappa.
    expected={}
    for c,terms in enumerate((
        [(0,1,0,1),(0,1,1,-1),(0,2,0,-2),(0,2,1,2),(1,0,0,1),
         (1,0,1,-1),(1,1,0,-2),(1,1,1,1),(1,2,0,1)],
        [(0,1,0,1),(0,2,0,-2)],[(0,1,0,-1),(0,2,0,1)])):
        for q,t,l,v in terms:expected[(2,q,t,l,0,c)]=v
    assert ref==expected
    # Before integration, the degree-three part of p_l D_l - p_r D_r
    # is (3-2L) A + D - (W-L) Dprime, at every individual t.
    from polynomials import q,t
    s=1-t
    N=t*s
    basic=5*t-14*t*t+6*t*t*t
    A=[t-2*t*t+q*s*s,t-2*t*t,-N]
    D=[-q*(N+q*s*s),q*(3*s*s-N-2*t*t),t-q*(2*s*s-N)]
    Dprime=[basic+q*(2*s-3*t*t)+3*q*q*s,basic,t*t]
    for c in range(3):
        h=(3-2*L)*A[c]+D[c]-(W-L)*Dprime[c]
        actual=collections.defaultdict(int)
        for index,sign in [(1,1),(2,-1)]:
            for (k,x,y,l,r),v in p[index][c].items():
                if k==3:
                    actual[(l,r,0,x,y)]+=sign*v
        assert {key:v for key,v in actual.items() if v} == {P.split(key):v for key,v in h.v.items()}
    print('// Generated from polynomials.py and majorants.py. Do not edit by hand.')
    print('constexpr int order=%d;'%d)
    print('struct Term {int degree, q, t, left, right, factor, value;};')
    for i,side in enumerate(p):
        a=collections.defaultdict(int)
        for comp,x in enumerate(side):
            for k,v in x.items():
                n,q,t,l,r=k
                if n<=2:continue
                assert 0<=min(q,t,l,r) and max(q,t)<=d+2 and l+r<=n
                a[(n,q,t,l,r,comp)]+=v
                a[(n,q,-1,l,r,comp)]+=v
        print('constexpr Term terms%d[]={'%i)
        for k,v in sorted(a.items()):
            if v:
                assert abs(v)<2**30
                print('{'+','.join(map(str,k+(v,)))+'},')
        print('};')
    a=collections.defaultdict(int)
    for index,sign in [(1,1),(2,-1)]:
        for c,row in enumerate(p[index]):
            for (n,q,t,l,r),v in row.items():
                if n<=3:continue
                for j in range(r+1):
                    for tt in [-1,t]:
                        a[(n,q,tt,l+r-j,j,c)]+=v*sign*comb(r,j)
    for seg in range(2):
        print('constexpr Term diff%d[]={'%seg)
        for (n,q,t,l,r,c),v in sorted(a.items()):
            if v and ((r==0)==(seg==0)):
                assert abs(v)<2**30
                print('{'+','.join(map(str,[n,q,t,l,r-seg,c,v]))+'},')
        print('};')
    print('constexpr double tails[3][3]={')
    assert S.e0==F(1,32)
    for v in major(2,d)+major(3,d):
        vals=[-((-x.numerator)//x.denominator) for x in v]
        assert max(vals)<2**53
        print('{'+','.join(map(str,vals))+'},')
    print('};')
if __name__=='__main__':emit(int(sys.argv[1]) if len(sys.argv)>1 else 8)
