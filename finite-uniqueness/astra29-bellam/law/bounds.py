"""Exact rational checks of the coefficient bounds used for all m >= 2500."""
from fractions import Fraction as F
from pathlib import Path
import sys
def run(path):
    with Path(path).open() as fp:
        dims=list(map(int,next(fp).split()))
        assert dims in ([11,7,13,96,48,8,13],[11,7,14,128,54,8,13])
        d={}
        for row in fp:
            key,*a=row.split()
            if key=='band1':break
            x=list(zip(map(F,a[::2]),map(F,a[1::2])))
            assert all(lo<=hi for lo,hi in x) and key not in d
            d[key]=x
    h=F(1,2500)
    for k,v in [('H0','.31'),('r','.2'),('Q','.56'),('C','.65'),('mass','.08'),('L0','2.5'),('b','.37')]:
        assert len(d[k])==12
        assert sum(max(abs(a),abs(b))*h**i for i,(a,b) in enumerate(d[k][2:]))<F(v)
    def inside(k,i,l,u):
        a,b=d[k][i]
        assert F(l)<a<=b<F(u),(k,i)
    inside('r',0,'.0678725052129','.0678725052131')
    inside('Q',0,'.6403607402130','.6403607402132')
    inside('C',0,'1.89','1.90')
    inside('C',1,'-.346','-.345')
    inside('r',1,'.144','.146')
    inside('Q',1,'-.345','-.343')
    inside('mass',0,'3.65','3.66')
    inside('mass',1,'-2.12','-2.11')
    inside('b',1,'-.35','-.18')
    assert F('.005')**14*2**13/F('.995')<F('1e-28')
    assert F('2.6e-12')**2*2501<F('1.31e-10')**2
    assert 230*F('1.31e-10')<F('.2')*h*h
    print('PASS seven remainders, endpoint coefficients, adjoint precision')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    run(sys.argv[1] if len(sys.argv)>1 else 'logs/curves.txt')
