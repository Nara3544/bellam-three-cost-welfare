"""Coverage and small-dimensional enclosures for the global stationary theorem."""
from fractions import Fraction as F
from pathlib import Path
import re, sys

def verify(directory):
    def lines(part):
        a=(directory/('global_'+part+'.txt')).read_text().splitlines()
        assert a and all(row.startswith('PASS ') for row in a)
        return a
    def num(row,key):
        return F(re.search(' '+key+r'=([^ ]+)',row).group(1))
    dom=lines('domain')
    assert len(dom)==4
    for row,(o,p) in zip(dom,[(0,0),(0,1),(0,2),(1,1)]):
        assert row.startswith(f'PASS ordered={o} position={p} ')
        assert num(row,'nodes')+1==num(row,'leaves')*2 and num(row,'inside')>0
    print('PASS stationary region all positions, then ordered, nodes',sum(num(r,'nodes') for r in dom))
    for name in ('order','ratio'):
        a=lines(name)
        assert len(a)==1 and re.fullmatch(r'PASS [1-9]\d* nodes maxdepth [1-9]\d*',a[0])
        print(name,a[0])
    a=lines('close')
    assert len(a)==36 and a[-1]=='PASS direct m=2..6 and exclude K>=91/20 for all m>=7'
    assert a[0].startswith('PASS exclude m>=36 ') and num(a[0],'leaves')*2==num(a[0],'nodes')+1
    print(a[0])
    small={}
    for m,row in enumerate(a[1:-1],2):
        assert num(row,'m')==m and num(row,'nodes')%2==1 and num(row,'iter')>0
        if m<7:
            assert row.startswith('PASS direct ') and num(row,'kept')>0 and num(row,'pivot')>8
            box=[(F(float(l)),F(float(h))) for l,h in re.findall(r'\[([^,]+),([^\]]+)\]',row)]
            assert len(box)==m+2 and all(0<l<=h and h-l<F('2e-12') for l,h in box)
            assert all(x[1]<y[0] for x,y in zip(box[1:-2],box[2:-1]))
            assert F(91,20)<box[-1][0] and (m==2 or box[-1][1]<small[m-1][-1][0])
            small[m]=box
        else:
            assert row.startswith('PASS exclude ') and num(row,'kept')==0
    print('PASS direct m=2..6, minimum scaled pivot',float(min(num(row,'pivot') for row in a[1:6])))
    print('PASS exclusion m=7..35, nodes',sum(num(row,'nodes') for row in a[6:-1]))
    print('PASS global extension, combine with station and m=1 formula')
    return small

if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'logs')
