"""Check the saved concrete pairs and the bounds with exact fractions."""
from standalone import check,read
from pathlib import Path
from fractions import Fraction as F
import sys,csv
base=Path(__file__).resolve().parent.parent/'pair13'
def validate(path):
    def rows(p):
        with p.open() as fp:return list(csv.DictReader(fp))
    gamma=rows(base/'coordinates.csv')[-1];assert gamma['coordinate']=='gamma'
    g=F(gamma['lower'])
    table=rows(path/'bounds.csv')
    assert len(table)==2049
    maxerr=F(0)
    for n,y in enumerate(table,1):
        assert int(y['n'])==n
        a,b,w,z=map(F,[y['grid_min_lower'],y['grid_min_upper'],y['concrete_upper'],y['excess_upper']])
        assert g<=a<=b<=1 and a<=w<=1 and w-g==z
        assert max(b,w)-a<=F(21,10**48)
        maxerr=max(maxerr,max(b,w)-a)
    assert F(table[-1]['excess_upper'])<F('3.74e-45')
    for n in (1,13,64,256,2049):
        x=rows(path/('buyer_'+str(n)+'.csv'))
        assert len(x)==n
        assert sum(F(y['probability_lower']) for y in x)<=1<=sum(F(y['probability_upper']) for y in x)
        assert all(F(y['probability_lower'])>0 and F(y['probability_lower'])<=F(y['probability_upper']) for y in x)
        assert sum(F(y['concrete_probability']) for y in x)==1
        current,edges,cuts=check(path,n)
        assert F(table[n-1]['grid_min_lower'])<=current<=F(table[n-1]['concrete_upper'])
        print('PASS rational price sweep, n',n,'active edges',edges,'cutoffs',cuts)
    print('PASS 2049 grids, rational rows, full precision gap < 3.74e-45')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    validate(Path(sys.argv[1]) if len(sys.argv)>1 else base/'reduced')
