"""Check counts, ordering and completion. Rerun interlace.cpp for the proof."""
from pathlib import Path
import re,sys
from fractions import Fraction as Q

def verify(path):
    rows=iter(Path(path).read_text().splitlines())
    for m in list(range(100,2500,100))+[2499]:
        if m==200:
            assert next(rows).startswith('m>=192 boxes ')
            assert next(rows).startswith(' A-1 ')
            assert next(rows).startswith('c[')
        assert next(rows)=='PASS m='+str(m)
    names='q_left q_right price_left price_right F_left F_right a mass gap a_top gap_top'.split()
    n=2499-7+1
    s=(7+2499)*n//2
    counts=[s+n]*5+[s]*4+[n]*2
    minimum=1
    for name,v in zip(names,counts):
        a,b,cn,z=next(rows).split()
        assert a=='PASS' and b==name and cn=='cases='+str(v) and z.startswith('scaled=')
        m=Q(z[7:]);assert m>Q('.01')
        minimum=min(minimum,m)
    assert next(rows)=='PASS strict interlacing and decrease m=7..2499'
    assert next(rows,None) is None
    print('PASS finite interlacing m=7..2499 cases',sum(counts),'smallest displayed scaled margin',float(minimum))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    verify(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parent/'logs'/'interlace.txt')
