from pathlib import Path
import re,sys
from fractions import Fraction as F
base=Path(__file__).resolve().parent.parent

def reader(path):
    rows={}
    for line in path.read_text().splitlines():
        if line.startswith('m '):
            m=int(line.split()[1])
            assert m not in rows
            rows[m]={x:(F(l),F(h)) for x,l,h in re.findall(r'(T|That|ratio)\[([^,]+),([^\]]+)\]',line)}
            assert set(rows[m])=={'T','That','ratio'}
        if line.startswith('tree '):
            m=int(line.split()[1])
            assert rows[m] and int(line.split()[3])==2**m
            l,h=re.search(r'ratio\[([^,]+),([^\]]+)\]',line).groups()
            a,b=rows[m]['ratio']
            rows[m]['ratio']=max(a,F(l)),min(b,F(h))
    assert line.startswith('PASS seven finite')
    return rows
def run(dirs):
    if not __debug__:raise RuntimeError('requires assertions')
    rows=reader(base/'logs/example_integer.txt')
    targets={9:26000,12:32480,13:34280,15:33336,30:50980,614:80001,20000:80200}
    assert list(rows)==list(targets)
    for d in dirs:
        x=reader(Path(d)/'example.txt')
        assert list(x)==list(targets)
        for m,P in targets.items():
            for key,(a,b) in x[m].items():
                c,e=rows[m][key]
                assert max(a,c)<=min(b,e) and min(a,c)>0
                if key=='ratio':assert min(a,c)>F(P,10**6)
    print('PASS finite residual bounds for seven thresholds, integer intersections with',len(dirs),'C++ runs')
if __name__=='__main__':run(sys.argv[1:] or [base/'logs'])
