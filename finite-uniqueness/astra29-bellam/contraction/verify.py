"""Check coverage summaries and the endpoint computations. No new box search."""
import sys,subprocess,re
from fractions import Fraction as F
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parent

def check(log):
    def run(name,*args):
        out=subprocess.check_output([sys.executable,'-B',here/(name+'.py'),*args],
                                    cwd=root,text=True)
        assert out==(log/('contraction_'+name+'.txt')).read_text()
        assert out.splitlines()[-1].startswith('PASS')
    for name in ('check','limit'):run(name,log)
    if log==root/'logs':
        for name in ('odds','identity'):run(name)
    data=(log/'contraction_spectrum.txt').read_text().splitlines()
    summary=re.fullmatch(r'PASS strict decrease of rho and increase of m\*rho m=7\.\.2499 lower=([0-9.e+-]+),([0-9.e+-]+)',data[-1])
    assert summary and F(summary[1])>F('.1731') and F(summary[2])>F('4.79')
    nums=[*range(7,18),*range(100,2500,100),2499]
    assert data[12].startswith('m>=192 boxes ') and data[13].startswith(' A-1 r=[')
    assert data[14].startswith('c[')
    data=data[:12]+data[15:]
    assert len(data)==len(nums)+1
    last=F(1)
    for m,row in zip(nums,data):
        assert row.startswith('PASS m='+str(m)+' ')
        ranges=re.findall(r'(rho|drop|rise)\[([0-9.e+-]+),([0-9.e+-]+)\]',row)
        assert [k for k,x,y in ranges]==['rho','drop','rise']
        vals=[(F(x),F(y)) for k,x,y in ranges]
        assert all(0<x<=y for x,y in vals)
        assert vals[0][1]<last and vals[1][0]>F('.1731') and vals[2][0]>F('4.79')
        last=vals[0][0]
    print('PASS all-order contraction, limit and adjacent summaries',log.name)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    for p in sys.argv[1:] or [root/'logs']:check(Path(p).resolve())
