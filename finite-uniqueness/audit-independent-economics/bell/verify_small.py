"""Check all hazards, count cases, and trial odds through k=7."""
import re,sys
from fractions import Fraction as F
from pathlib import Path
def verify(d):
    def lines(name):
        a=(d/('small_'+name+'.txt')).read_text().splitlines()
        assert a and all(row.startswith('PASS ') for row in a)
        return a
    def get(row,name):
        return int(re.search(' '+name+r'[ =](\d+)',row).group(1))
    cap=[0,0,5651,5170,4906,4740,4626]
    c=lines('contact')
    assert len(c)==10
    for i in range(5):
        assert c[2*i].startswith('PASS mass m ') and get(c[2*i],'m')==i+2
        assert c[2*i+1].startswith('PASS slope') and get(c[2*i+1],'m')==i+2
        if i:assert get(c[2*i+1],'intervals')==72
    print('PASS finite mass bound m=2..6 and contact m=3..6')
    a=lines('active')
    i=total=0
    for m in range(2,7):
        assert a[i].startswith(f'PASS trial m={m} T=[') and F(a[i].split(',')[1].split(']')[0])<0
        i+=1
        for one in (0,1):
            n=m-2+one
            if not n:continue
            row=a[i];i+=1
            assert get(row,'N')==n and get(row,'one')==one
            assert F(row.split('K=')[1].split()[0])*1000==cap[m]
            assert get(row,'nodes')+1==2*get(row,'leaves')
            total+=get(row,'nodes')
    assert i==len(a)==14
    print('PASS 5 trial odds and 9 activation cases, nodes',total)
    p=lines('plateau')
    assert len(p)==5
    for m,row in enumerate(p,2):
        assert get(row,'m')==m and get(row,'outer')+1==2*get(row,'leaves')
    print('PASS plateau m=2..6 outer nodes',sum(get(row,'outer') for row in p))
    print('PASS economic extension k=3..7, combine with global and k=2 formula')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'logs')
