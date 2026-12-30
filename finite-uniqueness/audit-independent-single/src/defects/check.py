"""Check the saved coverage summaries. No reliance on exact decimal last digits."""
from fractions import Fraction as F
from pathlib import Path
import re,sys

def inspect(d):
    lines=(d/'defects_finite.txt').read_text().splitlines()
    assert lines[-1]=='PASS direct unnormalized T m=7..191'
    series=[]
    for s in lines[:-1]:
        t=re.fullmatch(r'PASS m=(\d+) D=(\d+) theta=([.0-9e+-]+) bins=(\d+) ops=(\d+) delta=2 order=(\d+) pivot=([.0-9e+-]+)',s)
        assert t,s
        n,k,bins,ops,order=map(int,(t[1],t[2],t[4],t[5],t[6]))
        theta,piv=map(F,(t[3],t[7]))
        assert 3<=k<=64 and 0<theta<F(1,4) and piv>F(3,2)
        assert (theta+F(1,10**8))**k<=F(1,2**64) # printed theta only
        assert bins==(128 if n<13 else 32 if n<30 else 12) and ops>0
        assert order==(5 if n<=8 else 4 if n<=13 else 0)
        series.append((n,k,piv))
    assert [a[0] for a in series]==list(range(7,192))
    print('PASS finite m=7..191 cases',len(series),'degrees',min(s[1] for s in series),max(s[1] for s in series),'pivots > 3/2')
    z=(d/'defects_uniform.txt').read_text().splitlines()
    assert z[0].startswith('m>=192 boxes ') and z[2].startswith('shrunk m>=192 parts=32 ')
    t=re.fullmatch(r'PASS direct unnormalized T m>=192 D=10 delta=2 tested=(\d+) leaves=(\d+) depth=(\d+) relative=([.0-9e+-]+) pivot=([.0-9e+-]+)',z[-1])
    assert t
    tested,count,depth=map(int,t.group(1,2,3))
    assert tested==count==2**depth==64 and len(z)==count+6
    assert F(t[4])>F(9,100) and F(t[5])>F(17,1000)
    for line in z[5:-1]:
        assert line.startswith('r[') and 'div=512 pieces=5' in line
        assert F(line.split('relative=')[1].split()[0])>F(9,100) and F(line.split('pivot=')[1])>F(17,1000)
    print('PASS uniform m>=192 boxes',count,'degrees 10 determinants relative > .09 final Schur > .017')
    print('PASS alternate positive Hessian for T m>=7 with delta=2')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    inspect(Path(sys.argv[1] if len(sys.argv)>1 else 'logs'))
