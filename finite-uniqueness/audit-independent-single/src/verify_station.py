"""Summary of the certificates for all staircase stationary points below 91/20."""
from pathlib import Path
from fractions import Fraction as F
import re,sys
def verify(d):
    def lines(name):
        a=(d/("station_"+name+".txt")).read_text().splitlines()
        assert a and not any(re.search(r'FAIL|ABORT|unresolved',s) for s in a)
        return a
    def num(row,label):
        return F(re.search(' '+label+r'=([^ ]+)',row).group(1))
    b=lines("domain")
    assert len(b)==2
    for j,row in enumerate(b):
        assert row.startswith(f"PASS K<=91/20 large={j} ")
        assert num(row,"nodes")+1==2*num(row,"leaves") and num(row,"continuous")>0
    print('PASS common region nodes',sum(num(row,'nodes') for row in b))
    t=lines('uniform')
    assert t[0]=='uniform n=192 div=192 pieces=4 margin=0.055 param=512'
    assert t[3].startswith('shrunk m>=192 parts=32 ') and num(t[3],'kept')>0
    assert t[-1].startswith('PASS m>=192 ') and F(t[-1].split()[-1])>F('0.025')
    assert sum("relative det" in x for x in t[:-1])==int(t[-1].split()[5])>0
    print(t[3]);print(t[-1])
    f=lines('finite')
    assert len(f)==186 and f[-1]=='PASS m=7..191 count=185'
    for i,row in enumerate(f[:-1],7):
        assert row.startswith(f'PASS m={i} k={i+1} ')
        assert num(row,'factor')>=1 and num(row,'err')<F('1e-7') and num(row,'leaves')>0
    print('PASS all 185 finite matrices, minimum factor',float(min(num(row,'factor') for row in f[:-1])),
          'maximum residual',float(max(num(row,'err') for row in f[:-1])))
    print('PASS stationary sublevel K<=91/20 k=8..192 and k>=193')
if __name__=='__main__':
    if not __debug__:raise RuntimeError("requires assertions")
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'logs')
