"""Check the logs' support range, bounds and rounded constants."""
from fractions import Fraction as F
from pathlib import Path
import re,sys,subprocess
def check(folder):
    d=Path(folder)
    x=(d/'law_finite.txt').read_text().splitlines()
    assert x[-1]=='PASS finite laws m=1..2500'
    assert [int(s.split()[1]) for s in x if s.startswith('through ')]==list(range(250,2501,250))
    tests=[('C',2500),('seller-min',2500),('alpha',2500),('alpha-step',2499),
           ('buyer-up',3126250),('buyer-down',3126250),('seller-all',3126250)]
    for (name,count),line in zip(tests,x[-8:-1]):
        match=re.fullmatch(r'bound (\S+) cases=(\d+) min=(\S+) at m=(\d+) i=(\d+)',line)
        assert match and match[1]==name and int(match[2])==count and F(match[3])>F('0.0001')
        assert 1<=int(match[4])<=2500 and 0<=int(match[5])<=int(match[4])
    t=(d/'law_tail.txt').read_text().splitlines()
    assert t[1]=='PASS four endpoint equations: strict interior fixed-point enclosure'
    assert t[-1]=='PASS uniform laws m>=2500 and both W1 limits'
    assert t[-8]=='PASS mean changes agree with integrated signed CDFs'
    nums=re.findall(r'\[([^,\]]+),([^\]]+)\]',t[-9])
    assert len(nums)==2 and F(nums[0][0])>F('.8') and F(nums[1][0])>F('.09')
    out={}
    for line,label in zip(t[-7:-1],['cost gap','value gap','mass cost0','mass value1','W1 seller','W1 buyer']):
        m=re.fullmatch(r'(.*) \[([^,]+),(.+)\]',line)
        assert m and m[1]==label
        a,b=F(m[2]),F(m[3])
        assert 0<a<=b<1 and b-a<F('1e-26')
        out[label]=(a,b)
    path=Path(__file__).resolve().parent
    text=(path/'PROOF.md').read_text()
    rows=re.findall(r'\| (\.\d{20}) \| (\.\d{20}) \|',text)
    assert len(rows)==4
    for (a,b),(l,r) in zip(list(out.values())[2:],rows):assert F(l)<=a<=b<=F(r)
    for n,label in (('bounds','law_bounds'),('tree_test','law_tree')):
        args=[sys.executable,'-B',path/(n+'.py')]
        if n=='bounds':
            args.append(d/'curves.txt')
            log=d
        else:log=path.parent/'logs'
        assert subprocess.check_output(args,text=True)==(log/(label+'.txt')).read_text()
    print('PASS laws finite m=1..2500, 3126250 cells, atom differences and m>=2500, both W1 constants')
    return out
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    v=[check(folder) for folder in (sys.argv[1:] or ['logs'])]
    for key in v[0]:
        assert max(x[key][0] for x in v)<=min(x[key][1] for x in v)
    if len(v)>1:print('PASS common rational enclosures for',len(v[0]),'transport constants')
