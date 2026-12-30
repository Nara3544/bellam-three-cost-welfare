"""Exact best-reserve welfare for the rational pairs, using the price sweep.
Only standard Python, seller.csv and buyer_n.csv are needed for this check."""
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
import csv,sys

def read(file,keys):
    with file.open() as inp:
        return [tuple(F(x[k]) for k in keys) for x in csv.DictReader(inp)]

def check(where,n):
    c=read(where/'seller.csv',('cost','probability'))
    v=read(where/('buyer_'+str(n)+'.csv'),('value','concrete_probability'))
    assert len(v)==n and len(c)==13 and c[0][0]==0
    for t in c,v:
        assert min(t)[0]>=0 and min(p for x,p in t)>0 and sum(p for x,p in t)==1
        assert all(a[0]<b[0] for a,b in zip(t,t[1:]))
    top=v[-1][0]
    for j in range(1,len(c)):
        left=sum(y for x,y in c[:j])
        assert left*(top-c[j-1][0])>(left+c[j][1])*(top-c[j][0])
    # At a tie with an alternative price take the higher welfare. At a tie
    # with opting out take trade. No price cutoff coincides with a value,
    # hence a whole open reserve interval realizes the optimum for every rule.
    start=F(0);ends=defaultdict(F);enters=defaultdict(F)
    D=sum(x*p for x,p in c)
    numedges=0
    for x,p in v:
        prev=F(0)
        for j,(y,w) in enumerate(c):
            if y<x:
                gain=p*w*(x-y)
                D+=gain;enters[x]+=gain
                if j:
                    z=y-w*(x-y)/prev
                    assert c[j-1][0]<z<y
                    ends[z]+=gain;start+=gain;numedges+=1
            prev+=w
    assert not ends.keys() & enters.keys()
    loss=best=start
    for z in sorted(ends.keys() | enters.keys()):
        loss-=ends.get(z,0)
        best=min(best,loss)
        loss+=enters.get(z,0)
    assert loss==sum(enters.values()) and 0<=best<D
    return 1-best/D,numedges,len(ends)
def show(x):
    h=10**51
    a=x.numerator*h//x.denominator
    b=-((-x.numerator*h)//x.denominator)
    def fmt(z):return str(z//h)+'.'+str(z%h).zfill(51)
    return '['+fmt(a)+','+fmt(b)+']'
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    where=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'pair13'/'reduced'
    for n in (list(map(int,sys.argv[2:])) or [1,13,64,256,2049]):
        ratio,edges,points=check(where,n)
        print('PASS rational grid',n,'edges',edges,'cutoffs',points,'best welfare',show(ratio))
