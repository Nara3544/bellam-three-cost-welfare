"""Integer S54 replay at cap 408/100 using rescaled records."""
import gzip,json
from pathlib import Path
from fractions import Fraction as F
from math import factorial
if not __debug__:raise RuntimeError('assertions required')
root=Path(__file__).resolve().parents[3]/'continuous'/'global'
Q=10**12
assert sum(F(17,10)**i/factorial(i) for i in range(6))>1+F(408,100)
s=(root/'verify_S.py').read_text()
for a,b in [('g, loss = 501, 124','g, loss = 408, 100'),('18*g**3 <= 1200*loss**3','2*27**2*g**3 < 100*1200*loss**3')]:
    assert s.count(a)==1
    s=s.replace(a,b)
env={'__name__':'replay'}
exec(s,env)
d=json.loads(gzip.decompress((root/'S_data.json.gz').read_bytes()))
def trial(u,U,m,r):
    t=Q
    rows=[]
    W=0
    expanded=[]
    last=Q
    for v,x,p,w in r:
        expanded.append(((last+v)//2,x,0,0))
        expanded.append((v,x,p,w))
        last=v
    for v,x,p,w in expanded:
        v=Q+(v-Q)*(u-Q)//(U-Q)
        w=min(w,(v-Q)*Q//v-W)
        W+=w
        lo,hi=0,u-t
        while lo<hi:
            j=(lo+hi+1)//2
            try:env['checkroot'](u,t,j)
            except AssertionError:hi=j-1
            else:lo=j
        j=lo
        rows.append([v,x,j,w])
        t=v
    return [u,m,rows]
out=[]
def cover(L,u,i,depth=0):
    for j in [i,i-1,i+1]:
        if j<0 or j>=len(d):continue
        rec=trial(u,*d[j])
        try:env['check'](L,rec)
        except AssertionError:continue
        out.append(rec)
        return
    assert depth<9,(L,u)
    mid=(L+u)//2
    cover(L,mid,i,depth+1)
    cover(mid,u,i,depth+1)
L=54*Q
for i,(U,m,r) in enumerate(d):
    cover(L,U,i)
    L=U
env['verify'](out)
