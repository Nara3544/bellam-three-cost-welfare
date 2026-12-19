"""Integer S54 replay at cap 203/50 using shortened initial records."""
import gzip,json
from pathlib import Path
from fractions import Fraction as F
from math import factorial
if not __debug__:raise RuntimeError('assertions required')
root=Path(__file__).resolve().parents[3]/'continuous'/'global'
Q=10**12
assert sum(F(17,10)**i/factorial(i) for i in range(6))>1+F(203,50)
s=(root/'verify_S.py').read_text()
for a,b in [('g, loss = 501, 124','g, loss = 203, 50'),('18*g**3 <= 1200*loss**3','2*27**2*g**3 < 100*1200*loss**3')]:
    assert s.count(a)==1
    s=s.replace(a,b)
env={'__name__':'replay'}
exec(s,env)
d=json.loads(gzip.decompress((root/'S_data.json.gz').read_bytes()))
d.insert(1,[544*Q//10,d[0][1],[[Q+(v-Q)*(544*Q//10-Q)//(d[0][0]-Q),x,p,w] for v,x,p,w in d[0][2]]])
out=[]
L=54*Q
for i,(U,m,r) in enumerate(d):
    n=8 if 2<=i<=5 else 1
    for step in range(1,n+1):
        u=L+(U-L)*step//n
        rows=[]
        t=Q
        for v,x,p,w in r:
            hi=u-t
            lo=0
            while hi>lo:
                j=(hi+lo+1)//2
                try:env['checkroot'](u,t,j)
                except AssertionError:hi=j-1
                else:lo=j
            rows.append([min(u,v),x,lo,w if v<=u else 0])
            if v>=u:break
            t=v
        out.append([u,m,rows])
    L=U
env['verify'](out)
