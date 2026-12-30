"""Check coverage of the optional cost-spacing certificate."""
from pathlib import Path
import re
if not __debug__: raise RuntimeError("requires assertions")
log=Path(__file__).resolve().parent/'logs'
def read(name):
    t=(log/(name+'.txt')).read_text().splitlines()
    assert t and not any('FAIL' in x or 'ABORT' in x for x in t)
    return t
def span(row,name):
    return tuple(map(float,re.search(" "+name+r"=\[([^,]+),([^]]+)\]",row).groups()))
g=read('bend_uniform')
assert g[-1]=='PASS uniform gaps m>=192' and g[-10]=='grid=510 groups=4 slabs=5*6'
bins=g[-9:-1:2]
got=g[-8:-1:2]
pos=0
for i,(row,val) in enumerate(zip(bins,got)):
    assert row.startswith(f'i={i} ') and val.startswith('boxes=30 triples=')
    low,h=span(row,'rho')
    assert low<=pos<h
    pos=h
assert pos>=1/192
f=read('bend_finite')
assert len(f)==186 and f[-1]=='PASS finite gaps m=7..191 count=185'
for m,s in enumerate(f[:-1],7):
    assert s.startswith(f'PASS m={m} leaves=')
for label in ('bend','first','last'):
    v=[span(t,label) for t in f[:-1]+got]
    a,b=min(vv[0] for vv in v),max(vv[1] for vv in v)
    print(label,a,b)
    if label=='bend':assert -100<a<b<-.02
    if label=='first':assert a>4
    if label=='last':assert b<.6
for name in ('bend_test','flow_test'):
    v=read(name)[-1]
    assert v.startswith('PASS')
    print(v)
print('PASS cost gaps for all m>=7')
