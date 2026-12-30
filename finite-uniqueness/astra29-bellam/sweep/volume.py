"""Check the union of the accepted curvature boxes independently of the C++ tree.
The intersection of a box with the stated four-parameter polytope has an
exactly computable rational volume. Each table below uses the units in PROOF.md.
"""
from pathlib import Path
from fractions import Fraction as F
from math import nextafter,inf,isfinite
from itertools import combinations
import re,sys
if not __debug__:raise RuntimeError("assertions required")
# Rows are r, A, K. Each contains unshifted lower/upper bounds,
# shifted lower/upper bounds and the slope added to the shifted interval.
data={
 'small': ((F(0),F(1,20)),[(66,84,59,77,150),(534,575,556,588,-470),(4030,4275,3984,4106,3600)]),
 'large': ((F(1,20),F(1,7)),[(73,94,65,72,150),(503,556,567,582,-470),(4180,4550,4007,4060,3600)])}
def binary(x):
    # Reading a 17-significant-digit, round-tripping positive double. Check
    # nearest value by rational comparison against both adjacent binary64s.
    d=float(x)
    assert isfinite(d) and d>=0 and format(d,'.17g')==x
    gap=abs(F(d)-F(x))
    for e in (nextafter(d,-inf),nextafter(d,inf)):
        assert abs(F(e)-F(x))>gap
    return F(d)
def parse(row):
    z=re.findall(r'([rAKp])\[([^,]+),([^\]]+)\]',row)
    assert [v[0] for v in z]==list('rAKp')
    a=tuple((binary(l),binary(h)) for _,l,h in z)
    assert all(l<h for l,h in a)
    assert F(row.split('det=')[1].split()[0])>0 and F(row.split('score=')[1].split()[0])>0
    return a
def volume(z,scope):
    (p0,p1),lines=scope
    if z is not None:p0=max(p0,z[3][0]);p1=min(p1,z[3][1])
    if p0>=p1:return F()
    limits=[]
    cuts={p0,p1}
    for i,line in enumerate(lines):
        a,b,c,d,s=(F(v,1000) for v in line)
        if z is not None:a=max(a,z[i][0]);b=min(b,z[i][1])
        if a>=b:return F()
        limits.append((a,b,c,d,s))
        for u in (a,b):
            for v in (c,d):
                at=(u-v)/s
                if p0<at<p1:cuts.add(at)
    def density(p):
        t=F(1)
        for a,b,c,d,s in limits:
            width=min(b,d+s*p)-max(a,c+s*p)
            if width<=0:return F()
            t*=width
        return t
    # Three affine factors between successive cuts. Simpson is an identity.
    grid=sorted(cuts)
    return sum((b-a)*(density(a)+4*density((a+b)/2)+density(b))/6
               for a,b in zip(grid,grid[1:]))
def check(root,label):
    lines=(root/('sweep_'+label+'_curve.txt')).read_text().splitlines()
    assert lines[-1]=='PASS '+label+'_curve margin=1'
    assert lines[-2].startswith('PASS ') and int(re.search(r'leaves=(\d+)',lines[-2])[1])==len(lines)-2
    boxes=[parse(r) for r in lines[:-2]]
    # Cache exact ranks to keep the pairwise disjointness test integer-only.
    order={v:i for i,v in enumerate(sorted({e for z in boxes for pair in z for e in pair}))}
    ranks=[tuple((order[a],order[b]) for a,b in z) for z in boxes]
    for z,w in combinations(ranks,2):
        assert any(b<=c or d<=a for (a,b),(c,d) in zip(z,w)),(z,w)
    outer=volume(None,data[label])
    sub=[volume(z,data[label]) for z in boxes]
    assert outer>0 and outer==sum(sub)
    assert all(x>=0 for x in sub)
    print('PASS',label,'disjoint interiors',len(boxes),'positive volume leaves',sum(x>0 for x in sub),
          'exact union covers full polytope, volume',outer)
if __name__=='__main__':
    root=Path(sys.argv[1] if len(sys.argv)>1 else 'logs')
    for label in data:check(root,label)
