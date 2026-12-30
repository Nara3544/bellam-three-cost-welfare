"""Probe the affine remainders near different faces of noncentral boxes.
Also test the joint remainder of several linear combinations of (35).
"""
from fractions import Fraction as F
from identity import check
import random, subprocess, sys

def run():
    if not __debug__:raise RuntimeError("assertions required")
    rng=random.Random(126017)
    lines=[];expected=[]
    total=0
    sizes=list(range(1,7))*6+[7,7,8,9]
    for m in sizes:
        if m<7:
            a=sorted(F(rng.randint(9,95),1024) for _ in range(m))
            r=F(rng.randint(90,170),1024)
        else:
            a=sorted(F(rng.randint(180,240),512*m) for _ in range(m))
            a=[F(round(x*4096),4096) for x in a]
            r=F(3,32)
        k=F(rng.randint(265,296),64)
        rho=F(rng.randint(-12,12),16)
        w=[F(rng.randint(-16,16),16) for _ in range(m)]
        v=check(a,r,k,rho,w)
        rem=v[-(m+4):]
        v.extend([sum(rem),sum((-1)**i*u for i,u in enumerate(rem)),
                  sum((((7*i+3)%13)-6)*u for i,u in enumerate(rem))])
        for radius in [2**-25,2**-17,2**-13,2**-11]:
            rows=[r,k,rho,radius,*a,*w]
            assert all(F(float(t))==t for t in rows)
            lines.append(str(m)+' '+' '.join(str(float(t)) for t in rows))
            expected.append(v)
    res=subprocess.run(['.build/test_enclosures','off-center'],input='\n'.join(lines)+'\n',
                       capture_output=True,text=True)
    if res.returncode:raise ArithmeticError(res.stderr)
    out=res.stdout.splitlines()
    assert len(out)==len(expected)
    for i,(s,vals) in enumerate(zip(out,expected)):
        assert s!='skip',lines[i]
        y=[F(float.fromhex(t)) for t in s.split()]
        assert len(y)==2*len(vals)
        for j,(l,h,t) in enumerate(zip(y[::2],y[1::2],vals)):
            lo,hi=t if isinstance(t,tuple) else (t,t)
            assert l<=lo<=hi<=h,(i,j,tuple(map(float,(l,lo,hi,h))),lines[i])
            total+=1
    print(f'PASS skewed boxes, m=1..9, {len(sizes)} exact cases, {len(out)} boxes, {total} intervals, {3*len(out)} weighted residuals')
if __name__=='__main__':run()
