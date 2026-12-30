"""Exact checks of the elementary-function inequalities and a pointwise cross-check."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial
import subprocess, random, sys
from identity import log_bounds

def req(b,t):
    if not b:raise AssertionError(t)

def constants():
    ln2=F.from_float(float.fromhex('0x1.62e42fefa39efp-1'))
    a,b=log_bounds(F(2),F(1),40)
    req(ln2-F(1,2**53)<a<=b<ln2+F(1,2**53),'ln2')
    req(F(4,3)*F(1,4)**15/factorial(15)<F(1,2**68),'exp at .25')
    req(2*F(1,5)**25/(25*(1-F(1,25)))<F(1,2**59),'log at .2')
    req(F(1.6)**24/(24*factorial(24))<F(1,2**56),'EiL')
    d=F(31,10**6)
    req(d**4/((1-d)*24)<F(1,2**63),'grid remainder')
    req(F(.36)**10/factorial(11)/(1-F(.36)/12)<F(1,2**38),'metric series')
    print('PASS rational bounds on ln2, exp, log, EiL, grid interpolation, and the metric series')

def exact(x):
    # Use a fixed common denominator for a fast independent summation.
    n=90
    a=F(1)
    e=F(1)
    ell=F(0)
    for j in range(1,n+1):
        a*=x/j
        e+=a
        ell+=(-a if j%2 else a)/j
    # exp(x) and EiL(x) have absolute truncation errors less than 1e-109.
    req(2*x**(n+1)/factorial(n+1)<F(1,10**109),'tail')
    j=0
    z=x
    while z<1:z*=2;j+=1
    if z>=2:z/=2;j-=1
    def logs(s):
        y=(s-1)/(s+1)
        return 2*sum(y**(2*l+1)/(2*l+1) for l in range(60))
    log=logs(z)-j*logs(F(2))
    # Round to within 1e-48 for the reference numbers. This is much smaller
    # than the external 1e-37 cushion used below.
    return tuple(F((w*10**48).__floor__(),10**48) for w in [log,e,ell])

def check(exe):
    rng=random.Random(237232)
    rows=[(.04,.625),(.003,.7),(.67,.67),(.06,.6601),(.25,.71875)]
    rows.extend((rng.randrange(320,4500)/10000,rng.randrange(4501,7499)/10000) for _ in range(90))
    data=''.join(f'{x.hex()} {y.hex()}\n' for x,y in rows)
    p=subprocess.run([exe],input=data,text=True,capture_output=True,check=True)
    lines=p.stdout.splitlines()
    req(len(lines)==len(rows),'arithmetic count')
    for (a,b),line in zip(rows,lines):
        x=F(a)
        y=F(b)
        l,e,w=exact(x)
        yl,ye,yw=exact(y)
        l2,e2,w2=exact(2*x)
        yl2,ye2,yw2=exact(2*y)
        h=e*(1/ye+(1+y)*(yl+yw-l-w))
        vc=e2/ye2+1+2*y-2*(1+x)*h+2*(1+y)*e2*(yl2+yw2-l2-w2)
        refs=[l,e,1/e,w,e,l+w,h,vc]
        f=[F.from_float(float.fromhex(v)) for v in line.split()]
        req(len(f)==2*len(refs),'arity')
        for j,(low,high,ref) in enumerate(zip(f[::2],f[1::2],refs)):
            eps=0 if (j==7 and x==y) else F(1,10**37)
            req(low<=ref-eps<=ref+eps<=high,(j,float(x),float(y),float(low),float(ref),float(high)))
    print('PASS',8*len(rows),'comparisons of scalar enclosures with high-precision reference values')
if __name__=='__main__':
    constants()
    check(sys.argv[1] if len(sys.argv)>1 else '.build/test_trans')
