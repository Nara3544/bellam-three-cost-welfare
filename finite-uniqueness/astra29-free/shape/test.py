"""Independent local check by differentiating (1) over rationals, without series."""
from fractions import Fraction as F
from pathlib import Path
import math, random, subprocess, sys
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'tests'))
from identity import Jet
def trial(n,num,rng):
    def pick(l,h,den):return F(rng.randint(l,h),den)
    q=pick(1,80,120)
    L=pick(0,100,100)
    W=pick(0,100,100) if n==3 else F(0)
    e=pick(1,40,1280)
    if num%7==0:q=F(2,3)
    if num%5==0:e=F(1,32)
    if num%11==0:L=F(1);W=F(1)
    if num%13==0:L=W=F(0)
    if num%17==0:e=F(1,2**30)
    R=pick(1,200,51)
    P=pick(0,30,109)
    j=F(0) if num%2 else pick(0,50,181)
    kappa=pick(1,50,10)
    CH=pick(1,100,10)
    # Non-root atoms, including support endpoints zero and one in stress tests.
    atoms=[(pick(0,31,31),pick(1,12,13)) for i in range(num%4)]
    if num%7==0:atoms.extend([(F(0),F(1,7)),(F(1),F(11,19))])
    mom=[sum((w*t**i for t,w in atoms),F(0)) for i in range(12)]
    H,M,V=mom[:3]
    atoms=[(F(1),F(1))]+atoms
    xs=[e/(1+e*L),e,e/(1-e*W)][:n]
    prod0=math.prod(1-q*u for u in xs)
    def integral(t):
        v=1-(1-t)*prod0
        return (1-t)*(kappa+P*v+j*v*v/2)
    weight=CH+prod0*sum(w*integral(t) for t,w in atoms)
    B=q*q*weight+R*(1-M+2*V-q*(H-M))
    def side(index):
        a=[Jet(q*x,q*((i==index)-(i==index+1))) for i,x in enumerate(xs)]
        def transfer(s,t):
            if not s:
                # Extra linear term exercises the invariant function q+t.
                return -R+F(5,4)*(q+t)-P*t*t/2-j*t*t*t/6
            b=a[s-1]
            v=b*(1-t)
            return transfer(s-1,t+v)+b*t*(kappa+transfer(s-1,v)/(q+sum(a[:s-1])+v))
        # = -(variable part of T). Differentiate first, then rescale.
        val=sum(w*transfer(n,t) for t,w in atoms)-CH*prod0/math.prod(1-u for u in a)
        p=(1-q*e)*(1+e*((L if not index else -W)-q))
        return p*val.d/(e*e)
    exact=[side(s) for s in range(n-1)]
    if n==3:
        exact.append((exact[0]-exact[1]-B*(L-W))/e)
    return str(n)+' '+' '.join(float(x).hex() for x in (q,e,L,W,R,P,j,kappa,weight,*mom)),exact
def go(count=100):
    if not __debug__:raise RuntimeError('assertions required')
    rng=random.Random(20261229)
    cases=[trial(n,i,rng) for i in range(count) for n in (2,3)]
    raw='\n'.join(s for s,_ in cases)+'\n'
    out=subprocess.run([str(ROOT/'.build'/'shape-terms')],input=raw,text=True,
                       capture_output=True,check=True).stdout.splitlines()
    assert len(out)==len(cases)
    total=0
    for i,((inp,values),s) in enumerate(zip(cases,out)):
        bounds=[F(float.fromhex(y)) for y in s.split()]
        assert len(bounds)==2*len(values)
        for j,v in enumerate(values):
            lo,hi=bounds[2*j:2*j+2]
            assert lo<=v<=hi, (i,j,inp,*map(float,(lo,v,hi)))
            total+=1
    print(f'PASS exact derivatives on {2*count} rational local transfers, {total} interval checks')
if __name__=='__main__':go()
