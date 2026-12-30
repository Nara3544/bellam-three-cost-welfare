"""Exact independent comparison against the original tree and local formulae."""
import subprocess,sys,random
from fractions import Fraction as F
from identity import check
def run(n=30,exe='.build/test_enclosures'):
 if not __debug__: raise RuntimeError("run Python without -O")
 rng=random.Random(4271)
 rows=[];vals=[]
 for t in range(n):
  m=1+t%6
  a=sorted(F(rng.randrange(4,31),256) for _ in range(m))
  r=F(rng.randint(20,37),256);k=F(rng.randint(255,294),64)
  if sum(a)>.54:a=[x*F(3,4) for x in a]
  w=[F(rng.randint(-16,16),16) for _ in range(m)]
  rho=F(rng.randint(-12,12),16)
  v=check(a,r,k,rho,w)
  for eps in [0,2**-15,2**-11]:
    rows.append(str(m)+' '+' '.join(str(float(x)) for x in [r,k,rho,eps,*a,*w]))
    vals.append(v)
 out=subprocess.run([exe],input='\n'.join(rows)+'\n',capture_output=True,text=True)
 if out.returncode:raise RuntimeError((out.returncode,out.stderr))
 ss=out.stdout.splitlines()
 assert len(ss)==len(rows)
 N=0;cnt=0
 for i,(line,vals0) in enumerate(zip(ss,vals)):
  if line=='skip':continue
  N+=1
  f=[F.from_float(float.fromhex(v)) for v in line.split()]
  assert len(f)==2*len(vals0)
  for j,(lo,hi,y) in enumerate(zip(f[::2],f[1::2],vals0)):
    yl,yh=y if isinstance(y,tuple) else (y,y)
    assert lo<=yl<=yh<=hi,(i,j,float(lo),float(yl),float(yh),float(hi),rows[i])
    cnt+=1
 assert N>=n*2
 print(f'PASS {n} exact comparisons of tree, transfer and second variation, {N} boxes, {cnt} interval comparisons')
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 30,sys.argv[2] if len(sys.argv)>2 else '.build/test_enclosures')
