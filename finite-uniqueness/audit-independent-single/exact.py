import sys,random
from decimal import Decimal as D,getcontext
from fractions import Fraction as F
getcontext().prec=100
for n,row in enumerate(sys.stdin,1):
 t,x,l,h,b,c,d,e=[D.from_float(float(i)) for i in row.split()]
 assert l<=t.exp()<=h and b<=x.ln()<=c and d<=x.sqrt()<=e
print('Decimal enclosure probes',n)
rng=random.Random(137)
for m in [1,2,6,7,19,20,21,100]:
 for _ in range(10):
  a=sorted(F(rng.randint(1,700),m*1000) for i in range(m))
  v=[F(rng.randint(-100,100),100) for i in a]
  r=F(8,100);rho=F(rng.randint(-100,100),100);eps=rho+sum(v);p=F(1,m)
  A=sum(a);Q=r+A;q=r;eta=rho;cross=shift=local=0
  def f(s):return F(134,100)+F(52,100)*s+4*s*s
  def tau(s):return -29*s**3-F(42,100)/(1+50*s*s)
  for u,w in zip(a,v):
   y=u*eta/q;x=w-y;Z=q+u;s=q-r;t=Z-r
   cross+=u*(x*f(t)/Z+y*(F(52,100)+4*(s+t)))/(m*u)
   shift+=u*(x+y)*(1/(1-u)-F(46,100)/(m*u))
   local+=u*tau(t)*x*x/Z**2+2*tau(t)*x*y/Z+(tau(t)-tau(s))*y*y/u
   q=Z;eta+=w
  assert cross==p*(f(A)*eps/Q-f(0)*rho/r)
  assert shift==sum(u*w/(1-u) for u,w in zip(a,v))-p*F(46,100)*(eps-rho)
  assert local>=a[-1]*tau(A)*eps**2/Q**2-a[0]*tau(0)*rho**2/r**2
print('exact endpoint checks 80')
