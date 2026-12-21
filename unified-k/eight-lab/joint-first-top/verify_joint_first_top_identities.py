from fractions import Fraction as F
from math import prod
from random import Random

# Scalar Taylor polynomial (value, u, b, uu/2, ub, bb/2).
powers=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2))
idx={p:i for i,p in enumerate(powers)}
def make(x,k=None):
 z=[F(x)]+[F(0)]*5
 if k:z[k]=F(1)
 return z
def add(a,b):return [x+y for x,y in zip(a,b)]
def scale(a,n):return [n*x for x in a]
def sub(a,b):return add(a,scale(b,-1))
def mul(a,b):
 c=make(0)
 for i,p in enumerate(powers):
  for j,q in enumerate(powers):
   if sum(p)+sum(q)<=2:c[idx[(p[0]+q[0],p[1]+q[1])]]+=a[i]*b[j]
 return c
def inv(a):
 z=make(1/a[0]);b=scale(sub(a,make(a[0])),1/a[0])
 return mul(z,add(sub(make(1),b),mul(b,b)))
def div(a,b):return mul(a,inv(b))
def product(aa):
 p=make(1)
 for a in aa:p=mul(p,a)
 return p
def total(aa):
 s=make(0)
 for a in aa:s=add(s,a)
 return s

def jets(a,r):
 def n(a,t):
  Q=add(r,add(t,total(a)))
  g=make(1);h=inv(Q);p=sub(make(1),t)
  for j in range(len(a)-1,-1,-1):
   y=mul(a[j],p);m=sub(a[j],y)
   G,H=n(a[:j],y)
   c=div(m,Q)
   g=add(g,mul(c,G));h=add(h,mul(c,H))
   p=mul(p,sub(make(1),a[j]))
  return g,h
 G=make(0);H=make(0)
 for j,aj in enumerate(a):
  ng,nh=n(a[:j],make(0));G=add(G,mul(aj,ng));H=add(H,mul(aj,nh))
 C=div(add(make(1),r),product([sub(make(1),ai) for ai in a]))
 d=sub(C,add(add(make(1),r),total(a)))
 return C,d,G,H

def Hroot(A,R,m):
 I=A/8*sum(1/(R+A*F(2*i+1,16)) for i in range(8))
 return I+A*A/(2*m*(R+A)**2)

if not __debug__:
 raise RuntimeError("Run with assertions enabled.")
rng=Random(18731652); count=0
while count<80:
 a=sorted(F(rng.randint(2,220),1000) for _ in range(7))
 u,*middle,b=a;p=sum(middle);L=p+b;A=L+u;r=F(rng.randint(19,234),1000);R=r+u
 K=F(204903,45097)
 if not F(177,512)<=A<=F(403,512) or not u>=A/40:continue
 C0=(1+r)/prod(1-x for x in a); d0=C0-1-r-A
 if d0>K*r:continue
 C,d,G,H=jets([make(u,1)]+[make(m) for m in middle]+[make(b,2)],sub(make(R),make(u,1)))
 Fjet=sub(add(C,mul(d,H)),scale(G,K))
 Q=1/prod(1-x for x in middle); X=R-u*L
 assert C[0]==C0 and d[0]==d0
 assert C[1]==R*Q/((1-u)**2*(1-b))
 assert C[2]==C[0]/(1-b)
 assert C[3]==C[1]/(1-u)
 assert C[4]==C[1]/(1-b)
 assert C[5]==C[0]/(1-b)**2
 e1=p/(R+p)
 hs=max(Hroot(L,R,6),Hroot(p,R,5)+b/(R+p))
 Hlo=hs+u/r;ehi=L-R*hs
 hulo=R/r**2;huhi=hulo+ehi*R/X**2
 Vlo=1/(R+p);Vhi=1/R+u*e1/X
 assert H[0]>=Hlo and hulo<=H[1]<=huhi and Vlo<=H[2]<=Vhi
 assert H[3]>=R/r**3 and H[5]==0 and 0<=H[4]<=G[4]*R/X**2
 assert G[3]==0 and G[5]==0 and 0<=G[4]<=e1
 x=1+H[0]
 au=2*C[1]/(1-u); ab=2*C[0]/(1-b)**2; ac=C[1]/(1-b)
 Ua=2*C[1]*hulo+2*d0*R/r**3;Ba=2*(C[2]-1)*Vlo
 Ca=C[1]*Vhi+(C[2]-1)*huhi+max(F(0),K*r*R/X**2-K)*e1
 assert 2*Fjet[3]>=au*x+Ua and 2*Fjet[5]>=ab*x+Ba
 assert -K*e1<=Fjet[4]<=ac*x+Ca
 assert 4*Fjet[3]*Fjet[5]>Fjet[4]**2
 count+=1
print("PASS",count,"independent exact two-variable tree jets and Hessian envelopes")
