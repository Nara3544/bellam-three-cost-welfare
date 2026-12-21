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


K=F(204903,45097); rng=Random(3915); checked=0
while checked<100:
 a=sorted(F(rng.randint(5,180),1000) for _ in range(7))
 u,*w,m,v=a;r=F(rng.randint(19,232),1000);R=r+u
 p=sum(w); L=p+m+v; A=u+L
 if not (F(177,512)<A<F(403,512) and u>A/40):continue
 B=m+(1-m)*v 
 d0=(1+r)/prod(1-x for x in a)-1-r-A
 if d0>=K*r:continue
 m1=make(m,2);u1=make(u,1);v1=div(sub(make(B),m1),sub(make(1),m1))
 rr=sub(make(R),u1)
 C,d,G,H=jets([u1]+[make(x) for x in w]+[m1,v1],rr)
 Fk=sub(add(C,mul(d,H)),scale(G,K))
 Cs,ds,Gs,Hs=jets([make(x) for x in w]+[m1,v1],make(R))
 t=1+v1[2]
 Cu=R/((1-u)**2*(1-B)*prod(1-wj for wj in w))
 assert C[2]==0 and C[4]==0 and d[2]==-t and d[4]==0 and C[1]==Cu
 Gux=t-R*Hs[2]
 assert G[4]==Gux and G[3]==0
 assert Fk[4]==Cu*H[2]+d0*H[4]-t*H[1]-K*(t-R*Hs[2])
 # Independent root-Phi recurrence: branch H and normalized frozen raw n at t.
 def h_unit(a,r,t,delta=F(0)):
  e=add(r,add(t,total(a)));hh=inv(e);f=sub(make(1),div(make(delta),e))
  for j,aj in enumerate(a):
   surv=product([sub(make(1),b) for b in a[j+1:]])
   h=mul(aj,surv);s=mul(h,sub(make(1),t));g=sub(aj,s)
   jh,jf=h_unit(a[:j],r,s,delta)
   hh=add(hh,mul(div(g,e),jh));f=add(f,mul(div(g,e),jf))
  return hh,f
 prefix=[u1]+[make(x) for x in w]
 h0,_=h_unit(prefix,rr,make(0))
 hm,nm=h_unit(prefix,rr,m1,d0/K)
 assert H[2]==h0[0]+v1[2]*hm[0]+v*hm[2]
 assert H[4]==h0[1]+v1[2]*hm[1]+v*hm[4]
 assert 2*Fk[5]==-2*v1[5]*(H[0]+K*nm[0])-K*(2*v1[2]*nm[2]+2*v*nm[5])-2*t*H[2]
 assert 4*Fk[3]*Fk[5]>Fk[4]**2
 checked+=1
print("PASS",checked,"independent exact bivariate tree jets for tilted first/fixed top split")
