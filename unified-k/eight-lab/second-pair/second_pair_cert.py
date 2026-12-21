"""Second-pair normalized prefix inequalities. Python 3.12, SymPy 1.14."""
import math
import sympy as s
from collections import defaultdict

if not __debug__:
  raise RuntimeError("Enable assertions; do not run with -O")

d,l,u,v,t=s.symbols('d l u v t')
S=(u,v,t,l,d)
def add(fracs):
  result=(s.Poly(0,*S),s.Poly(1,*S))
  for num,den in fracs:
    x,y=result; n=s.Poly(num,*S); e=s.Poly(den,*S)
    result=(x*e+y*n,y*e)
  return result
def weights(u,v):
  z1=u*(1-v)*t; w1=((u-z1),d+z1)
  z2=v*t; w2=(v-z2,d+u+z2)
  z3=u*(1-z2); w3=((v-z2)*u*z2,(d+u+z2)*(d+z3))
  return [(w1,z1),(w2,u+(1-u)*z2),(w3,z3)]
def frac_h(u,v):
  return add([(n,s.expand(e*(1-l*z))) for (n,e),z in weights(u,v)])
def frac_g(u,v):
  ((n1,d1),z1),((n2,d2),z2),((n3,d3),z3)=weights(u,v)
  # omit symmetric direct gains
  return add([(n3,d2)]+[(n*l*d*z,e) for (n,e),z in weights(u,v)])
def transform(P):
  if P.domain != s.ZZ or any(c.is_Integer is not True for _, c in P.terms()):
    raise ArithmeticError(('noninteger coefficient', P.domain))
  pp={p:int(c) for p,c in P.terms()}
  for i,(b,D) in enumerate(((3,10),(3,10),(1,1),(1,1))):
    deg=P.degree(S[i])
    out=defaultdict(int)
    # y -> b*z/(D*(1+z)); multiply by D**deg*(1+z)**deg.
    for p,c in pp.items():
      j=p[i]
      for e in range(j,deg+1):
        out[p[:i]+(e,)+p[i+1:]]+=c*math.comb(deg-j,e-j)*b**j*D**(deg-j)
    pp={p:c for p,c in out.items() if c}
  return pp
for tag,f in [('H',frac_h),('G',frac_g)]:
  n,q=f(u,v); m,e=f(v,u)
  D=q*e
  dd=m*q-n*e
  dv=s.Poly(u*v*(u-v),*S)
  if tag=='G': # algebraic positive power of d and l retained without division by l; at b=0 G pure dG >=0
    dg,rem=s.div(dd,dv)
    if not rem.is_zero:
      raise ArithmeticError('swap quotient is not polynomial')
    ph=s.Poly(l*d*(d+u+v+1-t),*S)*D + dg*s.Poly((d+u)*(d+v)*(1-u)*(1-v),*S)
  else:
    dh,rem=s.div(dd,dv)
    if not rem.is_zero:
      raise ArithmeticError('H swap quotient is not polynomial')
    ph=s.Poly(d+u+v+1-t,*S)*D - dh*s.Poly(d*(d+u)*(d+v)*(1-u)*(1-v),*S)
  a=transform(ph)
  if min(a.values()) < 0:
    raise ArithmeticError((tag, next(k for k,c in a.items() if c<0)))
  if len(a)!={'H':284750,'G':31513}[tag]:
    raise ValueError((tag,len(a)))
  print('PASS',tag,len(a),'strictly positive coefficients')
