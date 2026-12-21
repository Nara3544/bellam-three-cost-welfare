"""Exact swap-kernel certificates for third pair; SymPy 1.14.0."""
import sympy as sp, math
from collections import defaultdict 
u,v,t,d,l=sp.symbols('u v t d l')
S=(u,v,t,l,d)
def P(x):return sp.Poly(x,*S,domain='ZZ')
def art(a,b,n,k):
 z1=a*(1-b)*t; z2=b*t; z3=a*(1-z2)
 D1=d+z1; D2=d+a+z2; D3=d+z3
 E1=1-l*z1; E2=1-l*(a+(1-a)*z2); E3=1-l*z3
 return P((a-z1)*D2*D3*z1**k*(E2*E3)**n+(b-z2)*D1*D3*(a+(1-a)*z2)**k*(E1*E3)**n+(b-z2)*a*z2*D1*z3**k*(E1*E2)**n),P(D1*D2*D3*(E1*E2*E3)**n)
def check(n,k,mode,expected):
 A,B=art(u,v,n,k); E,F=art(v,u,n,k)
 Q=(E*B-A*F).exquo(P(u*v*(u-v)));D=B*F
 if mode=='root-scaled-upper':
  AQ,BQ=Q.eval(t,0),D.eval(t,0)
  Q0d=P(AQ.as_expr());D0d=P(BQ.as_expr())
  Z=-Q0d*D*P(d+u+v+1-t)-Q*D0d*P((1-u)*(1-v))
 elif mode=='quarter-upper':
  Z=P(d+u+v+1-t)*D-P(4*d*(d+u)*(d+v)*(1-u)*(1-v))*Q
 elif mode=='unit-upper':
  Z=P(d+u+v+1-t)*D-P(d*(d+u)*(d+v)*(1-u)*(1-v))*Q
 else:
  raise ValueError(mode)
 print('expanded',n,k,mode,len(Z.terms()),Z.degree_list(),flush=True)
 coeffs={k:int(c) for k,c in Z.terms()}
 for axis,N,D in [(0,3,10),(1,3,10),(2,1,1),(3,1,1),(4,1,1)]:
  degree=Z.degree(S[axis])
  out=defaultdict(int)
  for key,c in coeffs.items():
   i=key[axis]
   for j in range(i,degree+1):
    out[key[:axis]+(j,)+key[axis+1:]]+=c*math.comb(degree-i,j-i)*N**i*D**(degree-i)
  coeffs={key:c for key,c in out.items() if c}
 if len(coeffs)!=expected or min(coeffs.values()) <= 0:
  raise ArithmeticError((n,k,mode,len(coeffs),min(coeffs.values())))
 print('PASS',n,k,mode,len(coeffs),'positive coefficients',flush=True)

if __name__=='__main__':
 check(0,0,'unit-upper',3335)
 check(1,2,'root-scaled-upper',384451)
 check(2,2,'root-scaled-upper',2374763)
 check(2,3,'quarter-upper',882765)
