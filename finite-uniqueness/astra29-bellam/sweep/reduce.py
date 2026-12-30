"""Exact algebra on the part of the incoming row that is affine in t.
Usage: python3 -B sweep/reduce.py scratch/sweepinc/sweep_form.inc
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from symbolic import P,vars_,clear

if not __debug__:raise RuntimeError("use assertions")
t,z,d,R,K,l=vars_('t z d R K l')
s=1-t;h=1-d*t;u=1-d
# R = R(0)/z^2, d=a/z, l=1/h
I=K*s+R*(t*t*h-z*s-t*s)*l**2
F=K*u*s*t*l+R*(u*t**3-s*s*(t+z))*l**2
J=K*s*s*l-R*z*s*t*l**2
I0=K-z*R;F0=-z*R
dt={'t':1,'l':d*l*l}
da={'z':z,'d':u,'l':t*u*l*l,'R':-2*R}
df={'z':z,'d':-d,'l':-t*d*l*l,'R':u*K-z*R-2*R}
E=I+d*(I.diff(da)-z*s*I.diff(dt)-t*I0)
G=-2*F-d*(F.diff(da)-z*s*F.diff(dt)-t*F0)
T=F+u*(z*s*F.diff(dt)+t*F0-F.diff(df))
def denom(f,n):
 c=P(0)
 for m,b in f.t.items():
  count=m.count('l');assert count<=n
  c+=P({tuple(v for v in m if v!='l'):b})*h**(n-count)
 return c
assert not denom(I-F-J,2).t
I1=K*s-R*(z*s*l+(1+z*d)*s*t*l*l-t*t*l)
assert not denom(I-I1,2).t
assert not (z*I.diff(dt).subst({'t':0,'l':1})-I0+K*(1+z)-R*z*z*(1-2*d)).t
assert not (z*J.diff(dt).subst({'t':0,'l':1})-K-K*(z*(d-2)-1)+R*z*z).t

def coeff(f,x,k):
 return P({tuple(y for y in m if y!=x):b for m,b in f.t.items() if m.count(x)==k})
def fmt(f,letters='tzd'):
 if not f.t:return 'I(0)'
 if not letters:
  assert list(f.t)==[()]
  return 'I('+str(f.t[()])+')'
 x=letters[0]; num=max(m.count(x) for m in f.t)
 s=fmt(coeff(f,x,num),letters[1:])
 for j in range(num-1,-1,-1):
  e=coeff(f,x,j)
  s='('+s+'*'+x+('+'+fmt(e,letters[1:]) if e.t else '')+')'
 return s
def divided(f,x,n):
 assert all(m.count(x)>=n for m in f.t)
 return P({tuple(y for y in m if y!=x)+(x,)*(m.count(x)-n):b for m,b in f.t.items()})
def normal(f):
 # canonical order of the tuple in each monomial
 return P(1)*f
out=[]
for i,f in enumerate([I,J,E,E+G,E+2*G+T]):
 p=denom(f,3)
 a=[R,0,(R*(1+z*d)-d*K)*u,-R-d*u*K,-u*K][i]
 assert not (p.subst({'t':1})-a*u*u).t
 r=p;v=[]
 for j in range(3):
  b=coeff(r,'t',j)
  r=r-t**j*b*h**3
  v.append(b)
 rem=normal(divided(r,'t',3))
 kernels=[v[0].subst({'z':0}),normal(divided(v[0]-v[0].subst({'z':0}),'z',1))]
 kernels.extend((v[1]-kernels[1],v[2],rem))
 assert not (p-(kernels[0]+z*kernels[1]+t*(kernels[1]+kernels[2])+t*t*kernels[3])*h**3-t**3*rem).t
 for j,piece in enumerate(kernels):
   assert not (piece-R*coeff(piece,'R',1)-K*coeff(piece,'K',1)).t
   for k,x in enumerate('KR'):
    pol=coeff(piece,x,1)
    if not pol.t:continue
    if i==4 and k:
      # z*H was replaced by the terminal invariant minus the first moment.
      assert min(m.count('z') for m in pol.t)>=1
    out.append(f'b[{i}][{k}][{j}]='+fmt(pol)+';')
for i,kernel in enumerate([I,J]):
 p=denom(kernel.diff(dt).diff(dt),4)
 for k,x in enumerate('KR'):
  f=coeff(p,x,1)
  if f.t:out.append(f'curv[{i}][{k}]='+fmt(f)+';')
print("PASS affine generators, dilation, endpoint terms and root, exact quadratic + cubic remainder, instructions",len(out))
if len(sys.argv)>1:
 Path(sys.argv[1]).write_text('\n'.join(out)+'\n')
