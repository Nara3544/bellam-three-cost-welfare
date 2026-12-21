from fractions import Fraction as Q
from random import Random
from math import prod
rng=Random(316470)

def nodes(a,r):
    # (start rank, h=price coordinate, b=gain coordinate, w=tree weight)
    def visit(i,t,w):
        hp=prod(1-x for x in a[:i])*(1-t)
        yield (i,hp,sum(a[:i])+t,w)
        p=1-t
        for j in range(i-1,-1,-1):
            y=a[j]*p; g=a[j]-y
            if g:
                yield from visit(j,y,w*g/(r+sum(a[:j])+y))
            p*=1-a[j]
    for i,a_i in enumerate(a):
        yield from visit(i,Q(0),a_i/(r+sum(a[:i])))

def exact(a,r,K):
    xs=list(nodes(a,r)); H=sum(w for _,_,_,w in xs);G=sum(w*(r+b) for _,_,b,w in xs)
    C=(1+r)/prod(1-u for u in a);d=C-1-r-sum(a)
    return C+d*H-K*G,G,H


K=Q(204903,45097)
def shapes(a,R,t):
 suffix=list(nodes(a,R));H0=sum(w for _,_,_,w in suffix);G0=sum(w*(R+b) for _,_,b,w in suffix)
 c=[(Q(1),Q(1))]+[(1-h,w*(1-h)) for _,h,b,w in suffix]
 J=sum(y for x,y in c);p=sum(a);P=Q(1)/prod(1-x for x in a)
 H=H0+t*sum(y/(R-t*x) for x,y in c)
 C=(1+R-t)*P/(1-t)
 d=C-1-R-p;G=G0+t*J
 hp=sum(R*y/(R-t*x)**2 for x,y in c)
 hpp=sum(2*R*x*y/(R-t*x)**3 for x,y in c)
 Cp=R*P/(1-t)**2;Cpp=2*R*P/(1-t)**3
 F=C+d*H-K*G
 g=Cp*(1+H)+d*hp-K*J
 D=Cpp*(1+H)+2*Cp*hp+d*hpp
 assert F==exact([t]+a,R-t,K)[0]
 assert D>0
 return F,g,D,G,J,C+d*H,H

rng=Random(20630)
n=0
for m in range(0,8):
 for j in range(30):
  a=[Q(rng.randint(1,250),1000) for _ in range(m)]
  r=Q(rng.randint(41,234),1000)
  R=r+Q(rng.randint(0,220),1000)
  # Also test R on either side of 1.
  if j%3==0:R+=1
  rb=min(Q(1),R);u=rb*Q(rng.randint(1,80),100)
  Fp, gp, DD,G,J,N,H=shapes(a,R,u)
  uv=min(rb-u,u)/10**6
  F1,g1,_,G1,J1,N1,_=shapes(a,R,u+uv)
  F0,g0,_,G0,J0,N0,_=shapes(a,R,u-uv)
  assert g1>gp>g0
  # Exact finite observations of derivative/tangent and rational odds numerator.
  assert F1>=Fp+uv*gp and F0>=Fp-uv*gp
  assert G1*(g1+K*J1)-J1*N1 > G0*(g0+K*J0)-J0*N0
  # Position is known to be the unique minimizer of the comparison when K is set to the current odds
  # only if gp=0. This replay deliberately does not conflate the two claims.
  n+=1
print("PASS",n,"first-insertion projections across 1–8 positive hazards, both tilted-scale endpoint regimes")

roots=0; boundaries=0
for _ in range(32):
 a=[Q(rng.randint(1,210),1000) for _ in range(rng.randrange(1,6))]
 R=Q(rng.randint(71,290),1000)
 # A high or low comparison K lets the same exact tangent logic test both dispositions.
 K=Q(rng.choice([20,70,120,460,500,700,1200]),100)
 edge=min(R,Q(1));_,g0,_,_,_,_,_=shapes(a,R,Q(0))
 if g0>=0:
  g1=shapes(a,R,edge/2)[1]
  assert g1>g0
  boundaries+=1
  continue
 low=Q(0)
 for j in range(1,40):
  high=edge*(1-Q(1,2**j))
  if shapes(a,R,high)[1]>0:break
 else:raise ArithmeticError("strictly negative left derivative without a bracket")
 for j in range(35):
  mid=(low+high)/2
  if shapes(a,R,mid)[1]<=0:low=mid
  else:high=mid
 assert high-low<edge/2**34 and shapes(a,R,low)[1]<=0<shapes(a,R,high)[1]
 roots+=1
assert roots and boundaries
print("PASS exact rational",roots,"interior root brackets and",boundaries,"boundary derivative dispositions")

