from math import comb
import sympy as S
from collections import defaultdict
vars=S.symbols("u v d ell t")
P=lambda a:S.Poly(a,*vars,domain=S.ZZ)
u,v,d,ell,t=map(P,vars)
def F(u,v):
    yu=u*(1-v)*t; v0=v*t; h=u*(1-v0); j=u+(1-u)*v0
    a,b,c=d+yu,d+u+v0,d+h
    A,B,C=(1-ell*yu)**2,(1-ell*j)**2,(1-ell*h)**2
    aa=u-yu
    bb=v-v0
    nn=aa*yu**2*b*c*B*C+bb*j**2*a*c*A*C+bb*(u-h)*h**2*a*A*B
    dd=a*b*c*A*B*C
    return nn,dd
N,D=F(u,v);NN,DD=F(v,u)
q=(NN*D-N*DD).exquo(u*v*(u-v))
print("Q",len(q.terms()),q.degree_list(),flush=True)
# Squared-resolvent kernel: q at t=0 is exactly -rootN/rootDEN, as checked below.
rootN=d*(d+2*ell*u*v-ell**2*u*v*(u+v+d))
# Check explicit root derivation against direct symbolic value.
rootDEN=d*(d+u)*(d+v)*(1-ell*u)**2*(1-ell*v)**2
assert S.cancel(q.as_expr().subs(vars[-1],0)/(D*DD).as_expr().subs(vars[-1],0)+rootN.as_expr()/rootDEN.as_expr())==0
gap=rootN*(d+u+v+1-t)*D*DD-(1-u)*(1-v)*rootDEN*q
print("gap",len(gap.terms()),gap.degree_list(),flush=True)
gap=P(gap.as_expr().subs(vars[3],-vars[2]*vars[3]))
c={key:int(v) for key,v in gap.as_dict().items()}
def lift(c,axis,cap_num=1,cap_denom=1):
    D=max(i[axis] for i in c)
    factor=[[0]*i+[comb(D-i,j-i)*cap_num**i*cap_denom**(D-i) for j in range(i,D+1)] for i in range(D+1)]
    out=defaultdict(int)
    for key,n in c.items():
        i=key[axis];p,s=key[:axis],key[axis+1:]
        for j in range(i,D+1):
            out[p+(j,)+s]+=factor[i][j]*n
    c1={k:n for k,n in out.items() if n}
    print("axis",axis,len(c1),"negative",sum(1 for x in c1.values() if x<0),flush=True)
    return c1
for i,n,m in ((0,3,10),(1,3,10),(3,1,1),(4,1,1),(2,1,1)):
    c=lift(c,i,n,m)

assert len(c)==3211440
assert all(coef>0 for coef in c.values())
print('PASS quadratic squared resolvent (-d <= ell <= 0):',len(c),flush=True)
