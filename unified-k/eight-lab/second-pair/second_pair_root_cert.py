"""Independent integer coefficient check of the root-scaled H bound."""
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions; do not run with -O")

us,vs,rs,bs,ts = s.symbols("u v r b t")
p=lambda a:s.Poly(a,us,vs,rs,bs,ts)
u,v,r,b,t=map(p,(us,vs,rs,bs,ts))
R=r+b
def nd(u,v):
    y=u*(1-v)*t
    j=u+(1-u)*v*t
    h=u*(1-v*t)
    d1=R+y;f1=R-b*y
    d2=R+u+v*t; f2=R-b*j
    d3=R+h; f3=R-b*h
    n1=R*(u-y);n2=R*v*(1-t);n3=n2*u*v*t
    return n1*d2*f2*d3*f3+n2*d1*f1*d3*f3+n3*d1*f1*f2, d1*f1*d2*f2*d3*f3
n,d=nd(u,v); m,e=nd(v,u)
q=(m*d-n*e).exquo((u-v)*u*v)
print("q",len(q.terms()),q.degree_list(),flush=True)
D0=R*(R+u)*(R+v)*(R-b*u)*(R-b*v)
N0=(R-b*u)*(R-b*v)-b*R*(R*(1-b)-b*(u+v))
check=q.as_expr().subs(ts,0)
assert s.cancel(check/(d*e).as_expr().subs(ts,0)+N0.as_expr()/D0.as_expr())==0
C=N0*(R+u+v+1-t)*d*e-D0*(1-u)*(1-v)*q
print("C",len(C.terms()),C.degree_list(),flush=True)
def mob(c,axis,lo,hi):
    num=[c0 for c0 in c if c[c0]]
    D=max(k[axis] for k in num)
    x=s.symbols("x")
    lift=[s.Poly((lo+hi*x)**i*(1+x)**(D-i),x).as_dict() for i in range(D+1)]
    from collections import defaultdict
    out=defaultdict(int)
    for k in num:
        for (j,),fac in lift[k[axis]].items():
            out[k[:axis]+(j,)+k[axis+1:]]+=fac*c[k]
    return {k:v for k,v in out.items() if v}
if C.domain != s.ZZ:
    raise ArithmeticError(("noninteger coefficient", C.domain))
c=C.as_dict()
for axis,lo,hi in ((0,0,3),(1,0,3),(3,0,3),(4,0,1)):
    scale=10 if axis!=4 else 1
    deg=max(k[axis] for k in c)
    if scale!=1:
        c={k:a*scale**(deg-k[axis]) for k,a in c.items()}
    c=mob(c,axis,lo,hi)
    print("axis",axis,"nonzero",len(c),"negative",sum(1 for x in c.values() if x<0),flush=True)

assert all(x>0 for x in c.values())
assert len(c)==771535
print("PASS SECOND-PAIR ROOT-SCALED BOUND; all coefficients positive after zero terms removed",flush=True)

