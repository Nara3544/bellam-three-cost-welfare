"""Independent unbounded-integer replay of the joint first/top Hessian cover."""
from dataclasses import dataclass

S = 1 << 42
nceil = lambda n,d: -((-n)//d)
@dataclass(frozen=True)
class I:
    a:int
    b:int
    def __post_init__(self):
        if self.a>self.b: raise ValueError("inverted range")
    @staticmethod
    def ratio(n,d):
        return I(n*S//d,nceil(n*S,d))
    @staticmethod
    def cast(x):
        return x if isinstance(x,I) else I(x*S,x*S)
    def lo(self):return I(self.a,self.a)
    def hi(self):return I(self.b,self.b)
    def __neg__(self): return I(-self.b,-self.a)
    def __add__(self,o):
        o=self.cast(o);return I(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __sub__(self,o):return self+-self.cast(o)
    def __rsub__(self,o):return self.cast(o)+-self
    def __mul__(self,o):
        o=self.cast(o);v=[x*y for x in (self.a,self.b) for y in (o.a,o.b)]
        return I(min(v)//S,nceil(max(v),S))
    __rmul__=__mul__
    def inv(self):
        if self.a<=0: raise ArithmeticError("nonpositive denominator range")
        return I(S*S//self.b,nceil(S*S,self.a))
    def __truediv__(self,o):return self*self.cast(o).inv()
    def __rtruediv__(self,o):return self.cast(o)*self.inv()
    def __pow__(self,k):
        p=self.cast(1)
        for _ in range(k):p=p*self
        return p
    def max(self,o):
        o=self.cast(o);return I(max(self.a,o.a),max(self.b,o.b))
    def pos(self):return self.max(0)

K=I.ratio(204903,45097)
amin,amax=I.ratio(177,512),I.ratio(403,512)
half_knots=tuple(I.ratio(2*j+1,16) for j in range(8))

def Hroot(A,R,m):
    z=A.lo(); r=R.hi()
    t=sum(1/(r+z*k) for k in half_knots)
    return (z*t/8+z*z/(2*m*(r+A.hi())**2)).lo()

def cover_status(r,u,b,p):
    L=p+b; A=L+u; R=r+u
    if (b-u).b<0 or (p-5*u).b<0 or (5*b-p).b<0 or (A-40*u).a>0 or A.a>amax.b or A.b<amin.a:
        return 0
    Qlo=((1-p.lo()/5)**5).inv().lo()
    den=(1-u)*(1-b); C=(1+r)*Qlo/den
    dlow=(C-1-r-A).pos()
    if (dlow-K*r).a>0:return 1
    hs=Hroot(L,R,6).max(Hroot(p,R,5)+b/(R+p))
    x=1+hs+u/r
    if dlow.a<=0:return None
    Qhi=(1+r+A+K*r)*den/(1+r)
    if (Qhi-Qlo).b<0:return 1
    e=(L-R*hs).pos(); X=R-u*L
    if X.a<=0:return None
    Hblo=1/(R+p); e1=(p*Hblo).pos()
    Hbhi=1/R+u*e1/X
    Hulo=R/r**2; Huhi=Hulo+e*R/X**2
    EC=R/((1-u)**2*(1-b))
    Cu=EC*Qlo; db=C/(1-b)-1
    au=2*Cu/(1-u); ab=2*C/(1-b)**2
    ua=2*Cu*Hulo+2*dlow*R/r**3; ba=2*db*Hblo
    flo=au*x+ua; glo=ab*x+ba
    beta=K*e1
    J=(K*r*R/X**2-K).pos()*e1
    catop=(EC*Qhi)*Hbhi+((1+r+A+K*r)/(1-b)-1)*Huhi+J
    ac=(EC*Qhi)/(1-b)
    A2=(2*Cu/(1-b)**2*(2*C/(1-u)-Cu)).lo()
    A1=au*ba+ab*ua-2*ac*catop
    if flo.a>0 and glo.a>0 and (A2*x*x+A1*x+ua*ba-catop*catop).a>0 and (2*x*A2+A1).a>=0 and A2.a>=0 and (flo*glo-beta**2).a>0:
        return 2
    span=Qhi.b-Qlo.a
    for j in range(8):
        q=I(Qlo.a+span*j//8,Qlo.a+nceil(span*(j+1),8))
        c=(1+r)*q/den; d=(c-1-r-A).pos(); dbc=c/(1-b)-1
        v=EC*q; ac=v/(1-b)
        au=2*v/(1-u); ab=2*c/(1-b)**2
        ua=2*v*Hulo+2*d*R/r**3; ba=2*dbc*Hblo
        ca=v*Hbhi+dbc*Huhi+J
        A2=2*v/(1-b)**2*(2*c/(1-u)-v)
        A1=au*ba+ab*ua-2*ac*ca
        if not (ua.a>0 and ba.a>0 and (A2*x*x+A1*x+(ua*ba-ca*ca)).a>0 and (2*A2*x+A1).a>=0 and A2.a>=0 and ((au*x+ua)*(ab*x+ba)-beta**2).a>0):
            return None
    return 2

def main():
    bounds=[((19,1000),(15,64)),((177,20480),(403,3584)),((177,3584),(3,10)),((0,1),(403,512))]
    root=tuple(I(I.ratio(*a).a,I.ratio(*b).b) for a,b in bounds)
    todo=[(root,0)]; stats=[0,0,0,0,0]
    wt=(3,6,2,1)
    while todo:
        B,d=todo.pop();stats[4]=max(stats[4],d)
        tag=cover_status(*B)
        if tag is not None:
            stats[tag]+=1
            continue
        if d>=70 or stats[3]>=10_000_000:
            raise RuntimeError(("unresolved",B,d,stats))
        j=max(range(4),key=lambda j:wt[j]*(B[j].b-B[j].a))
        l,h=B[j].a,B[j].b;m=(l+h)//2
        if not l<m<h: raise RuntimeError("dyadic resolution")
        todo.extend(((B[:j]+(I(l,m),)+B[j+1:],d+1),(B[:j]+(I(m,h),)+B[j+1:],d+1)))
        stats[3]+=1
        if stats[3]%25000==0:print("independent replay progress",stats,flush=True)
    if sum(stats[:3])!=stats[3]+1:
        raise RuntimeError(("invalid counting",stats))
    if stats != [6688, 7705, 61189, 75581, 24]:
        raise RuntimeError(("unexpected exact coverage summary",stats))
    print("PASS",stats,flush=True)
if __name__=="__main__":main()
