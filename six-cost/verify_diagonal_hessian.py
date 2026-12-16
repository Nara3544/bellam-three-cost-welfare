"""Conditional, exact local six-cost diagonal value and uniqueness.
The separate global-to-local step is NOT established by this file.
Uses Python 3.10+ (standard library only).
"""
from fractions import Fraction as Q
from math import prod
SCALE=1 << 224

class I:
    """Closed dyadic interval with outward exact integers."""
    def __init__(self, lo, hi=None):
        if isinstance(lo, I):
            self.lo,self.hi=lo.lo,lo.hi
        elif hi is None:
            self.lo=self.hi=lo*SCALE
        else:
            assert lo <= hi
            self.lo,self.hi=lo,hi

    @classmethod
    def bounds(cls, lo, hi):
        def fl(x):
            return x.numerator*SCALE//x.denominator
        return cls(fl(lo),-fl(-hi))

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __add__(self, other):
        other=I(other)
        return I(self.lo+other.lo,self.hi+other.hi)

    def __sub__(self, other):
        return self+-I(other)

    def __rsub__(self, other):
        return I(other)+-self

    def __mul__(self, other):
        other=I(other)
        cand=(self.lo*other.lo,self.lo*other.hi,self.hi*other.lo,self.hi*other.hi)
        return I(min(cand)//SCALE,-(-max(cand)//SCALE))

    def inv(self):
        if self.lo <= 0:
            raise ArithmeticError("nonpositive interval denominator")
        return I(SCALE*SCALE//self.hi,-(-SCALE*SCALE//self.lo))

    def __truediv__(self, other):
        return self*I(other).inv()

    def __repr__(self):
        from fractions import Fraction
        return repr(tuple(float(Fraction(x,SCALE)) for x in (self.lo,self.hi)))

    __radd__=__add__
    __rmul__=__mul__

N=6
class AD:
    """Enclose values, gradients and Hessians on a common box."""
    def __init__(self, v, g=None, H=None):
        if isinstance(v,AD):
            self.v,self.g,self.H=v.v,v.g,v.H
        else:
            self.v=I(v)
            self.g=[I(0)]*N if g is None else g
            self.H=[[I(0)]*N for _ in range(N)] if H is None else H

    @classmethod
    def var(cls, j, interval):
        return cls(interval,[I(int(i==j)) for i in range(N)])

    def __neg__(self):
        return AD(-self.v,[-a for a in self.g],[[-a for a in row] for row in self.H])

    def __add__(self, other):
        B=AD(other)
        return AD(self.v+B.v,[a+b for a,b in zip(self.g,B.g)],
                  [[a+b for a,b in zip(r,s)] for r,s in zip(self.H,B.H)])

    def __sub__(self, other):
        return self+-AD(other)

    def __rsub__(self, other):
        return AD(other)+-self

    def __mul__(self, other):
        A,B=self,AD(other)
        return AD(A.v*B.v,[A.v*b+B.v*a for a,b in zip(A.g,B.g)],
                  [[A.v*B.H[i][j]+B.v*A.H[i][j]+A.g[i]*B.g[j]+A.g[j]*B.g[i]
                   for j in range(N)] for i in range(N)])

    def inv(self):
        v=self.v.inv()
        vv=v*v
        vvv=2*vv*v
        return AD(v,[-vv*g for g in self.g],
                  [[vvv*self.g[i]*self.g[j]-vv*self.H[i][j] for j in range(N)] for i in range(N)])

    def __truediv__(self, other):
        return self*AD(other).inv()

    __radd__=__add__
    __rmul__=__mul__

def ratio(al, x):
    # Used with interval AD on the localization box; a structurally
    # zero root-grandchild edge is harmless here and in its derivatives.
    q=prod(1-a for a in al)
    M=1-q*(1+x*sum(al))
    SM=0*al[0]; SG=0*al[0]
    def tree(j,z,w):
        nonlocal SM,SG
        for i in range(j):
            s=prod(1-al[u] for u in range(i+1,j))*(1-z)
            g=al[i]*x*(1-s)
            zz=al[i]*s
            E=1+x*(sum(al[:i])-1+zz)
            wg=w*g
            W=wg/E
            SM+=W
            SG+=q*wg
            tree(i,zz,W)
    tree(5,1,1+0*al[0])
    B=1+M*SM
    return B/(B+SG)


CENTER=tuple(map(Q,(
'.0686497889969394595670115210834170554017066875763176697134',
'.0881028368830502041317763453133975143602190946760960882326',
'.101393444383716762652185978694931332945517427132485145415',
'.110949411893376128946788663403152522090565127205447815388',
'.119018254271765230143847008592700968196199552088350128528',
'.90870392245705016248367395413901027444970240362535950935',
)))
A=[[672,-206,-204,-177,-153,-248],[0,816,-292,-252,-216,-149],[0,0,953,-294,-250,-82],[0,0,0,1066,-279,-49],[0,0,0,0,1159,-31],[0,0,0,0,0,695]]
def bounds(h):
    return tuple((int(c*2**h)-1,int(c*2**h)+2,h) for c in CENTER)
def margins(H):
    G=[[sum(A[u][i]*H[u][v]*A[v][j] for u in range(N) for v in range(N))
        for j in range(N)] for i in range(N)]
    return [G[i][i].lo-sum(max(-G[i][j].lo,G[i][j].hi) for j in range(N) if j!=i)
            for i in range(N)]
def test(h,ext):
    box=bounds(h)
    v=[AD.var(j,I.bounds(Q(l-ext,2**h),Q(r+ext,2**h))) for j,(l,r,h) in enumerate(box)]
    H=ratio(v[:5],v[5]).H
    g=margins(H); Fro2=sum(t*t for row in A for t in row)
    print(box, 'margin', min(g)*10**6//SCALE,'Fro2',Fro2,'pass',20*min(g)>Fro2*SCALE)
    return box,20*min(g)>Fro2*SCALE
def check_glue(box):
    # This radius is the output of the separately replayed hybrid localization.
    centers=(6864979,8810284,10139344,11094941,11901826,90870392)
    for (l,r,h),v in zip(box,centers):
        assert Q(l,2**h)<Q(v-750,10**8)<Q(v+750,10**8)<Q(r,2**h)
    K=Q(47390534928966,10**13)
    witness=tuple(Q(v,10**12) for v in (
        68649787158,88102834782,101393447721,110949417010,
        119018257556,908703919160))
    wr=ratio(witness[:5],witness[5])
    assert Q(825755239738097308047642,10**24)<wr<Q(825755239738097308047643,10**24)
    assert wr<K/(1+K)
    print('PASS: strict rational witness and localization-box containment')

def tighten():
    v=[AD.var(j,I.bounds(c,c)) for j,c in enumerate(CENTER)]
    R=ratio(v[:5],v[5]); qg=sum(max(-z.lo,z.hi)**2 for z in R.g)
    assert (20*10**53)**2*qg<SCALE*SCALE
    # For all z in Hessian-positive box, F(z)>=F(c)-10||grad F(c)||^2.
    lo=(R.v.lo*SCALE-10*qg)*10**50//SCALE**2
    hi=-(-R.v.hi*10**50//SCALE)
    assert (lo,hi)==(
        82575523973809726388086715745001257022322175013792,
        82575523973809726388086715745001257022322175013793
    )
    print('range',lo,hi)

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Enable exact proof assertions")
    box, ok=test(17,1)
    assert ok
    assert all(Q(l,2**h)<v<Q(r,2**h) for v,(l,r,h) in zip(CENTER,box))
    for g,(l,r,h) in zip(CENTER,box):
        assert min(g-Q(l,2**h),Q(r,2**h)-g)>Q(1,10**6)
    check_glue(box)
    tighten()
