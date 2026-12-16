"""Exact algebraic localization of the equal-profit five-cost minimum.
Place beside verify_diagonal.py (unchanged). Python 3.10+ and NumPy.
"""
from verify_diagonal import bern_exact, build, split, split_exact
from fractions import Fraction as Q
from math import prod
import numpy as np

def certify_local(B, bounds, maxdepth=70):
    # Recompute exact coefficients for a node when rounding starts to matter.
    # A decision to recompute can only affect speed, not validity.
    def get(path):
        T=B
        for ax,j in path:
            T=split_exact(T,ax)[j]
        return T
    def pack(T):
        mx=max(-T.min(),T.max())
        if not mx: return np.zeros(T.shape,dtype=np.int64)
        return ((T*2**61)//mx).astype(np.int64)
    dfs=[(pack(B),[0]*B.ndim,[],1,[0]*B.ndim)]
    leaves=0; nt=0; mx=0; nre=0; inside=0
    while dfs:
        T,d,path,err,lo=dfs.pop()
        if all(p*2**h >= L*2**k and (p+1)*2**h <= R*2**k
               for p,k,(L,R,h) in zip(lo,d,bounds)):
            inside += 1
            continue
        m=T.min()
        if m>=0:
            leaves+=1
            continue
        if m>=-err or max(-m,T.max()) < 2**28:
            X=get(path)
            nre+=1
            if X.min()>=0:
                leaves+=1
                continue
            T=pack(X);err=1
        nt+=1;mx=max(mx,len(path))
        if max(d) > maxdepth:
            raise ArithmeticError("undecided box: " + repr(path))
        opts=[]
        for ax in range(T.ndim):
            L,R=split(T,ax)
            m=min(0,L.min())+min(0,R.min())
            opts.append((m,-int(np.count_nonzero(L<0)+np.count_nonzero(R<0)),-d[ax],ax,L,R))
        *_,ax,L,R=max(opts,key=lambda z:z[:4])
        d=d.copy();d[ax]+=1;err+=T.shape[ax]
        l=lo.copy(); l[ax]*=2
        r=l.copy(); r[ax]+=1
        dfs.extend([(R,d,path+[(ax,1)],err,r),(L,d,path+[(ax,0)],err,l)])
    return leaves,nt,mx,nre,inside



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

N=5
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
    tree(4,1,1+0*al[0])
    B=1+M*SM
    return B/(B+SG)

# Any nonsingular rational matrix is valid; this one is a rounded
# whitening transform for the observed Hessian. Check the resulting
# strict diagonal dominance uniformly, without trusting the guess.
A=[
    [701,-259,-238,-202,-287],
    [0,858,-337,-282,-150],
    [0,0,1006,-330,-77],
    [0,0,0,1126,-43],
    [0,0,0,0,724]
]
def hessian_check(box):
    al=[AD.var(j,I.bounds(Q(l,2**h),Q(r,2**h))) for j,(l,r,h) in enumerate(box)]
    H=ratio(al[:4],al[4]).H
    assert all(A[i][i]>0 and all(A[i][j]==0 for j in range(i)) for i in range(N))
    G=[[sum(A[u][i]*H[u][v]*A[v][j] for u in range(N) for v in range(N))
        for j in range(N)] for i in range(N)]
    margin=[G[i][i].lo-sum(max(-G[i][j].lo,G[i][j].hi) for j in range(N) if j!=i)
            for i in range(N)]
    return margin


WITNESS = tuple(map(Q, (
    '.087341320220','.112671202115','.129072804143','.141769916827','.901996502713'
)))
CENTER = tuple(map(Q, (
    '.08734132022044121690353231214921345180227',
    '.1126712021152303862183606851332294577713',
    '.1290728041431982884921226490180688870141',
    '.1417699168269286547159071521880635379212',
    '.9019965027131792554922709826782323195223'
)))
BOX=[(5723,5726,16),(7383,7386,16),(8457,8460,16),(9290,9293,16),(59112,59115,16)]
def verify():
    alt=[(l-1,r+1,h) for l,r,h in BOX]
    margin=hessian_check(alt)
    Fro2=sum(v*v for row in A for v in row)
    print('Fro2',Fro2,'margin',[m*1000000//SCALE for m in margin])
    if 20*min(margin) <= Fro2*SCALE:
        raise ArithmeticError("Hessian lower bound failed")
    if not all(Q(l,2**h)<c<Q(r,2**h) for c,(l,r,h) in zip(CENTER,BOX)):
        raise ArithmeticError("probe is outside the localized box")
    X=[AD.var(j,I.bounds(c,c)) for j,c in enumerate(CENTER)]
    G=ratio(X[:4],X[4])
    g2=sum(max(-i.lo,i.hi)**2 for i in G.g)
    # Completing the square using a uniform H > (1/20) I provides
    # F(x*) >= F(c)-10||grad F(c)||^2.
    low_num=G.v.lo*SCALE-10*g2
    high_num=G.v.hi*SCALE
    def bracket(a,b,p=50):
        ten=10**p
        a=a*ten//(SCALE*SCALE)
        b=-(-b*ten//(SCALE*SCALE))
        return a,b
    interval=bracket(low_num,high_num)
    if interval != (
        83065234636779748595111741174130903241835294641819,
        83065234636779748595111741174130903241835294641820
    ):
        raise ArithmeticError("50-place ratio enclosure inconsistent")
    print('ratio',interval)
    # Strong monotonicity gives ||x* - c|| <= 20||grad F(c)||.
    alo=0
    for e in range(60):
        if (20*10**e)**2*g2 < SCALE**2: alo=e
    if alo < 38:
        raise ArithmeticError("stationary root not sufficiently localized")
    print('Euclidean distance < 1e-%d'%alo)
    wr=ratio(WITNESS[:4],WITNESS[4])
    upper = '83065234636779748596'
    if wr >= Q(int(upper),10**len(upper)):
        raise ArithmeticError("witness does not make localization strict")
    D, _, _ = build(int(upper),10**len(upper))
    print("Localization:",certify_local(bern_exact(D),BOX,maxdepth=65))
    print("PASS: unique stationary point in the extended box is the global family minimizer.")

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("run without Python -O")
    verify()
