#!/usr/bin/env python3
"""Exact rational-certificate pass for finitely supported sellers."""
from bisect import bisect_left
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
import sympy as sy

X=sy.Symbol('x')
ZERO=sy.Integer(0)

def rat(q):
    return sy.Rational(q.numerator,q.denominator) if isinstance(q,F) else sy.Rational(q)


def frac(x):
    return F(int(x.p),int(x.q))


@lru_cache(None)
def polynomial(expr):
    return sy.Poly(expr,X,domain=sy.QQ)


@lru_cache(None)
def derivatives(expr):
    p,q=map(polynomial,sy.fraction(expr))
    num=p.diff()*q-p*q.diff()
    den=q*q
    return quotient_expression(num,den)


def quotient_expression(p,q):
    if p.is_zero:
        return ZERO
    return p.as_expr() if q.degree()==0 and q.LC()==1 else sy.Mul(
        p.as_expr(),sy.Pow(q.as_expr(),-1,evaluate=False),evaluate=False)


def as_expression(p,q):
    if p.is_zero:
        return ZERO
    g=sy.polys.polytools.gcd(p,q)
    p,q=p.exquo(g),q.exquo(g)
    s=q.LC()
    if s!=1:
        p,q=p.mul_ground(1/s),q.mul_ground(1/s)
    return quotient_expression(p,q)


@lru_cache(None)
def rational(expr):
    p, q = sy.fraction(sy.cancel(expr))
    return as_expression(polynomial(p),polynomial(q))


@lru_cache(None)
def value(expr,x):
    if not expr.has(X):
        return frac(sy.cancel(expr))
    p,q=map(polynomial,sy.fraction(expr))
    y=rat(x)
    return frac(p.eval(y)/q.eval(y))


def numerator(expr):
    return polynomial(sy.fraction(rational(expr))[0])




def bernstein(poly,lo,hi,cap=48):
    """Exact rational Bernstein coefficients on a rational closed interval."""
    if poly.is_zero:
        return [0]
    n=poly.degree()
    if n>cap:
        return None
    if n==0:
        return [poly.LC()]
    C=poly.shift(rat(lo)).all_coeffs()[::-1]
    width=rat(hi-lo)
    from math import comb
    G=[v*width**i/comb(n,i) for i,v in enumerate(C)]
    return [sum(comb(i,j)*G[j] for j in range(i+1)) for i in range(n+1)]


def uniform_sign(poly,lo,hi):
    B=bernstein(poly,lo,hi,cap=256)
    if B is None:
        return None
    if min(B)>=0:
        return 1 if max(B)>0 else 0
    if max(B)<=0:
        return -1
    return None


def positive_roots(expr,lo,hi,eps=F(1,10**8)):
    p=polynomial(sy.fraction(expr)[0])
    if p.is_zero or p.degree()==0:
        return []
    # Explicit removal of endpoint factors: only interior critical points.
    for t in (lo,hi):
        f=sy.Poly(X-rat(t),X,domain=sy.QQ)
        while p.eval(rat(t))==0:
            p=p.exquo(f)
        if p.degree()==0:
            return []
    ans=[]
    for (l,h),mult in p.intervals(eps=rat(eps),inf=rat(lo),sup=rat(hi)):
        u,v=frac(l),frac(h)
        assert lo<=u<=v<=hi
        ans.append((u,v))
    # Sympy intervals can share dyadic boundaries. Zero-width isolators
    # are rational points, and each disjoint open interior has one root.
    assert all(ans[i][1]<=ans[i+1][0] for i in range(len(ans)-1))
    return ans


def mono_pieces(expr,L,H,eps):
    """Closed rational subintervals of monotonic or uncertain derivative."""
    g=derivatives(expr)
    ap,aq=map(polynomial,sy.fraction(g))
    global_sign=uniform_sign(ap,L,H)
    if global_sign is not None:
        ds=aq.eval(rat((L+H)/2))
        assert ds!=0
        yield L,H,global_sign if ds>0 else -global_sign
        return
    cuts=positive_roots(g,L,H,eps)
    x=L
    for a,b in cuts:
        if x<a:
            m=(x+a)/2
            t=value(g,m)
            yield x,a,(t>0)-(t<0)
        if a<b:
            yield a,b,None
        x=b
    if x<H:
        m=(x+H)/2
        t=value(g,m)
        yield x,H,(t>0)-(t<0)


class Interval:
    def __init__(self,l,h=None):
        self.l=F(l); self.h=self.l if h is None else F(h)
        assert self.l<=self.h
    @classmethod
    def c(cls,x):
        return x if isinstance(x,cls) else cls(x)
    def __add__(self,y):
        o=self.c(y);return Interval(self.l+o.l,self.h+o.h)
    __radd__=__add__
    def __neg__(self):
        return Interval(-self.h,-self.l)
    def __sub__(self,y):
        return self+-self.c(y)
    def __mul__(self,y):
        o=self.c(y);v=[p*q for p in (self.l,self.h) for q in (o.l,o.h)]
        return Interval(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,y):
        o=self.c(y);assert o.l>0 or o.h<0
        return self*Interval(1/o.h,1/o.l)


def rz_on(expr,lo,hi):
    p,q=map(polynomial,sy.fraction(expr))
    m=(lo+hi)/2
    I=Interval(lo-m,hi-m)
    def eval_centered(p):
        c=p.shift(rat(m)).all_coeffs()
        z=Interval(0)
        for a in c:
            z=z*I+frac(a)
        return z
    num=eval_centered(p); den=eval_centered(q)
    if den.l<=0<=den.h:
        mid=(lo+hi)/2
        assert lo<mid<hi
        L=rz_on(expr,lo,mid);R=rz_on(expr,mid,hi)
        return Interval(min(L.l,R.l),max(L.h,R.h))
    return num/den


@dataclass
class Piece:
    lo: F
    hi: F
    expr: object


class Seller:
    """Seller with smallest cost 0 and rational data."""
    def __init__(self,c,m):
        self.c=tuple(F(z) for z in c)
        self.f=tuple(F(z) for z in m)
        assert len(c)==len(m)>=2 and self.c[0]==0
        assert all(a<b for a,b in zip(self.c,self.c[1:])) and min(self.f)>0
        assert sum(self.f)==1
        Fcum=[]; M=[]
        t=0;z=0
        for si,fi in zip(self.c,self.f):
            t+=fi;z+=si*fi;Fcum.append(t);M.append(z)
        self.F=tuple(Fcum);self.M=tuple(M)
        self.cmax=self.c[-1];self.mean=self.M[-1]
        self.chi=tuple(rat(t)*(X-rat(ci)) for t,ci in zip(self.F,self.c))
        # Beyond this bound, full trade strictly beats every partial bid.
        self.high=self.c[-1]/self.f[-1]
        assert self.high>self.c[-1]

    @classmethod
    def from_aY(cls,a,Y):
        P=F(1);p=[];c=[F(0)]
        for ai,y in zip(a,Y):
            P*=1-ai;p.append(P);c.append(1-P*y)
        q=P
        f=[q]
        for pi in p:
            f.append(q/pi-sum(f))
        return cls(c,f)

    def theta(self,v,j):
        """True, including adverse left ties, at exact rational type."""
        assert v>0 and 1<=j<len(self.c) and self.c[j]<v
        p=[Fi*(v-ci) for Fi,ci in zip(self.F,self.c)]
        M=max(p[j:])  # any no-positive-gain price is strictly dominated
        L=[r for r in range(j) if p[r]>=M]
        if not L:
            return F(0)
        r=L[-1]
        t=v-M/self.F[r]
        assert self.c[r]<=t<self.c[r+1]
        return t

    def cell(self,lo,hi,last):
        cuts={lo,hi}
        for a,b in combinations(range(last+1),2):
            y=(self.c[b]*self.F[b]-self.c[a]*self.F[a])/(self.F[b]-self.F[a])
            if lo<y<hi:
                cuts.add(y)
        out=[]
        breaks=sorted(cuts)
        for a,b in zip(breaks,breaks[1:]):
            v=(a+b)/2
            p=[Fi*(v-ci) for Fi,ci in zip(self.F,self.c)]
            maps=[]
            for j in range(1,last+1):
                i=max(range(j,last+1),key=p.__getitem__)
                l=[k for k in range(j) if p[k]>=p[i]]
                if not l:
                    maps.append((F(0),F(0)))
                else:
                    r=l[-1]; W=self.F[i]/self.F[r]
                    maps.append((1-W,W*self.c[i]))
            out.append((a,b,tuple(maps)))
        return out


def envelope_at(parts,q):
    if q==0:
        return ZERO
    # Use the segment approached from the left at a rational boundary.
    # All interval inequalities extend to this limit by continuity of N.
    hi=[p.hi for p in parts]
    j=bisect_left(hi,q)
    assert j<len(parts) and parts[j].lo<=q<=parts[j].hi
    return parts[j].expr


def raw_pieces(s,last,lo,hi,low,high,alpha=False):
    """Open-cell rational branches; endpoints are handled via one-sided limits."""
    for a,b,maps in s.cell(lo,hi,last):
        breaks={a,b}
        for k,g in maps:
            if k:
                for p in low[:-1]:
                    t=(p.hi-g)/k
                    if a<t<b:
                        breaks.add(t)
        breaks=sorted(breaks)
        for L,H in zip(breaks,breaks[1:]):
            u=(L+H)/2
            Q=polynomial(rat(s.F[last])*X-rat(s.M[last]))
            G,DD=polynomial(ZERO),polynomial(1)
            for j,(k,g) in enumerate(maps,1):
                if not k:
                    continue
                expr=envelope_at(low,k*u+g)
                if expr==ZERO:
                    continue
                u0,v0=map(polynomial,sy.fraction(expr))
                sub=polynomial(rat(k)*X+rat(g))
                u1,v1=u0.compose(sub),v0.compose(sub)
                w=polynomial(rat(s.f[j])*(X-rat(s.c[j])))
                fac=sy.polys.polytools.gcd(DD,v1)
                mul,div=DD.exquo(fac),v1.exquo(fac)
                G=G*div+w*u1*mul
                DD=DD*div
            if alpha:
                result=as_expression(G,DD*polynomial(X))
            else:
                result=as_expression(G+DD*(high*Q-rat(s.mean)),DD*Q)
            yield Piece(L,H,result)


def add_piece(out,L,H,expr):
    if L==H:
        return
    if out and out[-1].expr==expr and out[-1].hi==L:
        out[-1].hi=H
    else:
        out.append(Piece(L,H,expr))


def crossings(expr,record,l,h,eps):
    p,q=map(polynomial,sy.fraction(expr))
    return positive_roots(quotient_expression(p-rat(record)*q,q),l,h,eps)


def bound_crossing(expr,l,h,record,eps,lower,upper):
    """Rational lower and upper envelope; undecidable equality remains open."""
    fl=value(expr,l);fh=value(expr,h)
    if fl>=record:
        add_piece(lower,l,h,expr);add_piece(upper,l,h,expr)
        return fh
    if fh<=record:
        add_piece(lower,l,h,rat(record));add_piece(upper,l,h,rat(record))
        return record
    cuts=crossings(expr,record,l,h,eps)
    assert len(cuts)==1
    a,b=cuts[0]
    add_piece(lower,l,a,rat(record));add_piece(upper,l,a,rat(record))
    add_piece(lower,a,b,rat(record));add_piece(upper,a,b,rat(value(expr,b)))
    add_piece(lower,b,h,expr);add_piece(upper,b,h,expr)
    return fh


def update_bound(raw,record,eps,lower,upper):
    """Bound running maxima of the rational cell function and its limits."""
    a,b,expr=raw.lo,raw.hi,raw.expr
    for l,h,sign in mono_pieces(expr,a,b,eps):
        if sign is None:
            val=rz_on(expr,l,h)
            L=max(record[0],value(expr,l),value(expr,h))
            U=max(record[1],val.h)
            add_piece(lower,l,h,rat(max(record[0],value(expr,l))))
            add_piece(upper,l,h,rat(U))
            record=(L,U)
            continue
        if sign <= 0:
            record=max(record[0],value(expr,l)),max(record[1],value(expr,l))
            add_piece(lower,l,h,rat(record[0]));add_piece(upper,l,h,rat(record[1]))
            continue
        lo=[];hi=[]
        R0=bound_crossing(expr,l,h,record[0],eps,lo,[])
        R1=bound_crossing(expr,l,h,record[1],eps,[],hi)
        for p in lo:add_piece(lower,p.lo,p.hi,p.expr)
        for p in hi:add_piece(upper,p.lo,p.hi,p.expr)
        record=R0,R1
    return record


def one_envelope(s,K,eps):
    a=s.mean/(s.f[0]*K)
    p=min(a,s.c[1])
    assert 0<p
    L=[Piece(F(0),p,ZERO)]
    if p<s.c[1]:
        L.append(Piece(p,s.c[1],as_expression(polynomial(rat(K)*X-rat(s.mean/s.f[0])),polynomial(X))))
    H=[Piece(x.lo,x.hi,x.expr) for x in L]
    recL=recH=value(L[-1].expr,s.c[1])
    for last in range(1,len(s.c)-1):
        lo,hi=s.c[last:last+2]
        lraw=list(raw_pieces(s,last,lo,hi,L,rat(K)))
        hraw=list(raw_pieces(s,last,lo,hi,H,rat(K)))
        lows,highs=[],[]
        # Prevent artificial boundary discontinuities from changing direction:
        # each lower branch passes to its lower output, each upper to upper.
        rr=(recL,recL)
        for q in lraw:
            rr=update_bound(q,rr,eps,lows,[])
        recL=rr[0]
        rr=(recH,recH)
        for q in hraw:
            rr=update_bound(q,rr,eps,[],highs)
        recH=rr[1]
        L.extend(lows);H.extend(highs)
        assert recL<=recH
    return L,H,Interval(recL,recH)


def score_at(s,parts,v):
    return sum(s.f[i]*(v-s.c[i])*value(envelope_at(parts,s.theta(v,i)),s.theta(v,i))
               for i in range(1,len(s.c)) if s.c[i]<v)/v


def bernstein_at_most(expr,lo,hi,threshold):
    """Sufficient exact sign test for expr≤threshold throughout the interval."""
    if lo==hi:
        return value(expr,lo)<=threshold
    p,q=map(polynomial,sy.fraction(expr))
    work=p-rat(threshold)*q
    if q.eval(rat((lo+hi)/2))<0:
        work=-work
    values=bernstein(work,lo,hi,cap=256)
    return values is not None and max(values)<=0



def max_high(s,parts,eps, known_pass=None):
    last=len(s.c)-1
    lo,hi=s.cmax,s.high
    lower=upper=F(0)
    pieces=list(raw_pieces(s,last,lo,hi,parts,ZERO,True))
    for p in pieces:
        if known_pass is not None and bernstein_at_most(p.expr,p.lo,p.hi,known_pass):
            lower=max(lower,value(p.expr,p.lo),value(p.expr,p.hi))
            upper=max(upper,known_pass)
            continue
        for a,b,k in mono_pieces(p.expr,p.lo,p.hi,eps):
            v=max(value(p.expr,a),value(p.expr,b))
            lower=max(lower,v)
            upper=max(upper,rz_on(p.expr,a,b).h if k is None else v)
    return Interval(lower,upper),len(pieces)


def inspect(s,K,eps):
    L,H,nhi=one_envelope(s,K,eps)
    sl,nl=max_high(s,L,eps)
    sh,nh=max_high(s,H,eps)
    return nhi,Interval(sl.l,sh.h),(len(L),len(H),nl,nh)

def demo():
    K=F(29,5)
    E=F(1,10**9)
    S=Seller.from_aY([F(1,8)]*3,[F(3,4),F(4,5),F(3,4)])
    L,H,low=one_envelope(S,K,E)
    assert low.l==low.h==F(7555604405869699,1301180308784720)<K+1
    assert score_at(S,L,F(1))==score_at(S,H,F(1))==F(6425081592497,6636159385600)<1
    W=F(6,5)
    assert score_at(S,L,W)==score_at(S,H,W)==F(441927805317606931683577,437024977308098415820800)>1
    scL,nL=max_high(S,L,E)
    scH,nH=max_high(S,H,E)
    assert F(101176477,10**8)<scL.l<=scH.h<F(101176479,10**8)
    assert len(L)==len(H)==4 and nL==nH==8
    print("Bypassed seller: low test and high v=1 pass; high v=6/5 strictly fails.")
    print("All-high normalized score is strictly between 1.01176477 and 1.01176479.")
    # Nested decreasing cutoffs and an interior dip: lower and upper
    # envelope functions need not coincide, but the final verdict does.
    B=Seller.from_aY([F(7,10),F(1,5),F(1,4)],[F(9,10)]*3)
    n,Smax,counts=inspect(B,F(4),F(1,10**6))
    assert counts[0]!=counts[1] and n.h<5 and Smax.h<1
    print("Nonmonotone seller: full low and all-high tests pass.")

def cross_check():
    def brute(s, v, R):
        if R>=v:
            return len(s.c)-1, True
        p = [R] + [ci for ci in s.c if R < ci < v]
        vals=[((v-pi)*s.F[bisect_right_ref(s.c,pi)-1],-pi)
              for pi in p]
        pi=-max(vals)[1]
        return bisect_right_ref(s.c,pi)-1, False
    SS=[
        Seller.from_aY([F(1,8)]*3,[F(3,4),F(4,5),F(3,4)]),
        Seller.from_aY([F(7,10),F(1,5),F(1,4)],[F(9,10)]*3),
    ]
    from bisect import bisect_right as bisect_right_ref
    from random import Random
    rng=Random(58)
    for k in range(2,7):
        for rep in range(3):
            c=[F(0)]+list(map(lambda i:F(i,100),sorted(rng.sample(range(1,100),k-1))))
            nz=[rng.randrange(1,10) for _ in c]
            f=[F(i,sum(nz)) for i in nz]
            SS.append(Seller(c,f))
    checks=0
    for s in SS:
        V={F(1),s.high}
        V.update(y for y in s.c if y>0)
        for a,b in combinations(range(len(s.c)),2):
            v=(s.F[b]*s.c[b]-s.F[a]*s.c[a])/(s.F[b]-s.F[a])
            if v>0:
                V.add(v)
        V.update(F(v,100) for v in rng.sample(range(50,180),20))
        for v in V:
            for j in range(1,len(s.c)):
                if s.c[j]>=v:
                    break
                t=s.theta(v,j)
                opt_bid, stayed_out = brute(s,v,t)
                M = max((v-s.c[k])*s.F[k] for k in range(j,len(s.c)))
                eligible = any((v-s.c[k])*s.F[k] >= M for k in range(j))
                assert not stayed_out and (opt_bid<j)==eligible
                t0=max(F(0), t-F(1,1_000_000))
                t1=min(v,t+F(1,1_000_000))
                old,opt=brute(s,v,t1)
                assert opt or old>=j
                if t>0:
                    old,opt=brute(s,v,t0)
                    assert not opt and old<j
                checks+=1
    assert checks>=1000
    print("PASS exact threshold and tie controls", checks)





def all_high_upper(s, upper, target, max_depth=40):
    """Exact all-high upper estimate without forming high rational sums.

    Affine T_i decrease inside a cell.  Evaluate each child upper
    enclosure at its largest argument l.  Monotonicity of the TRUE
    envelope then bounds the entire cell regardless of the behavior
    of the upper enclosure itself.  Each gain factor is increasing
    with buyer type after division by v.
    """
    count = 0
    certified = []
    for lo,hi,maps in s.cell(s.cmax,s.high,len(s.c)-1):
        pending = [(lo,hi,0)]
        while pending:
            l,h,depth = pending.pop()
            count += 1
            cap = F(0)
            for i,(p,q) in enumerate(maps,1):
                t = p*l+q
                assert 0<=t<=s.c[-1]
                cap += s.f[i]*(h-s.c[i])*value(envelope_at(upper,t),t)/h
            if cap<=target:
                certified.append(cap)
            elif depth>=max_depth:
                raise RuntimeError("all-high subdivision inconclusive")
            else:
                m=(l+h)/2
                pending.extend(((l,m,depth+1),(m,h,depth+1)))
    assert certified
    return max(certified),count


def eight_cost_examples():
    K=F(204903,45097)
    a=(F(1,8),)*7
    for name, ys in (
        ("mixed bypass", (778,771,777,768,762,765,759)),
        ("strong bypass", (850,840,820,855,840,842,841)),
        ("multiple bypass", (808,798,802,791,805,803,802)),
    ):
        s=Seller.from_aY(a,[F(y,1000) for y in ys])
        assert any(j<k for j,k in zip(ys,ys[1:]))
        _, upper, n=one_envelope(s,K,F(1,10**7))
        assert n.h<F(421,100)<K+1
        cap,num=all_high_upper(s,upper,F(4,5))
        assert cap<F(4,5) and num>=29
        print("Eight-cost",name,": all low scores < 4.21 and all high scores < 4/5",
              "(closed subdivisions",num,")",flush=True)


if __name__=="__main__":
    cross_check()
    demo()
    eight_cost_examples()
