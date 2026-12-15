#!/usr/bin/env python3
"""Solver-free verifier for the frozen .787 welfare lower-bound certificate.
Usage: python3 bellam_adaptive_787_verify_frozen.py bellam_adaptive_787_frozen.json.gz
No numerical optimization or third-party dependencies. Transcendental enclosures
use correctly rounded decimal ln/exp at interval endpoints with an extra ulp.
"""
from fractions import Fraction as Q
from decimal import Decimal as Dec, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from functools import lru_cache
FLO=Context(prec=42,rounding=ROUND_FLOOR)
CEI=Context(prec=42,rounding=ROUND_CEILING)
MID=Context(prec=42,rounding=ROUND_HALF_EVEN)
D0=Dec(0)
class DI:
    __slots__=("lo","hi")
    def __init__(self,q=0):
        q=Q(q)
        d,n=Dec(q.denominator),Dec(q.numerator)
        self.lo,self.hi=FLO.divide(n,d),CEI.divide(n,d)
    @classmethod
    def new(cls,l,h=None):
        o=object.__new__(cls);o.lo=l;o.hi=l if h is None else h;return o
    def __neg__(u):return DI.new(u.hi.copy_negate(),u.lo.copy_negate())
    def __add__(u,v):
        if not isinstance(v,DI):v=DI(v)
        return DI.new(FLO.add(u.lo,v.lo),CEI.add(u.hi,v.hi))
    __radd__=__add__
    def __sub__(u,v):return u+-v
    def __mul__(u,v):
        if not isinstance(v,DI):v=DI(v)
        if D0<=u.lo and D0<=v.lo:
            return DI.new(FLO.multiply(u.lo,v.lo),CEI.multiply(u.hi,v.hi))
        if D0<=u.lo and v.hi<=D0:
            return DI.new(FLO.multiply(u.hi,v.lo),CEI.multiply(u.lo,v.hi))
        if D0<=v.lo and u.hi<=D0:
            return DI.new(FLO.multiply(u.lo,v.hi),CEI.multiply(u.hi,v.lo))
        return DI.new(min(FLO.multiply(a,b) for a in (u.lo,u.hi) for b in (v.lo,v.hi)),
                      max(CEI.multiply(a,b) for a in (u.lo,u.hi) for b in (v.lo,v.hi)))
    __rmul__=__mul__
    def __truediv__(u,v):
        if not isinstance(v,DI):v=DI(v)
        assert not v.lo<=D0<=v.hi
        return u*DI.new(FLO.divide(Dec(1),v.hi),CEI.divide(Dec(1),v.lo))
def dlog_interval(A):
    assert A.lo>0
    return DI.new(MID.next_minus(MID.ln(A.lo)),MID.next_plus(MID.ln(A.hi)))
@lru_cache(maxsize=80000)
def dlog(q):return dlog_interval(DI(q))
@lru_cache(maxsize=50000)
def dexp(q):
    A=DI(q)
    return DI.new(MID.next_minus(MID.exp(A.lo)),MID.next_plus(MID.exp(A.hi)))
def entropy(s):
    assert 0<=s<=1
    if s in (0,1):return DI()
    return -(s*dlog(s)+(1-s)*dlog(1-s))
def cap(d):
    assert d>=0
    return DI() if d==0 else -(dlog(1+d)+d*dlog(1+1/d))
def independent_box(a,b,lev,w,xs,stored):
    assert a<b and not any(a<s<b for s in lev)
    rt=[]
    e=[];L=[];U=[];active=[]
    base=Q(0)
    for i in reversed(range(len(lev))):
        s=lev[i];theta=w[i]
        if s<=a:base+=theta
        else:
            assert s>=b
            base+=theta/s
        if s>b:
            active.append(i);e.append(1/s-1)
            L.append(max([Q(0)]+[l for t,l,h in xs if t>=s]))
            U.append(min([Q(1)]+[h for t,l,h in xs if t<=s]))
    n=len(active)
    zlo,zhi=[],[]
    elllo,ellhi=[],[]
    if not n:return active,base,e,L,U,[],[]
    assert a>0
    for k,(es,u0) in enumerate(zip(e,U)):
        assert u0>0
        gap=1-b*(1+es)
        hi=1-a*es/u0
        assert gap>0
        if gap>hi:
            return active,base,e,L,U,[Q(1)],[Q(0)]
        assert stored is not None and len(stored)==n
        qr=Q(stored[k])
        assert 0<qr<=1 and (DI(qr)*(DI(1)-dlog(qr))).hi<=DI(gap).lo
        elllo.append(gap);ellhi.append(hi)
        zlo.append(qr);zhi.append(Q(1))
    return active,base,e,L,U,elllo+zlo+[a],ellhi+zhi+[b]
def indep_check(a,b,lev,w,xs,info,tar):
    assert Q(0)<=a<b<=1 and not any(a<t<b for t in lev)
    if info[2]=="pointwise-.8":
        assert Q(0)<=a<b<=Q(1,50) and min(lev)>b and tar<=Q(4,5)
        ar=DI(1-b)/(DI(1)-dlog(Q(4,5)))
        assert ar.lo>DI(Q(4,5)).hi
        return Dec(".8")
    active,base,es,L,U,lo,hi=independent_box(a,b,lev,w,xs,info[5] if len(info)>5 else None)
    n=len(active);x=2*n
    if not n:
        assert a*base>=tar
        return DI(a*base).lo
    if any(l>h for l,h in zip(lo,hi)):return Dec(1)
    rows,tang,ys=info[2:5]
    assert len(rows)==len(ys) and len(tang)==n+1
    coeff=[DI() for _ in range(x+1)]
    intercept=DI()
    for j,(td,theta) in enumerate(zip(tang,[w[i] for i in active]+[base])):
        ts=Q(td);s=theta*dexp(ts)
        coeff[n+j]=s;intercept+=s*(1-ts)
    for (rr,i,ps),my in zip(rows,ys):
        y=Q(my)
        assert y>=0 and 0<=i<n
        j=i+1
        if rr in (2,3,4,5): assert j<n
        ell,z=i,n+i
        if rr==0:
            co={z:1,ell:-1}; b0=DI()
        elif rr==1:
            co={ell:1,z:-1}; b0=-dlog(L[i])
        elif rr==2:
            co={n+j:1,z:-1}; b0=DI()
        elif rr==3:
            co={z:1,ell:-1,n+j:-1,j:1}; b0=DI()
        elif rr==4:
            t,s=map(Q,ps);ivv=1/t
            co={x:1-s,z:ivv-1,n+j:s-ivv,ell:-ivv,j:ivv}
            b0=dlog(t)+DI(ivv-1)-(1-s)*dlog(es[j]-es[i])-entropy(s)
        elif rr==5:
            d=Q(ps[0]);co={x:1,ell:-1-d,j:d}
            b0=cap(d)-dlog((es[j]-es[i])/U[j])
        elif rr==6:
            t,s=map(Q,ps);ivv=1/t
            co={x:s,z:ivv-1,ell:-ivv}
            lower=min((dlog(1-v*(1+es[i]))-s*dlog(v)).lo for v in (a,b))
            b0=dlog(t)+DI(ivv-1)-DI.new(lower)
        elif rr==7:
            u=Q(ps[0]);co={ell:1,x:u,z:-u}
            b0=-u*dlog(es[i])-entropy(u)
        elif rr==8:
            d=Q(ps[0]);co={ell:1,x:d}
            b0=cap(d)-d*dlog(es[i]/U[i])
        else:raise ValueError(rr)
        intercept-=y*b0
        for j,k in co.items():coeff[j]+=y*k
    for cj,l,h in zip(coeff,lo,hi):
        intercept+=DI.new(min((cj*dlog(l)).lo,(cj*dlog(h)).lo))
    assert intercept.lo>=DI(tar).hi
    return intercept.lo


def verify_frozen(payload):
    data=payload["data"]; proofs=payload["proof"]
    lev=list(map(Q,data["levels"]));tar=Q(787,1000);den=data["w_den"]
    assert len(lev)==39 and lev==sorted(set(lev)) and 0<min(lev)<max(lev)<1
    assert type(den) is int and den>0
    by={}; args=[]
    for st,a,b,c,d,ww in data["classes"]:
        a,b,c,d=map(lambda v:None if v is None else Q(v),(a,b,c,d))
        assert all(type(v) is int and v>=0 for v in ww) and sum(ww)==den and len(ww)==len(lev)
        by.setdefault((a,b),[]).append((c,d))
        args.append([st,str(a),str(b),None if c is None else str(c),None if d is None else str(d),[str(Q(w,den)) for w in ww]])
    old=Q(0)
    for (a,b),subs in sorted(by.items()):
        assert a==old<b<=1
        old=b
        if subs==[(None,None)]:continue
        r=a
        for c,d in sorted(subs):
            assert c==r<d<=1
            r=d
        assert r==1
    assert old==1
    assert len(proofs)==len(args)==74
    least=Dec(1);leaves=0
    for arg,rec in zip(args,proofs):
        assert arg==rec["class"]
        ww=list(map(Q,arg[5]))
        xs=[(Q(4,5),Q(arg[1]),Q(arg[2]))]+([] if arg[3] is None else [(Q(11,20),Q(arg[3]),Q(arg[4]))])
        last=Q(0)
        for info in rec["proof"]:
            a,b=map(Q,info[:2])
            assert a==last<b<=1
            last=b
            least=min(least,indep_check(a,b,lev,ww,xs,info,tar))
            leaves+=1
        assert last==1
    print("All classes / cells / least directed lower:",len(args),leaves,least)

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Run without -O.")
    import gzip,json,sys
    with gzip.open(sys.argv[1],mode="rt",encoding="utf-8") as f:verify_frozen(json.load(f))
