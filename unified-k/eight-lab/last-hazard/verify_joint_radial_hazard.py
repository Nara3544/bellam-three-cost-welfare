#!/usr/bin/env python3
"""Exact Schur certification of residuals after jointly eliminating (a7, x)."""
from fractions import Fraction as F

from verify_last_hazard_boxes import (
    CENTER, MIXED, K, I, PAIR, family, anchor, evaluate, certify,
)


class RadialJet:
    """One-coordinate interval AD for f, f_x and f_xx."""
    def __init__(self, v, d=0, d2=0):
        self.v, self.d, self.d2 = I.cast(v), I.cast(d), I.cast(d2)

    @classmethod
    def cast(cls,a):
        return a if isinstance(a,cls) else cls(a)

    def __add__(self,a):
        b=self.cast(a)
        return RadialJet(self.v+b.v,self.d+b.d,self.d2+b.d2)

    __radd__=__add__

    def __neg__(self):
        return RadialJet(-self.v,-self.d,-self.d2)

    def __sub__(self,a):
        return self + -self.cast(a)

    def __rsub__(self,a):
        return self.cast(a) + -self

    def __mul__(self,a):
        b=self.cast(a)
        return RadialJet(self.v*b.v,self.d*b.v+self.v*b.d,
                         self.d2*b.v+2*self.d*b.d+self.v*b.d2)

    __rmul__=__mul__

    def inv(self):
        a=self.v.inv()
        return RadialJet(a,-a*a*self.d,2*a**3*self.d**2-a*a*self.d2)

    def __truediv__(self,a):
        return self*self.cast(a).inv()

    def __rtruediv__(self,a):
        return self.cast(a)*self.inv()

    def __pow__(self,n):
        assert isinstance(n,int) and n >= 0
        if n==0:return RadialJet(1)
        if n==1:return self
        return RadialJet(self.v**n,n*self.v**(n-1)*self.d,
                         n*self.v**(n-1)*self.d2+n*(n-1)*self.v**(n-2)*self.d**2)


def schur(a, b, lo, hi):
    """Exact outward lower bound for F_xx - F_xb**2/F_bb."""
    x=RadialJet(I(lo,hi),1)
    A,C,L,h=family(tuple(RadialJet(q) for q in a),x,K)
    d=(1-b).inv()
    Fbb=2*(C.v*d**3-h.v)
    Fxx=A.d2+C.d2*b*d-L.d2*b-h.d2*b**2
    Fxb=C.d*d*d-L.d-2*h.d*b
    if Fbb.left<=0:
        return None
    return (Fxx-Fxb**2/Fbb).left


def x_convexity(center,width,xmin,xmax):
    ca=center[:-1]
    a=tuple(I(j-width,j+width) for j in ca)
    pending=[(xmin,xmax,0)]
    seen=[]
    max_depth=0
    while pending:
        lo,hi,depth=pending.pop()
        x=(lo+hi)/2
        _,C,L,h=family(a,I(lo,hi),K)
        m0=(C-h).left
        # Strict negativity of F_b(0) is required throughout each accepted
        # slab, so the b minimizer is interior and smooth on the whole x range.
        if m0>0 and (C-L).right<0:
            t=anchor(ca+(x,),K)
            radius=(C/(1-t)**2-L-2*h*t).mag/(2*m0)
            b_lo=max(F(0),t-radius)
            b_hi=t+radius
            if b_lo<b_hi<1:
                floor=schur(a,I(b_lo,b_hi),lo,hi)
                if floor is not None and floor>0:
                    seen.append(floor)
                    max_depth=max(max_depth,depth)
                    continue
        assert depth<16,(lo,hi,"uncertified")
        pending.extend(((lo,x,depth+1),(x,hi,depth+1)))
    assert seen
    return len(seen),max_depth,min(seen)


def endpoint(center,x,width):
    ca=center[:-1]
    pt=ca+(x,)
    a=tuple(I(j-width,j+width) for j in ca)+(I(x),)
    t=anchor(pt,K)
    p,g,_,_=evaluate(pt,t,K,as_jet=True)
    _,G,C,h=evaluate(a,t,K,as_jet=True)
    m0=(C.v-h.v).left
    assert m0>0
    radius=(g.v.mag+sum(u.mag*width for u in G.g[:-1]))/(2*m0)
    assert 0<t-radius<t+radius<1
    Fbox,Gbox,_,_=evaluate(a,I(t-radius,t+radius),K,as_jet=True)
    err=sum(width*Fbox.h[PAIR[i,6]].mag for i in range(6))
    err+=radius*Gbox.g[-1].mag
    return p.g[-1]+I(-err,err)


def tight_radial_slabs(center,dx,width):
    n=4
    certified=[]
    for j in range(n):
        lo=center[-1]-dx+2*dx*F(j,n)
        hi=center[-1]-dx+2*dx*F(j+1,n)
        pt=center[:-1]+((lo+hi)/2,)
        certified.append(certify(pt,(width,)*6+((hi-lo)/2,),anchor(pt,K),K))
    return min(certified)


def run():
    w=F(1,8000)
    xmin,xmax=F(64,79),F(1000,1019)
    for name,cen,dx,min_schur,min_residual,n in (
        ("CENTER",CENTER,F(1,1000),F(18,1000),F(452,10**8),320),
        ("MIXED",MIXED,F(1,400),F(74,1000),F(746,10**6),345),
    ):
        assert xmin<cen[-1]-dx<cen[-1]+dx<xmax
        count,depth,sch=x_convexity(cen,w,xmin,xmax)
        assert count==n and sch>min_schur
        print(name,"Schur>",min_schur,"on",count,"slabs, depth",depth,flush=True)
        J0=endpoint(cen,cen[-1]-dx,w)
        J1=endpoint(cen,cen[-1]+dx,w)
        assert J0.right<0<J1.left
        val=tight_radial_slabs(cen,dx,w)
        assert val>min_residual
        print(name,"candidate-scale residual>",min_residual,"for all a7",flush=True)


if __name__=="__main__":
    run()
