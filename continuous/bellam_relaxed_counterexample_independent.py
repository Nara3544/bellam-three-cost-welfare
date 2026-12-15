#!/usr/bin/env python3
"""Independent derivative-range ODE enclosure. Exact fixed-point intervals."""
from fractions import Fraction as Q
S=10**18
class I:
    __slots__=("l","h")
    def __init__(self,a,b=None):
        if isinstance(a,I):self.l,self.h=a.l,a.h;return
        a=Q(a); b=a if b is None else Q(b)
        self.l=(a.numerator*S)//a.denominator
        self.h=-((-b.numerator*S)//b.denominator)
    @classmethod
    def raw(cls,l,h):
        t=object.__new__(cls);t.l,t.h=l,h;return t
    def __add__(a,b):
        b=I(b);return I.raw(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __neg__(a):return I.raw(-a.h,-a.l)
    def __sub__(a,b):return a+-I(b)
    def __rsub__(a,b):return I(b)+-a
    def __mul__(a,b):
        b=I(b);p=(a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h)
        return I.raw(min(p)//S,-((-max(p))//S))
    __rmul__=__mul__
    def inv(a):
        assert not a.l<=0<=a.h
        return I.raw(S*S//a.h,-((-S*S)//a.l))
    def __truediv__(a,b):return a*I(b).inv()
    def __rtruediv__(a,b):return I(b)*a.inv()
    def lo(a):return Q(a.l,S)
    def hi(a):return Q(a.h,S)
    def __str__(a):return f"[{a.l}/{S}, {a.h}/{S}]"

H=Q(53,25);h=H-1;w=Q(27,200);b=Q(37,200);eps=Q(1,125)
N1,N2=5000,30000
def point(c):
    u=(c-w)/(b-w)
    th=-16*u*u*(1-u)**2 if c<b else 0
    dth=-32*u*(1-u)*(1-2*u)/(b-w) if c<b else 0
    return h*(1+eps*th)/(H-c),h*(1+eps*th+eps*dth*(H-c))/(H-c)**2
def compute():
    grid=[w+(b-w)*i/N1 for i in range(N1)]+[b+(1-b)*i/N2 for i in range(N2+1)]
    f0,fp0=point(grid[0])
    g=I(w*f0); cells=[]
    for i,(c,v) in enumerate(zip(grid,grid[1:])):
        f1,fp1=point(v)
        d=v-c
        fm,fpm=point((c+v)/2)
        # Uniform Lipschitz slope bounds 80 and 2 established independently:
        # |theta'| < 62, |theta''| <= 12800, H-p >= 387/200.
        M=Q(80 if i<N1 else 2)
        gg=g+d*I((f0+f1)/2-M*d*d/12,(f0+f1)/2+M*d*d/12)
        fr=I(f0,f1)
        dr=I(fpm-M*d/2,fpm+M*d/2)
        gr=I.raw(g.l,gg.h)
        cells.append((d,fr,dr,fr/gr,dr/gr))
        g=gg; f0,fp0=f1,fp1
    y=I(0); z=I(0); L=I(0)
    for d,f,fp,J,A in reversed(cells):
        assert f.l>0 and fp.l>0 and J.l>0 and A.l>0
        # Monotone solution y,z,A,J. Lower bound y″ uses y_start.
        # Upper envelope for y_end follows from y″ <= A_hi*y_end+J_hi:
        # y_end <= y0+d*z0+.5*d²*(A_hi*y_end+J_hi).
        da=d*d/2
        cap=(y+d*z+da*J)/(1-da*A)
        ymax=I.raw(y.l,cap.h)
        delta=A*ymax+J
        # Taylor with integral of y″, integrand bounded by delta on the cell.
        L+=d*f+fp*(d*y+d*d/2*z+d**3/6*delta)
        y,z=y+d*z+d*d/2*delta,z+d*delta
    M=1-g; B=H+M*z
    rat=1/(1+L/B)
    assert rat.hi()<Q(801499,10**6)< Q(8015037351,10**10)
    print("independent relaxed ratio",rat, "retained",B,"loss",L)
    increment=(b-w)/2*h/(H-w)
    assert rat.lo()+increment/(B+L).hi()>Q(8052,10000)
    print("same-instance actual lower =", rat.lo()+increment/(B+L).hi())
if __name__=="__main__":
    if not __debug__: raise RuntimeError("Run without -O")
    assert Q(32*20,6)**2 < 3*Q(62)**2
    D=H-b
    assert h*(eps*32/(b-w)**2/D+2*eps*62/D**2+2/D**3)<80
    assert 2/h**2<2
    compute()
