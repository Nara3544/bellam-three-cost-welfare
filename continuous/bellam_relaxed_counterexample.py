"""Pure standard-library interval certificate for the relaxed witness.
All outputs computed with exact intervals, rounded outward to the 10^-18 grid
during every multiplication/division. No floating point in proof.
"""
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
def FF(x,lo_branch):
    if lo_branch:
        u=(x-w)/(b-w)
        T=1-16*eps*u*u*(1-u)*(1-u)
        Tp=-32*eps*u*(1-u)*(1-2*u)/(b-w)
    else:
        T=I(1);Tp=I(0)
    f=h*T/(H-x)
    d=h*(T/(H-x)+Tp)/(H-x)
    return f,d
def tight(a,b):
    return I.raw(a.l,b.h)

def shoot(N1,N2):
    # Step partition avoids crossing the polynomial cutoff exactly.
    grid=[w+(b-w)*i/N1 for i in range(N1)]
    grid.extend(b+(1-b)*i/N2 for i in range(N2+1))
    n=len(grid)-1
    E=[I(w*h/(H-w))]
    A=[]
    fp=[]
    F=[]
    for i in range(n):
        u,v=grid[i],grid[i+1]
        dt=v-u
        z=I(u,v)
        f,d=FF(z,i<N1)
        # Trapezoid with rigorous quadratic derivative remainder.
        # f'' on the first segment bounded by 80; elsewhere <2 for h>1.
        u0,_=FF(I(u),i<N1)
        u1,_=FF(I(v),i<N1)
        rem=Q(80 if i<N1 else 2,12)*dt**3
        E.append(E[-1]+dt*(u0+u1)/2+I(-rem,rem))
        A.append(d);fp.append(d);F.append(f)
    # g lower and upper over each cell via positive F
    A=[d/tight(E[i],E[i+1]) for i,d in enumerate(A)]
    J=[f/tight(E[i],E[i+1]) for i,f in enumerate(F)]
    # y(s)=U(1−s), z=y′, y″=A(s)y+J(s), y(0)=z(0)=0.
    # Over each cell, compare coefficient by its positive minimum and
    # maximum. Constant coefficient solution upper/lower via first
    # three nonnegative terms of the two scalar power series.
    # Use exact exp-matrix row sum bound for all omitted terms.
    y=I(0);z=I(0);L=I(0)
    for i in range(n-1,-1,-1):
        d=grid[i+1]-grid[i]
        k=A[i]
        # coefficients of cosh(√k d), sinh(√k d)/√k
        # to order 5, remainder ≤2 times first omitted term using k*d²<1/2
        ds=d*d;u=k*ds
        assert u.l>=0 and u.h<S//2
        u2=u*u
        u3=u2*u
        C=1+u/2+u2/24+I(0,u3.hi()/360)
        T=d*(1+u/6+u2/120+I(0,u3.hi()/2520))
        U=ds*(I(Q(1,2))+u/24+u2/720+I(0,u3.hi()/20160))
        V=ds*d*(I(Q(1,6))+u/120+u2/5040+I(0,u3.hi()/181440))
        yn=C*y+T*z+U*J[i]
        zn=k*T*y+C*z+T*J[i]
        # L′=F′y. Integrate on same cell by replacing A with its bounds
        # and integrating ∫y = T*y+[(C−1)/k]*z, no division by k.
        L+=fp[i]*(T*y+U*z+V*J[i])+F[i]*d
        y,z=yn,zn
    m=1-E[-1]
    B=H+m*z
    ratio=1/(1+L/B)
    return ratio,B,L,m,y,z
if __name__=="__main__":
    if not __debug__: raise RuntimeError("Run without -O.")
    # The CDF slope bounds in the accompanying note verify low-price behavior.
    # Derivative bounds used on the seller shape.
    assert Q(32*20,6)**2 < 3*Q(62)**2
    # Taylor integration of F: |F''|<80 on [w,b] using |θ''|≤32/(b−w)^2.
    D=H-b; dtheta=Q(62); ddtheta=32/(b-w)**2
    assert h*(eps*ddtheta/D+2*eps*dtheta/D**2+2/D**3)<80
    assert 2/h**2<2
    assert (1-eps)/(H-w)-eps*Q(62)>0
    assert (1-eps)*h/(H-w)>eps*Q(62)*(1-w)
    ratio,B,L,m,y,z=shoot(2500,15000)
    assert ratio.lo()==Q(801450420654775033,10**18)
    assert ratio.hi()==Q(801481674337547664,10**18)
    assert ratio.hi()<Q(80149,100000)<Q(8015037351,10**10)
    print("ratio",ratio,"retained",B,"loss",L,"seller mean",m,flush=True)
