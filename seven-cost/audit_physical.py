"""Independent seven-cost family audit via physical prices and second-order interval division.
Run directly with Python >=3.10, alongside verify_diagonal_hessian.py; no NumPy required.
Only CENTER and the optional scalar regression reference are imported from that file.
"""
from fractions import Fraction as F
from math import prod
from verify_diagonal_hessian import CENTER,ratio
if not __debug__: raise RuntimeError("enable assertions")
P=1<<250
N=7
K=F(46257295580142,10**13)
LO=82224527686805553773532258562829601032781477292846
D=10**50
class R:
    def __init__(self,l,h):
        assert type(l)==type(h)==int and l<=h
        self.l,self.h=l,h
    def __add__(a,b):return R(a.l+b.l,a.h+b.h)
    def __sub__(a,b):return R(a.l-b.h,a.h-b.l)
    def __mul__(a,b):
        x=(a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h)
        return R(min(x)//P,-(-max(x)//P))
    def __truediv__(a,b):
        assert b.l>0
        return R((a.l*P)//(b.l if a.l<0 else b.h),
                 -((-a.h*P)//(b.h if a.h<0 else b.l)))
def num(x):return R(int(x*P//1),int(-(-x*P//1)))
def jet(z):
    if isinstance(z,J):return z
    return J(num(z))
O=num(0)
class J:
    def __init__(self,v,g=None,h=None):
        self.v=v
        self.g=[O]*N if g is None else g
        self.h=[[O]*(i+1) for i in range(N)] if h is None else h
    def __add__(a,b):
        b=jet(b)
        return J(a.v+b.v,
                 [a.g[i]+b.g[i] for i in range(N)],
                 [[a.h[i][j]+b.h[i][j] for j in range(i+1)] for i in range(N)])
    __radd__=__add__
    def __sub__(a,b):
        b=jet(b)
        return J(a.v-b.v,
                 [a.g[i]-b.g[i] for i in range(N)],
                 [[a.h[i][j]-b.h[i][j] for j in range(i+1)] for i in range(N)])
    def __rsub__(a,b):return jet(b)-a
    def __mul__(a,b):
        b=jet(b)
        return J(a.v*b.v,
                 [a.g[i]*b.v+b.g[i]*a.v for i in range(N)],
                 [[a.h[i][j]*b.v+b.h[i][j]*a.v+a.g[i]*b.g[j]+b.g[i]*a.g[j]
                   for j in range(i+1)] for i in range(N)])
    __rmul__=__mul__
    def __truediv__(a,b):
        b=jet(b)
        v=a.v/b.v
        g=[(a.g[i]-v*b.g[i])/b.v for i in range(N)]
        h=[[(a.h[i][j]-v*b.h[i][j]-g[i]*b.g[j]-g[j]*b.g[i])/b.v
            for j in range(i+1)] for i in range(N)]
        return J(v,g,h)
def direct(z):
    a,x=z[:6],z[6]
    # Seller CDF, masses, costs in the original units.
    G=[prod(1-r for r in a[i:]) for i in range(7)]
    p=[G[0]]+[G[i+1]*a[i] for i in range(6)]
    c=[0]+[(1-x)+x*a[0]]
    for i in range(1,6): c.append(c[-1]+(1-c[-1])*a[i])
    mu=sum(c[i]*p[i] for i in range(7))
    tree=[(1,1,6)]
    allw=1
    losses=0
    for v,w,m in tree:
        for i in range(1,m+1):
            loss=p[i]*(v-c[i])
            child=c[i]-loss/G[i-1]
            if m==6:
                child=(1-x if i==1 else c[i-1])
            gain=sum(p[j]*(child-c[j]) for j in range(i))
            u=w*loss/gain
            tree.append((child,u,max(0,i-(2 if m==6 else 1))))
            allw+=u
            losses+=w*loss
    assert len(tree)==33
    ret=1+mu*(allw-1)
    return ret/(ret+losses)
def variables(z):
    return [J(y,[num(int(i==j)) for j in range(N)]) for i,y in enumerate(z)]
def pivot(H,order):
    A=[[H[max(i,j)][min(i,j)] for j in order] for i in order]
    for i in range(N):A[i][i]=A[i][i]-num(F(1,24))
    out=[]
    for i in range(N):
        out.append(A[i][i].l*1000//P)
        if A[i][i].l<=0:break
        for j in range(i+1,N):
            for k in range(i+1,N):
                A[j][k]=A[j][k]-(A[j][i]*A[i][k])/A[i][i]
    return out
if __name__=="__main__":
    for k in range(1,9):
        v=[F(k+i+1,12+k+2*i) for i in range(7)]
        assert direct(v)==ratio(v[:6],v[6])
    w=[F(v,10**8) for v in (5630308,7157420,8265670,9060784,9686575,10241737,91332648)]
    assert direct(w)<K/(1+K)
    y=direct(variables([num(q) for q in CENTER]))
    e=sum(max(abs(t.l),abs(t.h))**2 for t in y.g)
    assert 24**2*10**106*e<P**2
    assert LO*P**2<(y.v.l*P-12*e)*D
    assert y.v.h*D<(LO+1)*P
    print("PASS: eight physical samples, strict threshold, 50-digit value and gradient")
    lo=[7377,9379,10831,11874,12694,13422,119709]
    order=[5,4,3,2,1,0,6]
    for cut in (0,1):
        z=[R(v*(P>>17),(v+5)*(P>>17)) for v in lo]
        z[0]=R((2*lo[0]+5*cut)*(P>>18),(2*lo[0]+5*cut+5)*(P>>18))
        piv=pivot(direct(variables(z)).h,order)
        assert piv==[1180,828,748,741,846,1152,193]
        print("PASS: split",cut,"pivots × 1000 rounded down",piv)
