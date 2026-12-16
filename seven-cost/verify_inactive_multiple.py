"""Recompute the k=7 inactive-suffix (at least two inactive terms) bounds.
Run with Python >=3.9 and NumPy. No solver, cache or external input is used.
"""
from math import comb, prod
import numpy as np


class P:
    """Sparse multivariate polynomials with unbounded integer coefficients."""
    def __init__(self, value):
        if isinstance(value, int):
            self.d = {(0,)*P.n: value} if value else {}
        elif isinstance(value, dict):
            self.d = value
        else:
            self.d = value.d

    @staticmethod
    def var(i):
        return P({tuple(int(j == i) for j in range(P.n)): 1})

    def __mul__(self, other):
        d = {}
        for a, b in self.d.items():
            for x, y in P(other).d.items():
                k = tuple(u+v for u, v in zip(a, x))
                d[k] = d.get(k, 0) + b*y
        return P({k: v for k, v in d.items() if v})

    def __add__(self, other):
        d = self.d.copy()
        for k, v in P(other).d.items():
            d[k] = d.get(k, 0) + v
        return P({k: v for k, v in d.items() if v})

    def __sub__(self, other):
        return self + P(other)*(-1)

    def __rsub__(self, other):
        return P(other) - self

    __radd__ = __add__
    __rmul__ = __mul__

    def bernstein_lower(self):
        # Exact conversion in the profit-ratio directions first. The remaining
        # (r+2)-dimensional slices are converted independently. All use
        # the same final positive scale for subsequent de Casteljau steps.
        deg=tuple(max(m[j] for m in self.d) for j in range(P.n))
        shape=tuple(n+1 for n in deg)
        r=(self.n-1)//2
        b=np.zeros(shape,dtype=np.int64)
        basis=[]
        for n in deg:
            basis.append(np.array([[comb(n-j,k-j) if k>=j else 0
                                    for j in range(n+1)]
                                   for k in range(n+1)],dtype=object))
        # Every normalized coefficient is bounded in absolute value by
        # the sum of absolute values of all monomial coefficients.
        scale=sum(abs(v) for v in self.d.values())
        if scale<=0:
            raise ArithmeticError("zero polynomial")
        # Profit-ratio power indices are separated from the other indices.
        blocks={}
        for u,v in self.d.items():
            idx=u[r+1:2*r];m=u[:r+1]+(u[-1],)
            if idx not in blocks:blocks[idx]=[]
            blocks[idx].append((m,v))
        idxs=tuple(range(r+1,2*r))
        axes=tuple(range(r+1))+(2*r,)
        dims=tuple(shape[j] for j in axes)
        factors=np.ones(dims,dtype=object)
        for i,ax in enumerate(axes):
            n=deg[ax]
            np.moveaxis(factors,i,-1)[:]*=np.array([comb(n,k) for k in range(n+1)],dtype=object)
        for idx in np.ndindex(shape[r+1:2*r]):
            x=np.zeros(dims,dtype=object)
            for p,terms in blocks.items():
                z=prod(basis[ax][k,n] for ax,k,n in zip(idxs,idx,p))
                if z:
                    for m,v in terms:
                        x[m]+=v*z
            for i,ax in enumerate(axes):
                x=np.moveaxis(np.tensordot(basis[ax],x,axes=(1,i)),0,i)
            divisor=prod(comb(deg[ax],k) for ax,k in zip(idxs,idx))
            low=x*(2**62-1)//(factors*(scale*divisor))
            if low.min()<-(2**62) or low.max()>2**62:
                raise OverflowError()
            b[(slice(None),)*(r+1)+idx]=np.asarray(low,dtype=np.int64)
        return b

def build(r):
    # K=k/t. Variables: a[0:r], s, r-1 successive profit ratios, h.
    k, t = 462573, 100000
    P.n = 2*r + 1
    a = [P.var(i) for i in range(r)]
    s = P.var(r)
    h = P.var(2*r)
    Y, A, q, w = 1-s, P(0), P(1), h*s
    Z = []
    for i in range(r):
        E = 1-Y+A-w
        U = 1-q*Y
        G = A-Y+q*Y
        Z.append((E, U, G, Y*a[i]))
        q *= 1-a[i]
        A += a[i]*Y
        if i < r-1:
            Y *= P.var(r+1+i)
    M = 1-q*(1+A-w)
    B = t-q*k*A
    j = 6-r
    num, den = j**(j+1), (j+1)**(j+1)
    B = B*M*t*den
    D = B*prod(E for E, *_ in Z)
    for i, (E, U, G, W) in enumerate(Z):
        R = t*M-q*(k+t)*G
        R = R*M*t*den + num*q*w*k*(t*M-q*k*(1-h)*U)
        D += W*R*prod(row[0] for j, row in enumerate(Z) if j != i)
    return D


def split(B, j):
    """Outward lower de Casteljau at one half, along axis j."""
    X = np.moveaxis(B, j, 0)
    L, R = X.copy(), X.copy()
    for k in range(1, len(X)):
        X = (X[1:]+X[:-1])//2
        L[k], R[-1-k] = X[0], X[-1]
    return np.moveaxis(L, 0, j), np.moveaxis(R, 0, j)


def proof(b, depth=0):
    if b.min()>=0:
        return 1,depth
    if depth>=100:
        raise ArithmeticError("undecided cube")
    opts=[]
    for axis in range(b.ndim):
        l,r=split(b,axis)
        opts.append((int(min(0,l.min()))+int(min(0,r.min())),
                     -int(np.count_nonzero(l<0)+np.count_nonzero(r<0)),axis,l,r))
    *_,axis,l,r=max(opts,key=lambda x:x[:3])
    n,d=proof(l,depth+1); m,e=proof(r,depth+1)
    return n+m,max(d,e)

def check(r,cuts):
    b=build(r).bernstein_lower()
    print("Bernstein",b.shape,flush=True)
    count=md=0
    for axis in cuts+[None]:
        if axis is None:
            left=b
        else:
            left,b=split(b,axis)
        for idx in np.ndindex(left.shape[r+1:2*r]):
            n,d=proof(left[(slice(None),)*(r+1)+idx])
            count+=n
            md=max(md,d)
    print("PASS",r,count,md,flush=True)

if __name__=='__main__':
    check(1,[])
    check(2,[])
    check(3,[4,5]*2)
    check(4,[5,6,7]*3)
