"""Recompute the k=6 first-bypass bounds.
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
        # 6-dimensional slices are converted independently. All use
        # the same final positive scale for subsequent de Casteljau steps.
        deg=tuple(max(m[j] for m in self.d) for j in range(P.n))
        shape=tuple(n+1 for n in deg)
        r=5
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
            idx=u[r+1:];m=u[:r+1]
            if idx not in blocks:blocks[idx]=[]
            blocks[idx].append((m,v))
        idxs=tuple(range(r+1,self.n))
        axes=tuple(range(r+1))
        dims=tuple(shape[j] for j in axes)
        factors=np.ones(dims,dtype=object)
        for i,ax in enumerate(axes):
            n=deg[ax]
            np.moveaxis(factors,i,-1)[:]*=np.array([comb(n,k) for k in range(n+1)],dtype=object)
        for idx in np.ndindex(shape[r+1:]):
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

def build(l):
    # l=1,2,3,4: one-based index of first bypassed node.
    k,t=473906,100000
    P.n=9
    a=[P.var(i) for i in range(5)]
    s=P.var(5)
    Y=[1-s]
    for i in range(1,5):
        Y.append(Y[-1] if i==l else Y[-1]*P.var(5+i-int(i>l)))
    W=[v*y for v,y in zip(a,Y)]
    prefix=[P(1)]
    for v in a:
        prefix.append(prefix[-1]*(1-v))
    q=prefix[-1]
    M=1-q*(1+sum(W))
    C=1-(1-a[0])*Y[0] if l>1 else P(1)
    rows=[]
    for i in range(5):
        if i==l:
            continue
        D=1-Y[i]+sum(W[:i])
        G=D-1+prefix[i]*Y[i]
        A=(t*M-(k+t)*q*G)*C
        if l>1 and i>0:
            g1=a[0]*(Y[0]-Y[i]*prod(1-v for v in a[1:i]))
            A+=t*(M+q*C)*g1
        wi=W[i]+W[l] if i==l-1 else W[i]
        rows.append((D,wi*A))
    B=(t-q*k*sum(W))*C*prod(d for d,_ in rows)
    for i,(_,val) in enumerate(rows):
        B+=val*prod(d for j,(d,_) in enumerate(rows) if j!=i)
    return B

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

def check(l):
    b=build(l).bernstein_lower()
    print("Bernstein",l,b.shape,flush=True)
    count=md=0
    for axis in [6,7,8]*3+[None]:
        if axis is None:
            left=b
        else:
            left,b=split(b,axis)
        for idx in np.ndindex(left.shape[6:]):
            n,d=proof(left[(slice(None),)*6+idx])
            count+=n
            md=max(md,d)
    print("PASS",l,count,md,flush=True)

if __name__=='__main__':
    for l in range(1,5):
        check(l)
