"""Exact-arithmetic lower verification for the equal-profit five-cost family.
Python 3.10+ with NumPy; no external data or solver. Run verify_diagonal.py.
"""
from math import comb, prod, lcm
import numpy as np

class P:
    """Sparse multivariate polynomial over the integers."""
    n = 5

    def __init__(self, value):
        if isinstance(value, int):
            self.d = {(0,)*self.n: value} if value else {}
        elif isinstance(value, dict):
            self.d = value
        else:
            self.d = value.d

    @classmethod
    def var(cls, i):
        return cls({tuple(int(j == i) for j in range(cls.n)): 1})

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

def build(num,den):
    a=[P.var(i) for i in range(4)]
    x=P.var(4)
    one=P(1)
    q=prod(1-v for v in a)
    M=1-q*(1+x*sum(a))
    E=[]; rows=[]
    def tree(j,z,path,A):
        if path:
            E.append(1+x*(sum(a[:j])-1+z))
            path=path+(len(E)-1,)
            rows.append((path,A))
        else:
            path=(-1,)
        for i in range(j):
            s=prod(1-a[u] for u in range(i+1,j))*(1-z)
            g=a[i]*x*(1-s)
            if g.d:
                tree(i,a[i]*s,path,g*A)
    tree(4,one,(),one)
    rows=[(p[1:],A) for p,A in rows]
    Q=prod(E)
    D=(den-num)*Q
    for path,A in rows:
        Efinal=E[path[-1]]
        AA=A*prod(e for i,e in enumerate(E) if i not in path)
        D+=AA*((den-num)*M-num*q*Efinal)
    return D,E,rows


def bern_exact(F):
    deg=tuple(max(z) for z in zip(*F.d))
    arr=np.zeros(tuple(d+1 for d in deg),dtype=object)
    for m,v in F.d.items(): arr[m]=v
    for ax,n in enumerate(deg):
        B=np.array([[comb(n-j,k-j) if k>=j else 0 for j in range(n+1)] for k in range(n+1)],dtype=object)
        arr=np.moveaxis(np.tensordot(B,arr,axes=(1,ax)),0,ax)
        q=[comb(n,k) for k in range(n+1)]
        Q=lcm(*q)
        np.moveaxis(arr,ax,-1)[:]*=np.array([Q//d for d in q],dtype=object)
    return arr

def split_exact(B, ax):
    X=np.moveaxis(B,ax,0)
    L,R=X.copy(),X.copy()
    n=len(X)-1
    L[0]*=2**n
    R[-1]*=2**n
    for j in range(1,n+1):
        X=X[1:]+X[:-1]
        L[j],R[-1-j]=X[0]*2**(n-j),X[-1]*2**(n-j)
    return np.moveaxis(L,0,ax),np.moveaxis(R,0,ax)

def split(B, axis):
    """Outward-downward integer de Casteljau at one half."""
    X = np.moveaxis(B, axis, 0)
    L, R = X.copy(), X.copy()
    for j in range(1, len(X)):
        X = (X[1:] + X[:-1]) // 2
        L[j], R[-1-j] = X[0], X[-1]
    return np.moveaxis(L, 0, axis), np.moveaxis(R, 0, axis)

def certify(B, maxdepth=70):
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
    dfs=[(pack(B),[0]*B.ndim,[],1)]
    leaves=0; nt=0; mx=0; nre=0
    while dfs:
        T,d,path,err=dfs.pop()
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
        dfs.extend([(R,d,path+[(ax,1)],err),(L,d,path+[(ax,0)],err)])
    return leaves,nt,mx,nre

if __name__ == '__main__':
    import sys
    target = sys.argv[1] if len(sys.argv) > 1 else '83065234636779748595'
    D, E, rows = build(int(target), 10**len(target))
    if len(E) != 8 or len(rows) != 8:
        raise ArithmeticError("unexpected tree size")
    B = bern_exact(D)
    print("Target: 0."+target)
    print("Denominator factors:", len(E), "polynomial terms:", len(D.d))
    print("Bernstein shape:", B.shape)
    leaves, bisected, total_depth, repacks = certify(B, maxdepth=65)
    print("Certified leaves:", leaves, "bisected:", bisected,
          "maximum total depth:", total_depth, "exact repacks:", repacks)
    print("PASS: lower bound for the equal-profit five-cost family.")
