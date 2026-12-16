"""Recompute the k=7 one-inactive cone bounds.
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

def build1():
    r=5
    P.n=2*r
    k,t=462573,100000
    a=[P.var(i) for i in range(r)]
    s=P.var(r)
    Y=[1-s]
    for i in range(1,r):
        Y.append(Y[-1]*P.var(r+i))
    W=[v*y for v,y in zip(a,Y)]
    p=[P(1)]
    for v in a:
        p.append(p[-1]*(1-v))
    q=p[-1]
    M=1-q*(1+sum(W))
    D=[1-Y[i]+sum(W[:i]) for i in range(r)]
    U=[1-p[i]*Y[i] for i in range(r)]
    Z=prod(D)
    G=sum(W[i]*U[i]*prod(d for j,d in enumerate(D) if j!=i) for i in range(r))
    L=sum(W[i]*prod(d for j,d in enumerate(D) if j!=i) for i in range(r))
    B=(t-(2*k+t)*q*sum(W))*Z+t*q*G
    F=B+k*q*G+t*M*L
    yield 48*F
    yield 48*t*M*(Z+L)+19*k*q*(M*L)
    yield -((12*k*k+t-1)//t)*(q*(q*G))
def exact_tensor(F):
    deg = (8,7,6,5,4,6,5,4,3,2)
    assert all(all(v<=n for v,n in zip(k,deg)) for k in F.d)

    if prod(max(comb(n,i) for i in range(n+1)) for n in deg)>=2**61:raise OverflowError('factors')
    X = np.zeros(tuple(d+1 for d in deg),dtype=np.int64)
    K,V = zip(*F.d.items())
    if max(abs(y) for y in V) >= 2**62:
        raise OverflowError('coefficients')
    X[tuple(np.array(K).T)] = V
    factors = np.ones_like(X)
    for i,n in enumerate(deg):
        C = np.array([[comb(n-j,k-j) if k>=j else 0 for j in range(n+1)] for k in range(n+1)],dtype=np.int64)
        if int(abs(X).max())*int(C.sum(axis=1).max())>=2**63:
            raise OverflowError('basis conversion')
        X = np.moveaxis(np.tensordot(C,X,axes=(1,i)),0,i)
        np.moveaxis(factors,i,-1)[:]*=np.array([comb(n,j) for j in range(n+1)],dtype=np.int64)
    # Apply exact common scaling, using integer quotient and remainder to bound intermediates.
    u = 10**8
    if int(factors.max())*u>=2**61:raise OverflowError("rounding")
    for i in range(len(X)):
        v,d=X[i],factors[i]
        if (int((abs(v)//d).max())+1)*u>=2**58:raise OverflowError("scale")
        X[i]=(v//d)*u+((v%d)*u)//d
    return X


def split(B,j):
    X = np.moveaxis(B,j,0)
    L=X.copy()
    for i in range(len(X)-1):
        for k in range(len(X)-1-i):
            X[k]+=X[k+1]
            X[k]//=2
        L[i+1]=X[0]
    return np.moveaxis(L,0,j),B



def main():
    import sys
    B=[]
    for z in build1():
        B.append(np.ascontiguousarray(exact_tensor(z).transpose((6,7,8,9,0,1,2,3,4,5))))
        print('tensor',len(B),B[-1].shape,flush=True,file=sys.stderr)
        del z
    cuts=[6,7,8,9]*4+[None]
    info=[len(cuts),6,prod(B[0].shape[:4])]+list(B[0].shape[4:])
    print('stream',info,flush=True,file=sys.stderr)
    sys.stdout.buffer.write(np.asarray(info,dtype=np.int64).tobytes())
    for j in cuts:
        d=(j-6) if j is not None else 0
        axes=tuple(k for k in range(4) if k!=d)
        for h in np.ndindex(tuple(B[0].shape[k] for k in axes)):
            item=h[:d]+(slice(None),)+h[d:]
            L=[split(b[item],0)[0] for b in B] if j is not None else [b[item] for b in B]
            for v in range(B[0].shape[d]):
                for b in L:
                    sys.stdout.buffer.write(memoryview(b[v]).cast('B'))
            del L,b
    sys.stdout.buffer.write(np.asarray([0],dtype=np.int64).tobytes())

if __name__=='__main__':
    main()
