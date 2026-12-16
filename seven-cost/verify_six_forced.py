"""Six-cost global relaxed forced score at 4.734: pass exact Bernstein tensors to C++ checker."""
from math import comb, prod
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


def decpoly(m,k,t):
 P.n=2*m
 a=[P.var(i) for i in range(m)];s=P.var(m)
 Y=1-s;W=[];D=[];Z=[];S=P(0);q=P(1)
 for j in range(m):
  D.append(1-Y+S); W.append(a[j]*Y);S+=W[-1]
  Z.append(1-Y+S)
  if j<m-1:Y*=P.var(m+1+j)
  q*=1-a[j]
 M=1-q*(1+S)
 L=t*M;R=[W[0]*L]
 B=P(t)
 for j in range(m):
  B-=q*k*W[j]*(1+sum(a[:j]))
  if j<m-1:
   U=L*a[j]*sum(W[j+1:])
   L=L*(1-a[j])+q*k*a[j]*Z[j]
   R.append(U+W[j+1]*L)
 H=B;E=P(1)
 for j in range(m):
  H=H*D[j]+E*R[j];E*=D[j]
 return H

def exact_tensor(F):
    deg = tuple(max(z) for z in zip(*F.d))
    if deg != (7,6,5,4,3,6,5,5,4,3):
        raise ArithmeticError('unexpected degree')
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
    u = min((2**60)//(int((abs(X)//factors).max())+1),(2**61)//int(factors.max()))
    if u<=0: raise ArithmeticError('zero scale')
    Z = (X//factors)*u+((X%factors)*u)//factors
    return Z


def split(B,j):
    X = np.moveaxis(B,j,0)
    L,R = X.copy(),X.copy()
    for k in range(1,len(X)):
        X=(X[1:]+X[:-1])//2
        L[k]=X[0]
        R[-1-k]=X[-1]
    return np.moveaxis(L,0,j),np.moveaxis(R,0,j)


if __name__=='__main__':
    import sys
    B=exact_tensor(decpoly(5,2367,500))
    for j in [6,7,8,9]*6+[None]:
        if j is not None: L,B=split(B,j)
        else: L=B
        sys.stdout.buffer.write(memoryview(np.ascontiguousarray(L.transpose(6,7,8,9,0,1,2,3,4,5))).cast('B'))
