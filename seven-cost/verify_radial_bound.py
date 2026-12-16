"""Seven-cost diagonal coarse localization."""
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


def diagonal(m,k,t,c0):
 P.n=m+1
 a=[P.var(i) for i in range(m)];s=P.var(m)
 Y=1-s;W=[];D=[];Z=[];S=P(0);q=P(1)
 for j in range(m):
  D.append(1-Y+S); W.append(a[j]*Y);S+=W[-1]
  Z.append(1-Y+S); q*=1-a[j]
 M=1-q*(1+S)
 L=t*M;R=[W[0]*L]
 B=P(t)+q*(1+S)*c0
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
    if prod(max(comb(n,i) for i in range(n+1)) for n in deg)>=2**61:
        raise OverflowError('factors')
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



if __name__=='__main__':
    import sys
    F=diagonal(6,462573,100000,172)
    b=exact_tensor(F)
    print("monomials/shape",len(F.d),b.shape,flush=True,file=sys.stderr)
    if b.shape!=(9,8,7,6,5,4,8):raise ValueError("shape")
    sys.stdout.buffer.write(b.tobytes())
