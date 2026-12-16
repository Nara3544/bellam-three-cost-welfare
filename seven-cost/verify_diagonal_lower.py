"""Seven-cost diagonal lower bound: exact integer Bernstein subdivision, no cache."""
"""Six-cost ordered branch: derive Bernstein tensors, pass to C++ verifier."""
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


def diagonal(m,k,t):
 P.n=m+1
 a=[P.var(i) for i in range(m)];s=P.var(m)
 Y=1-s;W=[];D=[];Z=[];S=P(0);q=P(1)
 for j in range(m):
  D.append(1-Y+S); W.append(a[j]*Y);S+=W[-1]
  Z.append(1-Y+S); q*=1-a[j]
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


def split(B,j):
    X = np.moveaxis(B,j,0)
    L,R = X.copy(),X.copy()
    for k in range(1,len(X)):
        X=(X[1:]+X[:-1])//2
        L[k]=X[0]
        R[-1-k]=X[-1]
    return np.moveaxis(L,0,j),np.moveaxis(R,0,j)



def proof(p,depth=0):
 if p.min()>=0:return 1,depth
 if depth>=75:raise ArithmeticError('undecided')
 opts=[]
 for axis in range(p.ndim):
  l,r=split(p,axis)
  vals=int(min(0,l.min()))+int(min(0,r.min())), -int((l<0).sum()+(r<0).sum())
  if vals==(0,0):return 2,depth+1
  opts.append((vals,axis,l,r))
 _,idx,l,r=max(opts,key=lambda q:q[:2])
 n,d=proof(l,depth+1);m,e=proof(r,depth+1)
 return n+m,max(d,e)
if __name__=='__main__':
 F=diagonal(6,4620,1000)
 b=exact_tensor(F)
 print(len(F.d),b.shape,flush=True)
 print("PASS",*proof(b),flush=True)
