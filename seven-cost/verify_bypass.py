"""Seven-cost all-active bypass certificate. Use Python 3.10+ and NumPy."""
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

def build(m,b=2):
    r=len(m)
    P.n=2*r
    k,t=462573,100000
    a=[P.var(i) for i in range(r)]
    s=P.var(r)
    Y=[1-s]
    for i in range(1,r):
        Y.append(Y[-1]*P.var(r+i))
    W=[m[i]*v*y for i,(v,y) in enumerate(zip(a,Y))]
    p=[P(1)]
    for i,v in enumerate(a):
        p.append(p[-1]*prod([1-v]*m[i]))
    q=p[-1]
    M=1-q*(1+sum(W))
    D=[1-Y[i]+sum(W[:i]) for i in range(r)]
    G=[D[i]-1+p[i]*Y[i] for i in range(r)]
    T=[t*M-(k+t)*q*g for g in G]
    B=(t-q*k*sum(W))*prod(D)
    for i in range(r):
        B+=W[i]*T[i]*prod(h for j,h in enumerate(D) if j!=i)
        if b and i>b:
            h=sum(W[:b])-(1-p[b])*prod(prod([1-a[l]]*m[l]) for l in range(b,i))*Y[i]
            B+=W[i]*(t*q*D[b]+T[b])*h*prod(g for j,g in enumerate(D) if j!=i and j!=b)
    return B
def exact_tensor(F):
    deg = tuple(max(z) for z in zip(*F.d))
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



def verify(m):
    import sys
    r=len(m)
    a=build(m,2 if r==5 else 0)
    B=exact_tensor(a)
    order=list(range(r+1,2*r))+list(range(r+1))
    count=4
    cuts=list(range(r+1,2*r))*count+[None]
    if r==4:cuts=[5,6]*3+[7]*2+[None]
    info=[len(cuts),r+1,prod(B.shape[r+1:])]+list(B.shape[:r+1])
    print('composition',m,'Bernstein',B.shape,'stream',info,flush=True,file=sys.stderr)
    sys.stdout.buffer.write(np.asarray(info,dtype=np.int64).tobytes())
    for j in cuts:
        if j is not None: L,B=split(B,j)
        else:L=B
        sys.stdout.buffer.write(memoryview(np.ascontiguousarray(L.transpose(order))).cast('B'))
    del B
if __name__=='__main__':
    from itertools import combinations
    import sys
    for r in range(1,6):
        for cuts in combinations(range(1,6),r-1):
            m=[b-a for a,b in zip((0,)+cuts,cuts+(6,))]
            if len(sys.argv)==1 or ''.join(map(str,m)) in sys.argv[1:]: verify(m)
    sys.stdout.buffer.write(np.asarray([0],dtype=np.int64).tobytes())
