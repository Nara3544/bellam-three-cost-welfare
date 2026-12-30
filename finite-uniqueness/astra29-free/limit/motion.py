"""Laurent matrices of q with exact rational coefficients for (X3),(X13).
Keys are (row, column, nonnegative power of 1/q).
"""
from math import comb
from fractions import Fraction as F
from limit import I, UNIT, ZERO, req, rat
from tmodel import TM, make

LAST=4
N=LAST+3
GAIN=N-2
PROD=N-1
V=[UNIT]*(LAST+1)+[ZERO,UNIT]

class Laurent(dict):
    def add(self,idx,x):
        z=self.get(idx,0)+x
        if z:self[idx]=z
        elif idx in self:del self[idx]
    def __add__(self,y):
        z=Laurent(self)
        for k,b in y.items():z.add(k,b)
        return z
    def __sub__(self,y):return self+(-y)
    def __neg__(self):return self*(-1)
    def __mul__(self,y):
        z=Laurent()
        if not isinstance(y,Laurent):
            if y:
                for k,b in self.items():z[k]=b*y
            return z
        for (i,j,p),x in self.items():
            for (l,k,q),w in y.items():
                if j==l:z.add((i,k,p+q),x*w)
        return z
    __rmul__=__mul__
    def __truediv__(self,n):return self*F(1,n)
    def deriv(self):
        z=Laurent()
        for (i,j,k),x in self.items():
            if k:z[i,j,k+1]=-k*x
        return z
    def connection(self):return self.deriv()+B*self-self*B


def coefficient(j):
    z=Laurent()
    for l in range(LAST+1):
        # a^j in (t+a(1-t))^l
        if j<=l:
            for s in range(j+1):
                z.add((l,l-j+s,0),comb(l,j)*comb(j,s)*(-1)**s)
        else:
            for s in range(j):
                z.add((l,s+1,j-l),comb(j-1,s)*(-1)**(s+j-l-1))
    if j==1:z.add((GAIN,1,0),1)
    z.add((PROD,PROD,0),1)
    return z

B,B2,B3,B4=[coefficient(i) for i in range(1,5)]
C2=(B.deriv()+B*B)/2
C3=(C2.deriv()+B*C2)/3
C4=(C3.deriv()+B*C3)/4
def op2(W):return (W.deriv()+B*W+W*B)/2
def op3(W):return (op2(W).deriv()+B*op2(W)+W*C2)/3
X=B2-C2
X2=B3-C3-op2(X)
X3=B4-C4-op2(X2)-X*X/2-op3(X)
D1=-2*X
D2=B2.deriv()-3*B3+B*B2-D1*B
D3=B3.deriv()-4*B4+B*B3-D1*B2-D2*B
A=X2+D2
F3=X3+D3
F4=D2-X.connection()/12
TABLE={'B':B,'X':X,'X2':X2,'A':A,
       'dX':X.connection(),'ddX':X.connection().connection(),
       'dA':A.connection(),'F3':F3,'F4':F4}


def at(M,q):
    """Return sparse rows evaluated at q (dyadic or Taylor local parameter)."""
    p=[make(1) if isinstance(q,TM) else UNIT,1/q]
    while len(p)<=max(k for i,j,k in M):p.append(p[-1]*p[1])
    r=[{} for i in range(N)]
    for (i,j,k),x in M.items():
        s=p[k]*x if isinstance(x,int) else p[k]*x.numerator/x.denominator
        r[i][j]=s if j not in r[i] else r[i][j]+s
    return [list(c.items()) for c in r]

def transpose(M):
    r=[[] for i in range(N)]
    for i,row in enumerate(M):
        for j,x in row:r[j].append((i,x))
    return r

def negate(M):
    return [[(j,-x) for j,x in row] for row in M]

def combine(*pairs):
    r=[{} for i in range(N)]
    for M,t in pairs:
        for i,row in enumerate(M):
            for j,x in row:
                z=x*t
                r[i][j]=z if j not in r[i] else r[i][j]+z
    return [list(c.items()) for c in r]

def act(M,x):
    if any(isinstance(a,TM) for a in x) or any(isinstance(v,TM) for r in M for j,v in r):
        return [sum((make(c)*x[j] for j,c in row if x[j]!=0),make(0)) for row in M]
    return [sum((c*x[j] for j,c in row),ZERO) for row in M]

def eval3(u,M,y):
    if isinstance(y[0],TM):
        return sum((v*t for v,t in zip(u,act(M,y)) if v.mag() and t.mag()),make(0))
    return sum((v*t for v,t in zip(u,act(M,y))),ZERO)

def add(*args):
    return [sum(s[1:],s[0]) for s in zip(*args)]

if __name__=='__main__':
    print('Nonzero Laurent terms',[(k,len(t)) for k,t in TABLE.items()])
    print('B',B)

