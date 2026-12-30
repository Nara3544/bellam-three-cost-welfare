"""Exact finite series for two adjacent stationary equations.
No computer algebra package needed. All coefficients in this part are integers."""
import collections, sys
from math import comb

class P:
    # packed exponents: X, Y, Z, q, t. Each has 6 bits.
    scale=(1,1<<6,1<<12,1<<18,1<<24)
    cap=7
    def __init__(self,value=0):
        if isinstance(value,int):
            self.v={0:value} if value else {}
        else:self.v=value
    @classmethod
    def deg(cls,k):return (k&63)+((k>>6)&63)+((k>>12)&63)
    @classmethod
    def split(cls,k):return tuple((k>>(6*i))&63 for i in range(5))
    def __add__(self,y):
        b=self.v.copy()
        for k,v in poly(y).v.items():
            u=b.get(k,0)+v
            if u:b[k]=u
            elif k in b:del b[k]
        return P(b)
    __radd__=__add__
    def __neg__(self):return P({k:-v for k,v in self.v.items()})
    def __sub__(self,y):return self+-poly(y)
    def __rsub__(self,y):return poly(y)+(-self)
    def __mul__(self,y):
        c={}
        cap=P.cap
        a,b=self.v,poly(y).v
        if len(a)>len(b):a,b=b,a
        if not a or not b:return P()
        # Group right-hand terms by their X+Y+Z degree before multiplying.
        buckets=[[] for _ in range(cap+1)]
        for k,v in b.items():buckets[P.deg(k)].append((k,v))
        for i,x in a.items():
            for group in buckets[:cap-P.deg(i)+1]:
                for j,y in group:
                    # Ensure no carry between packed exponents.
                    assert ((i>>18)&63)+((j>>18)&63)<64 and (i>>24)+(j>>24)<64
                    c[i+j]=c.get(i+j,0)+x*y
        return P({k:v for k,v in c.items() if v})
    __rmul__=__mul__
    def resolvent(self):
        # (1+self)^(-1) modulo terms of degree cap+1
        assert all(P.deg(k)>0 for k in self.v)
        z=P(1)
        for _ in range(P.cap):z=1-self*z
        return z
    def diff(self,j):
        return P({k-P.scale[j]:v*((k>>(6*j))&63) for k,v in self.v.items() if ((k>>(6*j))&63)>0})

def poly(x):return x if isinstance(x,P) else P(x)
X,Y,Z,q,t=[P({x:1}) for x in P.scale]

def raw(st):
    # X,Y,Z in hazard units / q. After a jump, l is the input divided by q.
    # Result = -R(0) * weights - (q*q*P(0)/2) * second + k*q*q * later.
    weights=P()
    second=P()
    later=P()
    def tree(n,w,l,hit):
        nonlocal weights,second,later
        if n==0:
            if hit:
                weights+=w
                second+=w*l*l
            return
        b=st[n-1]
        p=sum(st[:n-1])
        u=l*q if hit else l
        skip=l+b*(1-u) if hit else l+q*b*(1-u)
        v=b*(1-u)
        if hit:later+=w*b*l
        tree(n-1,w,skip,hit)
        tree(n-1,w*b*u*(p+v).resolvent(),v,True)
    tree(len(st),P(1),t,False)
    return (-weights,-second,later)

def inverse_coef(e,d):
    # (1+s)^(-e)
    if not e:return int(d==0)
    return (-1)**d*comb(e+d-1,d)
def extract(p,side):
    # Form p times a derivative difference before dividing by eps^2.
    # p_l=(1-qe)(1+(L-q)e), p_r=(1-qe)(1-(R+q)e)
    out=collections.defaultdict(int)
    cap=P.cap-1
    for k,v in p.v.items():
        x,y,z,g,t=P.split(k)
        u=x+y+z
        for i in range(cap-u+1):
            for j in range(cap-u+1-i):
                c=v*inverse_coef(x,i)*inverse_coef(z,j)*(-1)**j
                if not c:continue
                n=u+i+j
                for s0,w0 in [(0,1),(1,-1)]:
                    for s1,w1 in [(0,1),(1,-1),(2,1 if side==0 else -1)]:
                        h=n+s0+int(s1>0)
                        if h<=cap:
                            out[(h,g+s0+int(s1==1),t,i+int(s1==2 and side==0),j+int(s1==2 and side==1))]+=w0*w1*c
    return {k:v for k,v in out.items() if v}

def derivs(n):
    allrows=[]
    for side in range(n-1):
        rows=[]
        for p in derivs.cache[n]:
            rows.append(extract(p.diff(side)-p.diff(side+1),side))
        allrows.append(rows)
    return allrows

def coefficients(cap):
    P.cap=cap+1
    derivs.cache={2:raw([X,Y]),3:raw([X,Y,Z])}
    return derivs(2)[0],*derivs(3)

def summary(rows):
    for j,block in enumerate(rows):
        print('side',j)
        for i,p in enumerate(block):
            n0=min(k[0] for k in p)
            assert n0>=2
            print('component',i,'monomials',len(p),'degree bins',dict(sorted(collections.Counter(k[0] for k in p).items())))
            for n in (2,3):
                out=[]
                for (deg,q,t,a,b),v in sorted(p.items()):
                    if deg!=n:continue
                    out.append(f'{v:+}' + ''.join(s+(str(c) if c>1 else '') for c,s in zip([q,t,a,b],'qtLR') if c))
                print('  ',n,' '.join(out))
if __name__=='__main__':
    rows=coefficients(int(sys.argv[1]) if len(sys.argv)>1 else 5)
    summary(rows)
