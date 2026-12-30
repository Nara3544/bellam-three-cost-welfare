"""Check the exact formal identities in LIMIT.md over Z[q,Q,h,v,w,J]."""
class Poly(dict):
    def __add__(self,o):
        p=Poly(self)
        for t,k in as_poly(o).items():
            c=p.get(t,0)+k
            if c:p[t]=c
            else:p.pop(t,None)
        return p
    __radd__=__add__
    def __mul__(self,o):
        p=Poly()
        for t,k in self.items():
            for u,l in as_poly(o).items():
                a=tuple(sorted(t+u))
                p[a]=p.get(a,0)+k*l
        return Poly({t:c for t,c in p.items() if c})
    __rmul__=__mul__
    def __neg__(self):return (-1)*self
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return o+(-self)

def as_poly(o):
    if isinstance(o,int):return Poly({():o} if o else {})
    return o

q,Q,h,v,w,J=[Poly({(i,):1}) for i in range(6)]
S=1+Q
M=Q-q*h
R=q-1+w
U=h-1-M
N=M-v
S2=U-N
dvars=[q,0,q*h-S,2*q*(v-M),-q*w,0]

def d(p):
    val=Poly()
    for t,k in p.items():
        for j,i in enumerate(t):
            val=val+Poly({t[:j]+t[j+1:]:k})*dvars[i]
    return val

def equal(name,a,b):
    if a-b:raise ArithmeticError((name,a-b))
    print('PASS',name,'terms',len(a))

A=R*(M-2*v-1)+q*R*S2-q*q*N
B=q*q*(J+U)+R*(1-M+2*v-q*U)
D=-q*R*(N+q*S2)+q*q*(1+M-q*(2*S2-N))
equal('ell numerator',B,q*q*(J-S+(2-w)*h)+R*(1-Q+S*q+2*v))
equal('local quadratic penalty',B,q*q*(J+U)+R*(1-Q+q*(1+M)+2*v))
equal('q Bprime = 2(A+B)',d(B),2*(A+B))
equal('q Aprime = -D',d(A),-D)

