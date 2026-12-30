"""Exact, off-stationary identities for the arbitrary-tail variations.
This is a cross-check. No sampled claim is used in the proof.
"""
from fractions import Fraction as Q
from decimal import Decimal, localcontext
from random import Random
from functools import cached_property

class Pair:
    """A + t*B, modulo t^2, with exact rational coefficients."""
    __slots__=('v','d')
    def __init__(self,v,d=0):
        self.v=Q(v)
        self.d=Q(d)
    def __add__(self,z):
        return Pair(self.v+z.v,self.d+z.d) if isinstance(z,Pair) else Pair(self.v+z,self.d)
    __radd__=__add__
    def __neg__(self):return Pair(-self.v,-self.d)
    def __sub__(self,z):return self+(-z)
    def __rsub__(self,z):return -self+z
    def __mul__(self,z):
        if isinstance(z,Pair):return Pair(self.v*z.v,self.d*z.v+self.v*z.d)
        return Pair(self.v*z,self.d*z)
    __rmul__=__mul__
    def __truediv__(self,z):
        if isinstance(z,Pair):return Pair(self.v/z.v,(self.d*z.v-self.v*z.d)/(z.v*z.v))
        return Pair(self.v/z,self.d/z)
    def __rtruediv__(self,z):return Pair(z)/self
    def __lt__(self,z):return self.v<val(z)
    def __le__(self,z):return self.v<=val(z)
    def __gt__(self,z):return self.v>val(z)
    def __ge__(self,z):return self.v>=val(z)
def val(z):return z.v if isinstance(z,Pair) else z
def tangent(z):return z.d if isinstance(z,Pair) else Q(0)

def decimal(z):return Decimal(z.numerator)/Decimal(z.denominator)

class Node:
    def __init__(self,s,p,i,weight):
        self.i=i
        self.p=p
        self.w=weight
        self.children={}
        self.D=s.D(p)
    def walk(self):
        for n in self.children.values():
            yield n
            yield from n.walk()

class Tree:
    """Root offer and literal indifference positions. Full recursion."""
    def __init__(self,r,a,y,K):
        self.r,self.a,self.y,self.K=r,a,y,K
        m=len(a)-1
        self.m=m
        self.P=[Q(1)]
        for i in range(1,m+1):self.P.append(self.P[-1]*(1-a[i]))
        self.B=1/self.P[-1]
        self.C=(1+r)*self.B
        self.Z=sum(a[i]*y[i] for i in range(1,m+1))
        self.d=self.C-1-r-self.Z
        self.b=[1+r]+[self.P[i]*y[i] for i in range(1,m+1)]
        assert all(self.b[i]>self.b[i+1] for i in range(m))
        self.root=self.recurse(Q(0),m+1,Q(1))
        self.F=self.root.value-self.C
    def D(self,p):
        # Compute first-best from the actual cost gaps including zero.
        return self.b[0]-p+sum(self.a[j]*(self.b[j]-p)/self.P[j]
                                  for j in range(1,self.m+1) if self.b[j]>p)
    def recurse(self,p,idx,w):
        node=Node(self,p,idx,w)
        raw=Q(0)
        profit=[(gap-p)/P for gap,P in zip(self.b,self.P)]
        for i in range(1,idx):
            if profit[i]<=0:
                # Some costs coincide with the chosen threshold.
                assert val(profit[i]) or tangent(profit[i])==0
                continue
            target=max(profit[i:])
            j=max(j for j in range(i) if profit[j]>=target)
            pp=p+self.P[j]*target
            assert pp>p and pp>self.b[i] and pp<=self.b[j]
            g=self.a[i]*profit[i]
            child=self.recurse(pp,i,w*g/self.D(pp))
            node.children[i]=child
            raw+=g*child.value
        node.value=raw if idx>self.m else self.K+(raw-self.d)/node.D
        return node
    @cached_property
    def nodes(self):return list(self.root.walk())

def prefix_score(s,i,t,full=False):
    """Alternative triangular recursion in the coordinates of FRONT."""
    q=s.r+sum(s.a[1:i+1])
    u=-s.d
    for j in range(1,i+1):
        l=1-(1-t)*s.P[i]/s.P[j]
        u+=s.a[j]*l*prefix_score(s,j-1,s.a[j]*(1-l))
    return u if full else s.K+u/(q+t)

def weights(s,j):
    return sum(n.w for n in s.nodes if n.i>j)

def check(r,a,y,j,K):
    s=Tree(r,a,y,K)
    H=weights(s,0)
    h=1+H
    u=a[1]
    R=r+u
    d=s.d
    G=sum(n.w*n.D for n in s.nodes)
    B=s.B
    assert s.F==K*G-d*H-s.C
    assert sum(n.w*(1+r-n.p) for n in s.nodes)==s.Z
    assert sum(n.w*(1-n.p) for n in s.nodes)==s.Z-r*H
    e1=s.Z-u-R*weights(s,1)
    def parents(k):return [s.root]+[n for n in s.nodes if n.i>k]
    def ell(n,k):return 1-n.p/s.P[k]
    T0=B*h
    assert 1+e1==sum(n.w*ell(n,1) for n in parents(1))
    # F7 and F9 are stationarity equations only at an optimum.
    # For random data compare their residuals with literal derivatives.
    t=Pair(0,1)
    v7=Tree(r+t,a,y,K).F
    assert v7.v==s.F
    d7=sum(n.w*(K-n.value) for n in s.nodes)+H-T0
    assert v7.d==d7
    v9=Tree(r-t,a[:1]+[u+t]+a[2:],y,K).F
    assert v9.v==s.F
    d9=K*(1+e1)-R*T0/(1-u)-d*R*sum(n.w*ell(n,1)/(R-u*ell(n,1))**2 for n in parents(1))
    assert v9.d==d9
    # F12, all later profits varied together
    v12=Tree(r,a,y[:j+1]+[z*(1+t) for z in y[j+1:]],K).F
    assert v12.v==s.F
    L=sum(a[i]*y[i] for i in range(j+1,len(a)))
    score=sum(a[i]*y[i]*s.root.children[i].value for i in range(j+1,len(a)))
    x=r+sum(a[1:j+1])
    d12=score+L*H
    for n in parents(j)[1:]:
        l=ell(n,j)
        U=prefix_score(s,j,l+t,True)
        d12-=n.w*((1+x)*(K-n.value)+val(U)+(1-l)*tangent(U))
    assert v12.d==d12
    # F13 and F14, first downward step
    v13=Tree(r,a,y[:1]+[1-t]*j+y[j+1:],K).F
    assert v13.v==s.F
    d13=0
    for i in range(1,j+1):
        var=-prefix_score(s,i-1,0)-H
        for n in parents(i):
            l=ell(n,i)
            N=prefix_score(s,i-1,a[i]*(1-l)+t)
            var+=n.w*l*N.d
            if n is not s.root:var-=n.w*(K-n.value+N.v)
        if i==1:
            rhs=K*(1+u-r-s.Z+(2+u)*e1)+h*d-2*R*T0/(1-u)
            assert R*var==rhs-R*d7-(1+u)*d9
        d13+=a[i]*var
    assert v13.d==d13
    # I7 before the logarithm, and I9 with the actual sum of hazards.
    A=sum(a)
    eta=1-s.Z/A
    prod=Q(1)
    for n in s.root.children.values():prod*=1+n.w
    assert prod>=1+s.Z/(r+eta)
    assert G-s.Z<=s.Z*(s.Z-r*H)
    with localcontext() as ctx:
        ctx.prec=60
        I=decimal(s.Z**2-2*r*s.Z)+decimal(2*r*r)*decimal(1+s.Z/r).ln()
        bound=decimal(Q(s.m-1,s.m))*I/4+decimal(s.Z*eta*Q(s.m+1,2*s.m))
        assert bound>decimal(G-s.Z)
    # I10 before replacing the new child by its uniform lower bound.
    q=r/4
    tree=Tree(r-q,a[:1]+[q]+a[1:],y[:1]+[Q(1)]+y[1:],K)
    shift=B*r*q/(1-q)
    exact=s.F-h*shift
    for n in [s.root]+s.nodes:
        l=1-n.p
        exact+=q*n.w*l*(K-(d+shift)/(r-q*l))
    assert exact==tree.F
    # I12 before bounding the score of the child of an appended rank.
    q=Q(1,25)
    Y=y[-1]*Q(49,50)
    tree=Tree(r,a+[q],y+[Y],K)
    node=tree.root.children[s.m+1]
    shift=s.C*q/(1-q)
    assert node.D==1+r+s.Z-Y
    assert tree.F==s.F-shift-(shift-Y*q)*H+Y*q*node.value
    return len(s.nodes),sum(n.p==s.b[n.i-1] for n in s.nodes)

def main():
    random=Random(701239)
    ntrees=ns=nb=up=skips=0
    for m in range(3,8):
        for j in range(1,m):
            for tag in range(3):
                r=Q(random.randrange(80,145),1000)
                a=[Q(0)]+[Q(random.randrange(43,95),1000) for i in range(m)]
                K=Q(random.randrange(42,50),10)
                y=[Q(0)]+[Q(1)]*j
                for i in range(j+1,m+1):
                    gap=3 if tag==0 else random.randrange(2,25)
                    y.append(Q(1000-gap,1000))
                up+=sum(a0<b0 for a0,b0 in zip(y[j:],y[j+1:]))
                skips+=sum(any(v>=u for v in y[i+1:]) for i,u in enumerate(y) if i>j)
                nn,bb=check(r,a,y,j,K)
                ntrees+=1
                ns+=nn
                nb+=bb
    assert up>0 and skips>0
    print('PASS exact F1 F7 F9 F12 F13 F14 I7 I10 I12, decimal I9')
    print('trees',ntrees,'nonroot nodes',ns,'predecessor contacts',nb,
          'rises',up,'ties or later higher offers',skips)

if __name__=='__main__':main()

