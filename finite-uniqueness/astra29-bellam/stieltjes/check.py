"""Rational regression for the partial fractions and for the change of coordinates.
Run without -O. No certificate files, third-party libraries, or C++ required.
"""
from fractions import Fraction as Q
from math import prod
from random import Random
from dataclasses import dataclass

@dataclass(frozen=True)
class Jet:
    x: Q
    d: Q=Q(0)
    e: Q=Q(0)
    @staticmethod
    def cast(t):
        return t if isinstance(t,Jet) else Jet(Q(t))
    def __add__(self,t):
        t=self.cast(t)
        return Jet(self.x+t.x,self.d+t.d,self.e+t.e)
    __radd__=__add__
    def __neg__(self):
        return Jet(-self.x,-self.d,-self.e)
    def __sub__(self,t):
        return self+-t
    def __rsub__(self,t):
        return t+-self
    def __mul__(self,t):
        t=self.cast(t)
        return Jet(self.x*t.x,self.x*t.d+self.d*t.x,
                   self.x*t.e+2*self.d*t.d+self.e*t.x)
    __rmul__=__mul__
    def __rtruediv__(self,t):
        return self.cast(t)*self.inverse()
    def __truediv__(self,t):
        return self*self.cast(t).inverse()
    def inverse(self):
        x,d,e=self.x,self.d,self.e
        return Jet(1/x,-d/x**2,(2*d*d-x*e)/x**3)

def actual(a,t,r):
    """Original two-branch row recursion, with either argument allowed to be a jet."""
    if not a:return Q(1),Q(0)
    b=a[-1]
    x=b*(1-t)
    m,g=actual(a[:-1],t+x,r)
    u,w=actual(a[:-1],x,r)
    den=r+sum(a[:-1])+x
    return m+b*t*u/den,g+b*t*(1+w/den)

def laws(a,t):
    """Construct normalized pole laws by summing over the first deviation
    (not the two-branch recursion). Atoms carry a pair of rational masses.
    """
    V=sum(a)+t
    M={V:[Q(1),Q(0)]}
    surv=Q(1)-t
    for i in reversed(range(len(a))):
        b=a[i]
        y=b*surv
        c=b-y
        surv*=1-b
        if not c:continue
        M[V][1]+=c
        for z,uv in laws(a[:i],y).items():
            assert 0<=z<V
            cur=M.setdefault(z,[Q(0),Q(0)])
            for j,d in enumerate(uv):
                w=c*d/(V-z)
                M[V][j]-=w
                cur[j]+=w
    assert all(u>0 and v>=0 for u,v in M.values())
    assert sum(u for u,v in M.values())==1
    assert sum(z*u for z,(u,v) in M.items())==1-surv
    assert sum(v for u,v in M.values())==V-1+surv
    return M

def measure(a):
    M={}
    for i,b in enumerate(a):
        for z,(u,w) in laws(a[:i],Q(0)).items():
            if z in M:
                assert M[z][0]*w==M[z][1]*u
            cur=M.setdefault(z,[Q(0),Q(0)])
            cur[0]+=b*u
            cur[1]+=b*w
    return M

def ratio(a,x):
    v=Q(0)
    if x==0:return Q(0)
    for i,b in enumerate(a):
        if x<=v+b:
            m,g=actual(a[:i],x-v,-x)
            assert m>0 and g>=0
            return g/m
        v+=b
    raise AssertionError

def jetrow(a,X,y,move_X=False):
    if move_X:X=Jet(X,Q(1))
    else:y=Jet(y,Q(1))
    return list(map(Jet.cast,actual(a,(X-sum(a))*y,-X)))

def differential(a,X,y,ordered):
    prev=a[:-1]; b=a[-1]; v=sum(prev)
    h=b/(X-v); s=h+(1-b)*(1-h)*y; z=h-b*(1-h)*y
    assert 0<=z<s<1
    fs,fz,fn=(jetrow(a0,X,y0) for a0,y0 in [(prev,s),(prev,z),(a,y)])
    xs,xz,xn=(jetrow(a0,X,y0,True) for a0,y0 in [(prev,s),(prev,z),(a,y)])
    for e in (0,1):
        f,g,n=fs[e],fz[e],fn[e]
        A=1+b*y
        assert n.x==f.x-b*y/A*g.x+e*b*(X-v-b)*y
        assert n.d==(1-b)*(1-h)*f.d-b/A**2*(g.x-b*y*(1-z)*g.d)+e*b*(X-v-b)
        assert n.e==(1-b)**2*(1-h)**2*f.e-b*b*(1-h)**2*b*y/A*g.e+2*b*b/A**3*(g.x+(1-z)*g.d)
        # (S10) multiplied by 1-y, including the boundary.
        assert xn[e].d==xs[e].d-b*y/A*xz[e].d-b/(X-v)**2*((1-y)*f.d+b*y*(f.d-g.d))+e*b*y
        assert n.x>0 and n.x+(1-y)*n.d>=0
        if not e:assert n.d<=0
        if ordered:
            if e:
                assert n.x+(1-y)*n.d<=X*X/2
                assert abs(n.e)<=(X-sum(a))**2*X*X*sum(w*w/(X-sum(a[:j+1]))**2 for j,w in enumerate(a))
            else:
                assert 0<=n.e<=2*sum(c*c for c in a)
                assert prod(1-c for c in a)<=n.x+(1-y)*n.d<=1
    if y==1 and ordered:
        assert xn[0].d<=0
        # 2/(3 sqrt(3)) < 2/5
        assert xn[1].d>=b*(1-Q(2,5)*X*X)>0

def check(a,ordered):
    A=sum(a);P=prod(1-b for b in a)
    if ordered:
        assert list(a)==sorted(a) and a[-1]*sum(w*w for w in a)<=P and A<=Q(3,2)
    mu=measure(a)
    assert mu[0]==[a[0],0]
    assert max(mu)==A-a[-1]
    assert sum(u for u,w in mu.values())==A
    assert sum(x*u for x,(u,w) in mu.items())==A-1+P
    assert sum(w for u,w in mu.values())==(A*A-sum(b*b for b in a))/2-A+1-P
    oldr=Q(0)
    for x in sorted(mu):
        u,w=mu[x]
        q=ratio(a,x)
        assert q*u==w
        if ordered:
            assert q>=oldr
            if x>a[0]:assert q>oldr
        oldr=q
    for j in range(1,len(a)):
        X=sum(a[:j])+Q(3,5)*a[j]
        for y in (Q(1,7),Q(1)):
            differential(a[:j],X,y,ordered)
    for r in [Q(1,80),Q(2,9),Q(80)]:
        R=Jet(r,Q(1))
        w=[sum(u/(r+x)**j for x,(u,h) in mu.items()) for j in range(1,4)]
        v=[sum(h/(r+x)**j for x,(u,h) in mu.items()) for j in range(1,4)]
        M,G=actual(a,Q(1),R)
        G=Jet.cast(G)
        H=Jet.cast(M)-1
        assert H==Jet(w[0],-w[1],2*w[2]) and G==Jet(A+v[0],-v[1],2*v[2])
        C=(1+R)/P
        N=C+(C-1-R-A)*H
        K=N/G
        if ordered:
            b=w[2]/w[1]; c=v[1]/G.x
            assert 0<=c<=b
            for k in [0,Q(109,25),K.x]:
                T=N-k*G
                assert T.e+2*b*T.d>=2*b/P
                if k==K.x:
                    assert T.x==0 and T.d==G.x*K.d
                    assert T.e==G.x*K.e+2*G.d*K.d
            assert K.e+2*(b-c)*K.d>=2*b/(P*G.x)
    return len(mu)

def main():
    if not __debug__:raise ValueError('assertions required')
    gen=Random(32461430)
    for ordered in (False,True):
        count=atoms=deriv=0
        for n in range(1,8):
            for run in range(6):
                if ordered:
                    a=sorted(Q(gen.randrange(1,17),100) for _ in range(n))
                    if run==0:a=[Q(1,7)]*n
                else:
                    a=[Q(gen.randrange(1,100),100) for _ in range(n)]
                    if run==0:a=[Q(99,100),Q(1,1000),Q(999,1000),Q(1,10000),Q(1,2),Q(1,9),Q(1,3)][:n]
                atoms+=check(a,ordered)
                count+=1;deriv+=2*(n-1)
        print('PASS', 'ordered' if ordered else 'arbitrary', 'systems',count,
              'root pole ratios',atoms,'row jets',deriv,'root jets',3*count)
if __name__=='__main__':main()

