"""Exact one-step identities in a sparse multivariate polynomial ring.
All coefficients are integers. A named inverse is a fresh indeterminate
until check() explicitly clears the corresponding denominator."""
from collections import defaultdict
from functools import reduce
from operator import mul

class P:
    def __init__(self,terms):
        if isinstance(terms,int):terms={():terms}
        if isinstance(terms,str):terms={(terms,):1}
        self.t={m:b for m,b in terms.items() if b}
    def __neg__(self):return P({m:-b for m,b in self.t.items()})
    def __add__(self,u):
        if isinstance(u,int):u=P(u)
        p=self.t.copy()
        for m,b in u.t.items():p[m]=p.get(m,0)+b
        return P(p)
    def __sub__(self,u):return self+(-u)
    def __rsub__(self,u):return u+(-self)
    __radd__=__add__
    def __mul__(self,u):
        if isinstance(u,int):return P({m:b*u for m,b in self.t.items()})
        p=defaultdict(int)
        for a,b in self.t.items():
            for x,y in u.t.items():p[tuple(sorted(a+x))]+=b*y
        return P(p)
    __rmul__=__mul__
    def __pow__(self,n):
        assert type(n) is int and n>=0
        return reduce(mul,[self]*n,P(1))
    def subst(self,r):
        v=defaultdict(int)
        for m,c in self.t.items():
            term=reduce(mul,(r.get(x,P(x)) for x in m),P(c))
            for key,b in term.t.items():v[key]+=b
        return P(v)
    def diff(self,r):
        v=defaultdict(int)
        for m,c in self.t.items():
            for i,x in enumerate(m):
                if x not in r:continue
                d=r[x]
                if isinstance(d,int):d=P(d)
                for key,b in d.t.items():v[tuple(sorted(m[:i]+m[i+1:]+key))]+=b*c
        return P(v)

def vars_(names):return tuple(P(x) for x in names.split())
def clear(z,x,b):
    deg=max((m.count(x) for m in z.t),default=0)
    if not deg:return z
    v=[{} for i in range(deg+1)]
    for m,c in z.t.items():
        v[m.count(x)][tuple(t for t in m if t!=x)]=c
    w=P(v[0])
    for i in range(1,deg+1):w=w*b+P(v[i])
    return w
def check(label,z,den):
    total=len(z.t)
    for x,b in den.items():z=clear(z,x,b)
    assert not z.t,(label,len(z.t),list(z.t.items())[:6])
    print("PASS",label,"raw terms",total,"after clearing denominators 0")

def local():
    q,a,t,k,iq,ix,iz=vars_('q a t K iq ix iz')
    eta,b=vars_('eta b')
    s=1-t;x=a*s;T=t+x;Z=q+a
    arg={'o':P(0),'x':x,'y':T,'a':a}
    inv={'o':iq,'x':ix,'a':iz}
    den={'iz':Z,'ix':q+x,'iq':q}
    def w(y,j=0):return P('w'+y+str(j))
    def c(y,j=0):return P('c'+y+str(j))
    def z(y):return P('z'+y)
    def M(y):return k+w(y)*inv[y]
    def Mp(y):return w(y)*(-inv[y]**2)+w(y,1)*inv[y]
    def F(y):return (1-arg[y])*w(y,1)+arg[y]*M('o')
    def Ft(y):return (1-arg[y])*w(y,2)-w(y,1)+M('o')
    def Fc(y):return (1-arg[y])*c(y,1)+arg[y]*c('o')*iq
    def F1(y):return -arg[y]*w('o')*iq**2+(1-arg[y])*Ft(y)+arg[y]*w('o',1)*iq
    # Derivations on the generators. The dynamic one is forward flow at fixed a,t.
    dt={'t':1,'ix':a*ix**2}
    da={'a':1,'ix':-s*ix**2,'iz':-iz**2}
    df={'q':1,'iq':-iq**2,'ix':-ix**2,'iz':-iz**2}
    at_zero={'t':0,'ix':iz}
    hom={'K':0}
    for y in arg:
        df['w'+y+'0']=F(y);df['w'+y+'1']=Ft(y)
        for j in range(2):
            name='w'+y+str(j)
            dt[name]=arg[y].diff(dt)*w(y,j+1)
            da[name]=arg[y].diff(da)*w(y,j+1)
            hom[name]=c(y,j)
            if y in ('x','y'):at_zero[name]=w('a',j)
    # Pullback of the two vector fields through the one-step recursion.
    S=w('y')+a*t*M('x')
    St=S.diff(dt)
    Fp=s*St+t*M('a')
    daS=S.diff(da);dfS=S.diff(df)
    X=daS-Fp # -a I
    Y=dfS-Fp # a^2 U
    def Bp(v):return s*v.diff(dt)+t*iz*v.subst(at_zero)
    def across(v,der):return v.diff(der)-Bp(v)
    def lin(v):return v('y')+a*t*ix*v('x')
    check("mixed derivatives",across(X,df)-across(Y,da),den)
    # Independent first and second differentiation of W(T)+at(K+W(x)/(q+x)).
    def first(y):return c(y)+eta*F(y)
    def second(y):return z(y)+2*eta*Fc(y)+eta**2*F1(y)
    def f1(y):return c(y,1)+eta*Ft(y)
    def moving(y):return first(y)+b*s*w(y,1)
    def accel(y):return second(y)+2*b*s*f1(y)+b**2*s**2*w(y,2)
    d=eta+b*s
    dp=eta+b
    dM=moving('x')*ix-d*w('x')*ix**2
    ddM=accel('x')*ix-2*d*moving('x')*ix**2+2*d**2*w('x')*ix**3
    dMp=(f1('x')+b*s*w('x',2))*ix-d*w('x',1)*ix**2-moving('x')*ix**2+2*d*w('x')*ix**3
    dS=moving('y')+b*t*M('x')+a*t*dM
    ddS=accel('y')+2*b*t*dM+a*t*ddM
    dSt=-b*w('y',1)+(1-a)*(f1('y')+b*s*w('y',2))+b*M('x')+a*dM-2*a*b*t*Mp('x')-a**2*t*dMp
    Fpt=s*St.diff(dt)-St+M('a')
    F1p=-t*w('a')*iz**2+s*Fpt+t*St.subst(at_zero)*iz
    theta=dS-dp*Fp
    theta_t=dSt-dp*Fpt
    theta0=first('a')+b*w('a',1)-dp*St.subst(at_zero)
    zeta=ddS-2*dp*(s*theta_t+t*theta0*iz)-dp**2*F1p
    rhs=lin(z)+b**2*across(X,da)+2*eta*b*across(Y,da)+eta**2*across(Y,df)
    rhs+=2*b*X.subst(hom)+2*eta*Y.subst(hom)
    check("moving first variation",theta-lin(c)-b*X-eta*Y,den)
    assert len(zeta.t)==len(rhs.t)>50
    print("PASS second derivative expanded monomials on each side",len(zeta.t))
    check("moving second variation",zeta-rhs,den)
    # Divided differences using independent jets of W. No assumptions on W.
    ia,it,is_=vars_('ia it is')
    e={**den,'ia':a,'it':t,'is':s}
    g0=(M('x')-M('o'))*ia*is_
    g1=(M('a')-M('x'))*ia*it
    Cr=(w('x')-w('o')-x*w('x',1))*ia**2*is_**2
    Cl=(w('x')+a*t*w('x',1)-w('a'))*ia**2*it**2
    I=s*(M('x')-w('y',1))-(1+a)*t*s*Mp('x')+t**2*g1
    U=(t**3*(g1+Cl)-s**2*t*(g0+Cr)+s*t*(k-x*g0))*ix-s**2*g0
    check("first column I",X+a*I,e)
    check("second column U",Y-a**2*U,e)
    R=(q+x)*w('x',1)-w('x')
    flow=q*k-(q*w('o',1)-w('o'))+q*(w('o',1)-w('x',1))+(q+x)*(1-x)*w('x',2)
    check("flow of R",R.diff(df)-flow,e)

def terminal():
    rho,ep,l,m,dr,de,P=vars_('rho ep l m d_r d_e P')
    r,Q,C,d,H,K,L,iq,ir,ix,i1=vars_('r Q C d H K L iq ir ix i1')
    S,U,Z,V,sq=vars_('S U Z V diagonal')
    # S=Z_Q(theta_m), Z=Z_Q(W_m), V=sum(lambda_i local_i)
    den={'iq':Q,'ir':r,'ix':1+r,'i1':1+Q}
    g=r*ix
    M=K-d*ir
    dl=C*(ep-g*rho+l)-ep
    dd=C*((ep-g*rho+l)**2-rho**2*ix**2+sq)
    raw=H*dd+L*(d*rho**2*ir**2-2*rho*dl*ir)-(H-L)*M*rho**2
    raw+=ep**2*(2*(K-Z)*i1-U*iq**2)+2*ep*S+V
    b=P*iq*i1
    dr=-C*g-r*M;de=C-1
    Tr=-C*H*g-L*C*ir;Te=C*H
    rr=C*H*(g**2-ix**2)+L*(d*ir**2+2*C*ix)-(H-L)*M
    re=-C*H*g-L*(C-1)*ir+b*dr
    ee=C*H+2*(K-Z)*i1-U*iq**2+2*b*de
    block=rr*rho**2+2*re*rho*ep+ee*ep**2+2*(Tr*rho+Te*ep)*l+C*H*l**2
    block+=2*ep*(S-b*(dr*rho+de*ep))+V+C*H*sq
    check("terminal matrix assembly",raw-block,den)

def adjacent():
    # Differentiate the actual two-step map at fixed incoming q,W,K.
    t,q,u,v,k,iv,iw,ix,il=vars_('t q u v K iv iw ix il')
    X,Y,N,Wt,Mx,My,Mz=vars_('X Y N Wt Mx My Mz')
    L,Cx,Cz,ex,ez,tau=vars_('L Cx Cz ex ez tau')
    s=1-t;Z=q+u;E=Z+v;delta=v-u
    x=u*(1-v)*s;y=u*(1-v*s);z=y+v*s;T=t+(u+v-u*v)*s
    l=z-x;B=u*(t+v*s);w=q+z;V=Z+v*s
    J=k+My-Mz
    den={'iv':V,'iw':w,'ix':q+x,'il':l}
    # Eliminate W(z)=(q+z)(M(z)-K) directly inside the second step.
    R=P('W_T')+B*Mx+v*t*(k+(w*(Mz-k)+u*v*s*My)*iv)
    diff={'u':1,'v':-1}
    diff.update({'iv':-iv**2*V.diff(diff),'W_T':Wt*T.diff(diff),
                 'Mx':X*x.diff(diff),'My':Y*y.diff(diff),'Mz':N*z.diff(diff)})
    f=t**2*Cz-s*(t+v*s)*Cx-s**2*L+t*s*iv*((1+v*t*iv)*J-v*(Y-t*N))
    g=t*(t-s)*L+s*(Mx-Wt-B*X-v*t*N+v*t*iv*(J-u*v*s*(Y-N))-t*(B*Cx+v*t*Cz))
    # The coefficient diff(Mz) also occurs when differentiating w.
    jet={'X':L+l*Cx,'N':L-l*Cz,'Mz':Mx+l*L}
    check("adjacent two-step derivative",(R.diff(diff)-delta*g+u*v*f).subst(jet),den)
    # tau = W'(z)-W'(T). It is used only as a nonnegative correction.
    ejet={'Cx':(L+ex)*ix,'Cz':(L+ez)*iw}
    adj={'Wt':Mx-k+w*L-l*ez-tau}
    for b,label in [(u,"u"),(Z,"Z")]:
        Bb=(v-b*(1+v*t*iv))*J+v*(b-u*v*s)*(Y-N)+b*v*s*N
        h=s*k+(t*(t-s)-s*(E+u*t)+b*s**2)*L+s*l*ez
        h+=s*(t+v*s)*(b-u*(l+t))*Cx+(s*v*t*(l-t)-b*t**2)*Cz+s*t*Bb*iv
        check("adjacent lower expression "+label,(g-b*f-s*tau-h).subst(adj).subst(jet),den)
        dz=-s*t*(q+2*u+v+u**2*(t+v*s)*ix)+(v*s)**2*t*iw
        db=dz+(Z-b)*(t**2*iw-s*(t+v*s)*ix-s**2)
        nb=s*k+s*(t+v*s)*(1-(u**2*t+Z-b)*ix)*ex
        nb+=(s*l-t**2+((v*s)**2*t+(Z-b)*t**2)*iw)*ez+s*t*Bb*iv
        check("adjacent coefficients "+label,h.subst(ejet)-db*L-nb,den)
        root={'t':1,'iw':P('iZ'),'ix':P('iq'),'iv':P('iZ')}
        check("root split "+label,(g-b*f).subst(ejet).subst(root)-(1-b*P('iZ'))*L+b*P('iZ')*ez,{'iZ':Z})
    # W[x,x,z] and W[x,z,z] from jets of W=(q+t)(M-K).
    slope=(w*(Mz-k)-(q+x)*(Mx-k))*il
    dL=(Mz-Mx)*il
    negx=((Mx-k)+(q+x)*X-slope)*il
    negz=(slope-(Mz-k)-w*N)*il
    check("divided difference at x",(X-dL)*il*(q+x)-dL-negx,den)
    check("divided difference at z",(dL-N)*il*w-dL-negz,den)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    local()
    terminal()
    adjacent()
