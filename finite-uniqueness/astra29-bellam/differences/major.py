"""Tail certificates for all inverse step sizes, using positive majorants.
No floating-point sign tests. The coefficient file is produced by formal.cpp.
See ERROR.md for the meaning of the bounds."""
import sys
from decimal import (Decimal as D, getcontext, localcontext, ROUND_CEILING, ROUND_FLOOR,
                     InvalidOperation, DivisionByZero, Underflow, Overflow, FloatOperation)
from math import comb, factorial
from pathlib import Path
from fractions import Fraction as F

ctx=getcontext()
ctx.prec=60
ctx.rounding=ROUND_CEILING
for exc in (InvalidOperation,DivisionByZero,Overflow,Underflow,FloatOperation):ctx.traps[exc]=True
zero=D(0)
one=D(1)
def lower(a,b):
    with localcontext() as c:
        c.rounding=ROUND_FLOOR
        return D(a)-D(b)
def lowmul(a,b):
    with localcontext() as c:
        c.rounding=ROUND_FLOOR
        return D(a)*D(b)
def powu(x,n):
    assert n>=0 and x>=0
    a=one
    for _ in range(n):a*=x
    return a
def say(name,x):
    assert x>=0
    print(name,format(x,'.9E'))
def peak(x):
    return max(x[0].copy_abs(),x[1].copy_abs())
class P:
    """Nonnegative powers of s=h/hmax. Degrees >= cap are combined."""
    def __init__(self,v):
        self.v=v
    def __add__(self,b):
        if isinstance(b,P):
            return P([x+y for x,y in zip(self.v,b.v)])
        b=D(b)
        assert b>=0
        w=self.v[:];w[0]+=b
        return P(w)
    __radd__=__add__
    def __mul__(self,b):
        if isinstance(b,P):
            v=[zero]*(cap+1)
            for i,x in enumerate(self.v):
                if x:
                    for j,y in enumerate(b.v):
                        if y:v[min(cap,i+j)]+=x*y
            return P(v)
        b=D(b)
        assert b>=0
        return P([x*b for x in self.v])
    __rmul__=__mul__
    def __truediv__(self,b):
        assert b>0
        return P([x/b for x in self.v])
    def __pow__(self,n):
        out=mono(one)
        for j in range(n):out=out*self
        return out
    def tail(self,n=0):
        assert 0<=n<=cap
        return sum(self.v[n:],zero)
    def pos(self):
        return P([zero]+self.v[1:])
def mono(x,n=0):
    v=[zero]*(cap+1)
    assert x>=0
    v[min(cap,n)]=D(x)
    return P(v)
def major(data):
    assert len(data)<=cap
    v=[zero]*(cap+1)
    for i,item in enumerate(data):v[i]=peak(item)*powu(hmax,i)
    return P(v)
def load(path):
    global N,G,Dg,cap,base,bands,full,hmax,grid,J,h
    lines=iter(Path(path).read_text().splitlines())
    N,G,Dg,cells,depth,groups,J=map(int,next(lines).split())
    assert 1<=G<N and N+1<=Dg<=18 and J==N+2 and depth>=3*N+6
    assert groups>0 and cells%groups==0
    cap=N+2
    hmax=D('0.0004')
    h=mono(hmax,1)
    def row(name,n=N+1):
        key,*ls=next(lines).split()
        assert key==name and len(ls)==2*n
        res=[(D(x),D(y)) for x,y in zip(ls[::2],ls[1::2])]
        assert all(x.is_finite() and y.is_finite() and x<=y for x,y in res)
        return res
    base={a:row(a) for a in ['r','Q','d','K','ell','C','mass','c','nu']}
    bands=[]
    for i in range(groups+1):
        q=row('band'+str(i),1)[0]
        spec={}
        for k in range(J+1):
            for name in ['H','v','w','L']:spec[name,k]=row(name+str(k))
        spec['b',0]=row('b')
        bands.append((q,spec))
    grid,full=bands.pop(0)
    assert next(lines,None) is None
    print('formal series','N',N,'G',G,'D',Dg,'cells',cells,'jet depth',depth,'bands',groups,'h<=',hmax)
def sc(name):
    return major(base[name])
def rangeP(data):
    diff=major(data).tail(1)
    return lower(data[0][0],diff),data[0][1]+diff
def domain():
    r=rangeP(base['r']);q=rangeP(base['Q']);k=rangeP(base['K'])
    assert lower(base['r'][1][0],sum(peak(x)*powu(hmax,j-1) for j,x in enumerate(base['r']) if j>=2))>0
    assert base['Q'][1][1]+sum(peak(x)*powu(hmax,j-1) for j,x in enumerate(base['Q']) if j>=2)<0
    assert r[0]>D('.0665') and r[1]<D('.0695')
    assert lower(q[0],r[1])>D('.568') and q[1]-r[0]<D('.575')
    assert k[0]>D('4.025') and k[1]<D('4.041')
    assert sc('C').tail()<2 and sc('ell').tail()<D('.60')
    assert grid[0]>D('.0665') and grid[1]<D('.65')
    v=rangeP(full['v',0]);b=rangeP(full['b',0]);vp=rangeP(full['v',1])
    print('density bounds',v,'derivative upper',vp[1])
    assert v[0]>D('1.3') and v[1]<4 and vp[1]<0
    assert b[0]>D('.2') and b[1]<D('.8')
    print('PASS inward endpoints, ordered widths, and solver domain except for count normalization')
def der(f,key,k):
    return major(f[key,k])
def shift(f,key,a,n,j=0,kind='plain'):
    # Taylor through n in the shift, then an ordinary Taylor remainder.
    # kind=mean for (1/a) integral, diff for the divided first difference.
    p=mono(0)
    for u in range(n+2):
        data=f if u<=n else full
        t=u+(kind=='diff')
        z=der(data,key,t+j)*comb(t+j,j)
        if kind=='mean':z=z/(u+1)
        p=p+(a**u)*z
    return p
def geometric(delta,n):
    # Coefficients of 1/(1-x), x[0]=0.
    assert not delta.v[0] and delta.tail()<1
    return sum((delta**i for i in range(n+1)),mono(0))+(delta**(n+1))/lower(1,delta.tail())
def momentumEnd(x):
    t=sc(x).pos()
    return (sc('c')*shift(full,'H',t,G)
            +shift(full,'L',t,G)*shift(full,'w',t,G,j=1)
            +h*sc('nu')*shift(full,'v',t,G))
def moving(key):
    return sum((d*shift(full,key,d,N,kind='mean') for d in [sc('r').pos(),sc('Q').pos()]),mono(0))
def invert_mesh():
    norm=moving('v').tail(N+1)
    assert norm<D('.001') # 0.2< beta <=1.001/1.3<0.8
    # Lower derivative of the Taylor approximation with respect to beta=a/h.
    amax=D('.8')*hmax
    slope=lower(rangeP(full['v',0])[0],
                 sum(powu(amax,j)*der(full,'v',j).tail() for j in range(1,N+1)))
    assert slope>1
    delta=zero
    rest=D('.8')*powu(amax,N+1)*der(full,'v',N+1).tail()/(N+2)
    for _,f in bands:
        b=der(f,'b',0)
        residual=(b*shift(f,'v',h*b,N,kind='mean')).tail(N+1)
        delta=max(delta,(norm+rest+residual)/slope)
    say('density integral error',norm)
    say('scaled width correction',delta)
    assert delta<D('.001')
    return mono(delta,N+1)

def norm_series(q,a):
    """Majorants for (B-I)/a, B_a and B_q/a. For j>D only the
    second branch contributes, with the geometric coefficient bound."""
    p=u=v=mono(0)
    y=2/q
    x=y*a.tail()
    assert x<D('.1')
    for j in range(1,Dg+1):
        second=powu(y,j)/2
        term=(a**(j-1))*(2**j*comb(Dg,j)+second)
        p=p+term
        u=u+j*term
        v=v+(a**(j-1))*(j*second/q)
    t=(a**Dg)*(powu(y,Dg+1)/2)
    d=lower(1,x)
    return p+t/d,u+(Dg+1)*t/d/d,v+(Dg+1)*t/d/d/q

def local(band,db):
    (q,_),f=band
    a=h*(der(f,'b',0)+db)
    p,u,t=norm_series(q,a)
    w=der(f,'w',0)
    w1=der(f,'w',1)
    K=sc('K')
    inva=geometric(a,N)
    # Scaled one-step defects, after division by the step length.
    rw=(shift(f,'w',a,N,kind='diff')+p*w+K).tail(N+1)
    logseries=sum((a**i/(i+1) for i in range(N+1)),mono(0))+(a**(N+1))/(N+2)/lower(1,a.tail())
    rh=(shift(f,'H',a,N,kind='mean')+logseries).tail(N+1)
    ls=shift(f,'L',a,G+1)
    ld=shift(f,'L',a,G,kind='diff')
    rl=(ld+p*ls).tail(G+1)
    # U vanishes through G+1, V divided by a through G.
    Snext=(sc('c')*shift(f,'H',a,G+1)+ls*shift(f,'w',a,G+1,j=1)
           +h*sc('nu')*shift(f,'v',a,G+1))
    ru=(sc('c')*inva+ls*(u*w+K)+Snext).tail(G+2)
    Sd=(sc('c')*shift(f,'H',a,G,kind='diff')+ld*w1+ls*shift(f,'w',a,G,j=1,kind='diff')
        +h*sc('nu')*shift(f,'v',a,G,kind='diff'))
    rv=(Sd+ls*t*w).tail(G+1)
    return rw,rh,rl,ru,rv

def boundary():
    r=sc('r').pos()
    q=sc('Q').pos()
    # d, Q are polynomials of degree <=N, w(r) and w(Q) are moving.
    wi=shift(full,'w',r,N).tail(N+1)
    we=shift(full,'w',q,N).tail(N+1)
    le=shift(full,'L',q,G).tail(G+1)
    li=shift(full,'L',r,G).tail(G+1)
    si=(sc('c')*geometric(r,G)+momentumEnd('r')).tail(G+1)
    se=momentumEnd('Q').tail(G+1)
    lx=sc('ell').pos()
    ex=sum((lx**i/factorial(i) for i in range(N+1)),mono(0))
    ex=ex+(lx**(N+1))/factorial(N+1)/lower(1,lx.tail())
    # exp(ell[0]) <= 2 since ell[0] < .6.
    C=(2*(1+sc('r'))*ex).tail(N+1)
    c=(sc('C')*sc('mass')).tail(G+1)
    return wi,we,li,le,si,se,C,c

def interlace(E,value):
    # Simple rational hypotheses used in INTERLACE.md.
    def interval(label,x,a,b,partial=False):
        if partial:
            rem=sum(peak(t)*i*powu(hmax,i-1) for i,t in enumerate(x) if i>=2)
            l,w=lower(x[1][0],rem),x[1][1]+rem
        else:l,w=rangeP(x)
        assert D(a)<l and w<D(b)
        print('PASS bound',label,a,b)
    interval("r_h",base['r'],'.144','.146',True)
    interval("Q_h",base['Q'],'-.345','-.343',True)
    interval("v",full['v',0],'1.39','3.39')
    interval("v_h",full['v',0],'.76','7.6',True)
    interval("v_q",full['v',1],'-38','0')
    interval("H",full['H',0],'.999','1.001')
    interval("H_h",full['H',0],'.14','.36',True)
    assert F(E)<F('1.2e-25') and F(value)<F('8e-27')
    assert min(N+1,2*G+1)>=12
    print('PASS uniform hypotheses for comparisons of successive m')

def accuracy():
    domain()
    db=invert_mesh()
    loc=[local(band,db) for band in bands]
    rw,rh,rl,ru,rv=map(max,zip(*loc))
    for k,x in zip(['R_w','R_H','R_lambda','U','V/a'],[rw,rh,rl,ru,rv]):say(k,x)
    wi,we,li,le,si,se,bc,cc=boundary()
    for k,x in zip(['w_init','w_end','lambda_init','lambda_end','S_init','S_end','C_end','c_end'],
                   [wi,we,li,le,si,se,bc,cc]):say(k,x)
    Ar=D('.575');r0=D('.0665');B=D('.8')*hmax
    # All bounds from this point are coefficients multiplying
    # s^(N+1) (values and w) or s^(G+1) (gradients and adjoints).
    eh=moving('H').tail(N+1)+Ar*rh
    assert eh<D('.01')
    eC=bc+3*eh # (1+r) exp(ell+eh) < 3
    assert eC<D('.01')
    ew=10*(wi+eC+Ar*rw)
    el=10*(le+Ar*rl)
    ec=cc+10*eC+sc('C').tail()*(li+el)
    say('product C',eC)
    say('row error',ew)
    say('adjoint error',el)
    say('coefficient c',ec)
    Kw=sc('K').tail()
    W=der(full,'w',0).tail()
    diff=el*W+10*ew
    # Sum a/q^2=(1+a/q)*(1/q-1/(q+a)) over any suffix.
    tel=Ar*rv+(1+B/r0)*diff/r0
    Ba=2*Dg+(1+2*Dg*B)/r0+2*B/r0/r0
    # U is needed only in a width derivative. Its s^(G+2)
    # coefficient here is relaxed to s^(G+1).
    grad=si+se+li+el+ec/lower(1,B)+tel+ru+Kw*el+Ba*diff
    value=ew+we
    # Exact polynomial-to-tree comparison. Radius 2^-20 * s.
    trunc=4096*powu(B/r0+one/16384,Dg)
    assert Dg>=N+1 and Dg-1>=G+1
    say('polynomial comparison',trunc)
    value+=trunc
    grad+=(2**20)*trunc
    E=(1+one/hmax)*powu(grad+value,2)
    error=8*(value+2*E)
    say('T',value)
    say('each partial of T',grad)
    say('squared gradient E',E)
    say('odds error',error)
    assert rh<D('1e-29')
    interlace(E,value)
    return error,min(N+1,2*G+1)


class Box:
    """Rational interval for the signed part of the proof."""
    def __init__(self,a=0,b=None):
        self.l=F(a)
        self.h=self.l if b is None else F(b)
        assert self.l<=self.h
    def __add__(self,x):
        if not isinstance(x,Box):x=Box(x)
        return Box(self.l+x.l,self.h+x.h)
    __radd__=__add__
    def __neg__(self):return Box(-self.h,-self.l)
    def __mul__(self,x):
        if not isinstance(x,Box):x=Box(x)
        choices=[a*b for a in [self.l,self.h] for b in [x.l,x.h]]
        return Box(min(choices),max(choices))
    __rmul__=__mul__
    def inv(self):
        assert self.l>0
        return Box(1/self.h,1/self.l)
    def mag(self):return max(abs(self.l),abs(self.h))
    def display(self,places=23):
        scale=10**places
        def fmt(x):
            q,r=divmod(abs(x),scale)
            return ('-' if x<0 else '')+str(q)+'.'+str(r).zfill(places)
        return '['+fmt(self.l*scale//1)+','+fmt(-((-self.h*scale)//1))+']'
    def meets(self,x):
        return self.l<=x.h and self.h>=x.l

def signs(error,L,verbose=True):
    H=F(hmax)
    assert H==F(1,2500)
    K=[Box(*z) for z in base['K']]
    U=[(1+K[0]).inv()]
    for i in range(1,N+1):
        U.append(-U[0]*sum((K[j]*U[i-j] for j in range(1,i+1)),Box()))
    gamma=[1+-U[0]]+[-z for z in U[1:]]
    err=F(error)
    gamma_err=err/25+sum(x.mag()*y.mag()*H**(i+j)
      for i,x in enumerate(K) for j,y in enumerate(U) if i+j>N)/5
    assert L<=N+1
    assert err<F('2e-24') and gamma_err<F('8e-26')
    if verbose:
        for n in range(N+1):print('coeff',n,'K',K[n].display(),'gamma',gamma[n].display())
        print('tail power',L,'at 1/2500','K',Box(err).display(37),'gamma',Box(gamma_err).display(37))
    rows=[]
    for label,z,E in [('K',K,err),('gamma',gamma,gamma_err)]:
        count=0
        for j in range(1,L):
            leading=factorial(j)*z[1].l/(1+j*H)**(j+1)
            rest=sum(x.mag()*H**(i-1)*factorial(i+j-1)/factorial(i-1) for i,x in enumerate(z) if i>=2)
            safety=leading-rest-2**j*E/H**(j+1)
            if safety<=0:break
            if verbose:print('PASS',label,'order',j,'scaled lower',Box(safety).display(10))
            count=j
        print('certified',label,'orders 1..',count,'all m>=2500')
        rows.append((label,z,E,count))
    return rows

def overlap(rows,L,path):
    # This is a consistency test, not an input to the expansion.
    import csv
    with Path(path).open(newline='') as fp:
        r=csv.reader(fp)
        assert next(r)==['k','m','gamma_lower','gamma_upper','K_lower','K_upper']
        num=0
        table={'gamma':[],'K':[]}
        expected=7
        for k,m,a,b,c,d in r:
            m=int(m)
            assert m+1==int(k) and m==expected
            expected+=1
            for label,x,y in [('gamma',a,b),('K',c,d)]:
                if m<=2505:table[label].append(Box(x,y))
            if m<2500:continue
            assert m==2500+num
            for label,z,e,count in rows:
                v=Box()
                for x in z[::-1]:v=x+v*F(1,m)
                rad=e*(1/(m*F(hmax)))**L
                w=Box(c,d) if label=='K' else Box(a,b)
                assert (v+Box(-rad,rad)).meets(w),(m,label)
            num+=1
    for label,t in table.items():
        assert len(t)==2499
        for j in range(1,7):
            t=[x+-y for x,y in zip(t,t[1:])]
            lowerbound=min(z.l for z in t[:2493])
            assert lowerbound>0 and len(t)>=2493
            print('PASS finite',label,'order',j,'m=7..2499 minimum lower',Box(lowerbound).display(33))
    assert num==1501
    print('PASS rational comparison on all',num,'rows m=2500..4000, both quantities')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    load(sys.argv[1])
    error,L=accuracy()
    rows=signs(error,L)
    if len(sys.argv)>2:overlap(rows,L,sys.argv[2])
    assert min(z[-1] for z in rows)>=6
    print('PASS alternating differences through order six for all m >= 2500')
    if len(sys.argv)>2:print('PASS orders 1..6 on both sequences for all k >= 8')
