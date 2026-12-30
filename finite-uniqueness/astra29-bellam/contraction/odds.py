"""Evaluate the odds on interval staircases, without listing any buyer types."""
from pathlib import Path
import csv,sys
from fractions import Fraction as F
from math import comb
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from small.refine import S, B, U, Z

def power(a,D):
    z=[U]
    for _ in range(D):z.append(z[-1]*a)
    return z

def scale(a,n):
    assert n>=0
    return B(a.l*n,a.h*n)

def moments(r,a,D):
    assert D>=1 and a
    x=[r]
    P=U
    for v in a:
        assert 0<v.l<=v.h<S
        x.append(x[-1]+v)
        P=P*(U-v)
    M=[Z]*(D+1)
    G=Z
    for i in range(len(a)-1,-1,-1):
        v=a[i]
        delta=v/x[i+1]
        G=G+v*(U+M[1])
        X=[Z]*(D+1)
        for j in range(D-1,-1,-1):X[j]=delta*(M[j+1]+X[j+1])
        b,c=power(v,D),power(U-v,D)
        L=[Z]*(D+1)
        C=[s*t for s,t in zip(c,M)]
        for n in range(D+1):
            for j in range(n+1):
                y=b[n]*X[j]
                if j%2:y=-y
                L[n]=L[n]+scale(b[n-j]*C[j]+y,comb(n,j))
        L[0]=L[0]+v/x[i]
        M=L
        # q+t is propagated exactly. Check it at every step.
        u=x[i]*(U+M[0])+M[1]-x[-1]
        assert u.l<=0<=u.h
    d=(U+r)/P-U-x[-1]
    assert d.l>0
    return (U+x[-1]+d*(U+M[0]))/G

def factor(r,a):
    p=U
    for v in a[1:-1]:p=p*(U-v)
    return a[0]/(r+a[0])*(U-p)

def box(lo,hi):
    assert lo<=hi
    return B((lo*S)//1,-((-hi*S)//1))

def digits(n,upper=False):
    t=n*10**49
    k=-(-t//S) if upper else t//S
    return str(k//10**49)+'.'+str(k%10**49).zfill(49)
def render(x):return '['+digits(x.l)+','+digits(x.h,True)+']'

def example():
    d={}
    with (root/'pair13/coordinates.csv').open() as fp:
        for row in csv.DictReader(fp):
            l,h=F(row['lower']),F(row['upper'])
            assert 0<l<=h and h-l<=F(2,10**48)
            d[row['coordinate']]=box(l,h)
    r=d['r']
    a=[d['a'+str(i)] for i in range(1,13)]
    rho=factor(r,a)
    assert 0<rho.l<=rho.h and 10*rho.h<S
    print('k=13 m=12 rho',render(rho))
    last=None
    acc={'K':d['K'],'gamma':d['gamma']}
    for D in (1,2,6,12,24,36,48,52):
        left=moments(r,a,D)
        right=moments(r,a,D+1)
        correction=rho/(U-rho)*(right-left)
        bracket=B(right.l,right.h+correction.h)
        assert 0<bracket.l<=bracket.h
        # Monotone change from odds to the welfare fraction.
        gamma=B((B(bracket.l)/(U+B(bracket.l))).l,
                (B(bracket.h)/(U+B(bracket.h))).h)
        for key,val in [('K',bracket),('gamma',gamma)]:
            ref=acc[key]
            acc[key]=B(max(val.l,ref.l),min(val.h,ref.h))
            assert acc[key].l<=acc[key].h,key
        if D<=36:assert left.h<right.l<d['K'].l
        if last and D<=36:assert last.l<=gamma.l<=gamma.h<=last.h
        last=gamma
        order=0
        while (gamma.h-gamma.l)*10**(order+1)<S:order+=1
        print('D=%d,%d'%(D,D+1),'gamma',render(gamma),'width<1e-%d'%order)
    assert (gamma.h-gamma.l)*10**46<S
    k,g=acc['K'],acc['gamma']
    assert k.l*(S-g.h)<=g.h*S and k.h*(S-g.l)>=g.l*S
    print('PASS 8 pairs of consecutive degrees, all enclose a common value with the 48-place certificate')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    example()
