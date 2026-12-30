"""Rational polarization and elimination checks. No numerical linear algebra."""
from fractions import Fraction as R
from math import ceil,prod,floor
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from wide.direct import direct
from chain.normal import assemble,quad,sym
from chain.band import steps,energy


def loginterval(t,n=64):
    z=(t-1)/(t+1)
    assert 0<=z<1
    p=2*sum(z**(2*i+1)/(2*i+1) for i in range(n))
    return p,p+2*z**(2*n+1)/((2*n+1)*(1-z*z))


def basis(n):
    for i in range(n):
        for j in range(i+1):
            yield i,j,[R(int(k in (i,j))) for k in range(n)]


def full(N,cap,margin):
    """Build the dense polarization matrix and eliminate in forward order."""
    a=N['a']
    n=len(a)
    A=sym(n+2)
    for i,j,z in basis(n+2):
        L,eps,rho=z[-3:]
        e=z[:-3]+[eps]
        u=sum(a[i]*(e[i]-e[i-1])/(1-a[i]) for i in range(1,n))
        xi=e[0]-(1-a[0])*(L-u)/a[0]-rho
        w=[h-t for h,t in zip(e,[xi+rho]+e)]
        v=[t/(1-h) for h,t in zip(a,w)]
        assert sum(t*h for t,h in zip(v,a))==L and rho+xi+sum(w)==eps
        val=energy(N,cap,rho,xi,v)-margin*(rho**2+eps**2+sum(t*t for t in w))
        if i==j:A[i][i]=val
        else:A[i][j]=A[j][i]=val
    for i in range(n+2):
        for j in range(i):
            A[i][j]=A[j][i]=(A[i][j]-A[i][i]-A[j][j])/2
    piv=[]
    for j in range(n+2):
        d=A[j][j]
        assert d>0
        piv.append(d)
        for i in range(j+1,n+2):
            r=A[i][j]/d
            for k in range(j+1,n+2):
                A[i][k]-=r*A[j][k]
    return piv


def admissible(r,a):
    assert R(18,1000)<=r<=R(41,128) and a==sorted(a) and 0<a[0]<=a[-1]<=R(31,100)
    A=sum(a)
    assert A>=max(R(35,100),R(315,1000)+r/2,R(27,100)+73*r/100)
    P=prod(1-b for b in a)
    C=(1+r)/P
    assert C-1-r-A<=R(109,25)*r
    _,L=loginterval(1/P)
    assert L<=R(11,10) and L-A<=R(74,1000)
    return R(ceil(256*loginterval((r+A)/r)[1]),256)


def main():
    count=0
    for n in range(1,9):
        for K in (R(403,100),R(109,25)):
            r=R(n+1,32)
            a=[R((2*i+1)**2,3*(n+1)**3) for i in range(n)]
            if (n%2==0)==(K>R(41,10)):a.reverse()
            N=assemble(r,a,K)
            for i,j,z in basis(n+2):
                y=quad(N,z[0],z[1],z[2:])
                assert y==direct(r,a,K,z[0],z[1],z[2:]),(i,j,n)
                count+=1
    print('PASS exact original double sum vs split, n=1..8 polarizations',count,flush=True)
    pts=[(21,[20,20,24,25,27,30,33,36,38,45,52]),(29,[10,20,30,30,50,70,160]),
         (60,[1,5,40,75,280]),(145,[20,110,150,160,250]),
         (320,[20,60,90,110,110,120,130,140,150]),(320,[89]*11),
         (55,[170,190]),(84,[90,310]),(105,[30,31,49,98,111,114,115])]
    margin=R(1,10)
    checks=0
    smallest=R(100)
    for r0,h in pts:
        r,a=R(r0,1000),[R(t,1000) for t in h]
        cap=admissible(r,a)
        for K in (R(403,100),R(109,25)):
            N=assemble(r,a,K,with_cross=False)
            store=steps(N,cap,margin)
            assert len(store)==len(a)+2
            assert full(N,cap,margin)==store
            smallest=min(smallest,min(store))
            checks+=len(store)
    print('PASS exact lower bound with margin 1/10 vs dense, points',len(pts)*2,
          'pivots',checks,'minimum >=',str(floor(1000000*smallest))+'/1000000')


if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    main()
