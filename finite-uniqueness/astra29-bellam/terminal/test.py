"""Exact checks for the one-stage row and the two constraints on Q and C."""
from fractions import Fraction as R
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from chain.normal import assemble,geom,Row,basis,dot,mat
from chain.test import admissible
from wide.direct import direct


def stages(r,a,K):
    n=len(a)
    P=[R(1)]
    for v in a:P.append(P[-1]*(1-v))
    obj=assemble(r,a,K)
    q=obj['q']
    d=obj['d']
    B=[basis(q,a,P,i) for i in range(n)]
    h=[a[i]/q[i] for i in range(n)]
    C=obj['C']
    M=K-d/r
    alpha=r/(1+r)

    def weight(i,j):
        v=a[i]*(1-P[j]/P[i+1])
        return v/(q[i+1]-v)**2

    out=d/r**2
    terms=[]
    for i,v in enumerate(a):
        p=q[i]
        Z=p+v
        b=1-v
        T=B[i]
        E=sum(weight(j,i) for j in range(i))
        out+=h[i]*(d*(1-P[i])/r**2-M*P[i]+
               (K*(p-r-1+P[i])/p-(1+d/p)*T.v-d*E)/(1+r))
        V=Row(K*(1+r-P[i])+d*T.v,K*P[i]+d*T.e,[(c*d,k) for c,k in T.poles])
        D=list(V.energy(p,v,d))
        D0=2*K+sum(h[j]*B[j].v for j in range(i+1))-V.v/p
        N=R(0)
        for j in range(i+1,n):
            u=P[j]/P[i+1]
            Vj=K*(1+r-P[j])+d*B[j].v
            D0+=h[j]*(B[j].v+Vj/q[j]-d*p*(1-u)/(p+v*u)**2+
                        d*sum(weight(k,j) for k in range(i+1,j))+v*v/b*V.deriv(1-b*u)[1])
            D=[x+h[j]*d*y for x,y in zip(D,geom(p,v,1-u)[2:])]
            N+=h[j]*u
        D=tuple(x+D0/b for x in D)
        ns=(P[i]*((1+p)/(p*Z)-N),-P[i]*N)
        J=(1/(p*Z)-ns[0],-ns[1])
        assert D==obj['stages'][i][0] and ns==obj['stages'][i][-1]
        terms.append((D,J,ns))
    J=sum(h[i]*(1-P[i]) for i in range(n))
    Tr=-(1+obj['H'])*C*alpha-C*(1+J)/r
    assert out==obj['A'][0]+2*alpha*Tr+C*(1+obj['H'])*alpha**2
    return obj,out,terms


def evaluate(N,out,terms,v):
    q,a,r,K,d=[N[k] for k in ('q','a','r','K','d')]
    rho=sum(x*y for x,y in zip(a,v))*(1+r)/r
    w=[(1-x)*y for x,y in zip(a,v)]
    eta=-sum(w)
    xi=eta-rho
    assert xi+sum(v)+rho/(1+r)==0
    left=direct(r,a,K,rho,xi,v)
    right=out*rho*rho
    l=R(0)
    g=[]
    norm=rho*rho
    for i,x in enumerate(w):
        y=a[i]*eta/q[i]
        z=(x-y,y)
        norm+=dot(z,z)
        eta+=x
        D,J,ns=terms[i]
        right+=mat(*D,z)+2*a[i]*(rho*(K-d/r)*dot(J,z)+K*l*dot(ns,z))
        l+=a[i]*v[i]
        g.extend(u*a[i] for u in z)
    assert eta==0 and l==r*rho/(1+r)
    right+=2*d*sum(dot(row,g)*x for row,x in zip(N['U'],g))
    assert left==right and left>norm/16


def main():
    pts=[(19,[20]*16+[30]),(21,[20,20,24,25,27,30,33,36,38,45,52]),
         (29,[10,20,30,30,50,70,160]),(40,[90,110,150]),(60,[1,5,40,75,280]),
         (90,[180,200]),(145,[20,110,150,160,250]),
         (200,[200,220]),(320,[20,60,90,110,110,120,130,140,150]),
         (320,[89]*11),(55,[170,190]),(84,[90,310]),(105,[30,31,49,98,111,114,115])]
    checks=pivots=0
    for b,v in pts:
        r=R(b,1000)
        a=[R(t,1000) for t in v]
        admissible(r,a)
        for K in (R(403,100),R(109,25)):
            N,out,terms=stages(r,a,K)
            pivots+=len(a)
            for j in range(6):
                u=[R(((j+3)*(i+2)**2+11*i+7*j)%31-15,11) for i in range(len(a))]
                if j%3==0:
                    u[-1]=-dot(a[:-1],u[:-1])/a[-1]
                if j%3==1:
                    w=[1-v+v*(1+r)/r for v in a]
                    u[-1]=-dot(w[:-1],u[:-1])/w[-1]
                assert any(u)
                evaluate(N,out,terms,u)
                checks+=1
    print('PASS rational expansion points',len(pts)*2,'stage identities',pivots,
          'second derivatives vs original sum',checks)


if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    main()

