"""Small rational cross-checks of the order comparisons behind the perturbations.
No formula for the cost mean, total mass or W1 is supplied by the interval code.
"""
from fractions import Fraction as R
from itertools import accumulate
from math import prod
from random import Random

def mean(F):
    return sum(x*p for x,p in F)

def cdf(F,x):
    return sum(p for y,p in F if y<=x)

def check(F):
    assert sum(p for x,p in F)==1 and all(x>=0 and p>0 for x,p in F)
    assert all(x<y for (x,p),(y,q) in zip(F,F[1:]))
    return F

def w1(F,G):
    xs=sorted(set(x for x,p in F+G))
    return sum((v-u)*abs(cdf(F,u)-cdf(G,u)) for u,v in zip(xs,xs[1:]))

def law(r,a,y):
    P=[R(1),*accumulate((1-t for t in a),lambda x,y:x*y)]
    C=(1+r)/P[-1]
    F=check([(R(0),P[-1])]+[(1-u*h/(1+r),t*P[-1]/u) for u,h,t in zip(P[1:],y,a)])
    g=sum(t*h for t,h in zip(a,y))
    assert C*mean(F)==C-1-r-g
    return C,F

def main():
    eps=R(1,50000)
    target=[(R(0),R(1,3)),(R(1),R(1,3)),(R(2),R(1,3))]
    def J(F):
        return eps*w1(F,[(x*mean(F),p) for x,p in target])/2
    ng,nb,nc=0,0,0
    rng=Random(4037878)
    for j in range(160):
        m=2+(j%9)
        prefix=1+rng.randrange(m-1)
        r=R(20+rng.randrange(110),400)
        a=[R(3+rng.randrange(10),17*m) for i in range(m)]
        y=[R(1)]*prefix+[R(1)-R(i+1,40*m) for i in range(m-prefix)]
        C,F=law(r,a,y)
        p=sum(a[:prefix])
        b=sum(a[i]*y[i] for i in range(prefix,m))
        t=R(1,100000)
        for h in (t,-t):
            for k in range(3):
                if k==0: # first width at fixed r+a[0]
                    C1,F1=law(r-h,[a[0]+h,*a[1:]],y)
                elif k==1: # same product for every leading edge
                    C1,F1=law(r,[u*(1+h) for u in a[:prefix]]+a[prefix:],
                              [1/(1+h)]*prefix+y[prefix:])
                else: # tail distances
                    C1,F1=law(r,a,y[:prefix]+[u*(1+h) for u in y[prefix:]])
                diff=mean(F1)-mean(F)
                assert diff*h*(1 if k<2 else -1)>0
                assert abs(diff)==w1(F1,F)
                if k<2:
                    assert C1*diff==(C1-C)*(1-mean(F))
                    if k==0:assert C1/C-1==h*(r+a[0])/((1+r)*(1-a[0]-h))
                    else:assert C1/C==prod((1-u)/(1-u*(1+h)) for u in a[:prefix])
                else:assert C==C1 and C*diff==-b*h
                for sign in (-1,1):
                    error=abs(C1*sign*(J(F1)-J(F)))
                    assert error<=eps*C1*abs(diff)
                    if k<2:
                        assert error<=eps*abs(C1-C)*(1+sign*J(F))
                    else:assert error<=eps*b*abs(h)
                    nb+=1
                ng+=1
        # Partial collapse in the units of ACTIVATION.  The low group has mass 1.
        V=R(1)+r
        lead=1+rng.randrange(m-1)
        C0=1/sum(q for x,q in F[:lead+1])
        M=sum(x*q for x,q in F[:lead+1])*C0
        B=F[lead][0]
        rho=1-M/B
        for tau in [R(0),min(R(1),rho/(1-rho))*R(3,5)]:
            dlt=1-tau*(1-rho)-(1-tau)*M/V
            lam=rho/dlt
            xi=(1-tau*(1-rho))/dlt
            F1=[(R(0),F[0][1]+(1-tau)*sum(q for x,q in F[1:lead+1]))]
            if tau:F1+=[(lam*x,tau*q) for x,q in F[1:lead+1]]
            F1+=[(V-xi*(V-x),q) for x,q in F[lead+1:]]
            check(F1)
            assert w1(F,F1)==mean(F)-mean(F1)
            assert mean(F1)==xi*mean(F)-(xi-1)*V
            assert abs(xi*J(F)-J(F1))<=eps*(xi-1)*V
            assert dlt*(xi-1)*V==(1-tau)*M
            nc+=1
    print('PASS rational displacements',ng,'signed bounds',nb,'partial collapses',nc)
if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    main()

