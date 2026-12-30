"""Finite AM-GM lower bound for the mass, and rational contact checks."""
from fractions import Fraction as F
from math import factorial

def improve(m,z,y):
    assert z>0 and 0<y<1
    # H >= m*((1+z/(1-y))**(1/m)-1).  Keep a verified lower endpoint only.
    x=1+z/(1-y)
    l,r=0,200000
    while l+1<r:
        h=(l+r)//2
        if (10000*m+h)**m*x.denominator<=x.numerator*(10000*m)**m:l=h
        else:r=h
    bound=F(l,10000)
    assert (1+bound/m)**m<=x
    return bound

def check(m,K):
    B=F(2718,1000)
    z=B/(1+K)
    h=z
    for i in range(20):
        y=B*(1+h)/(1+K+h)
        if y>=1:break
        h=max(h,improve(m,z,y))
    else:raise ArithmeticError(('mass',m))
    print('PASS mass m',m,'rounds',i,'h',h)
    # If a_1,...,a_m have product of (1-a_i) > 1/e, then their sum < Amax.
    Amax=1-F(1,2*m)+F(1,6*m*m)
    assert Amax<F('0.9298') and K<4/Amax+F(4,3) and K<4*B
    if m==2:
        print('PASS slope m 2, contact follows directly for one common block')
        return
    stops=[]
    for j in range(72):
        l=F(2)+F(j,100);u=l+F(1,100)
        h=l/(1+K)
        for i in range(40):
            y=l*(1+h)/(1+K+h)
            s=min((u-2)/(u-1+h),1-y)
            if s<=0 or l-1-K*s>(1-s)*F(368,1000)*u:
                stops.append(i)
                break
            assert 0<=s<1 and y<1
            z=max(l/(1+K),l-1-K*s)
            h=max(h,improve(m,z,y))
        else:raise ArithmeticError(('contact',m,l))
    assert u>B
    print('PASS slope and contact m',m,'intervals',len(stops),'max rounds',max(stops))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    assert sum(F(1,factorial(j)) for j in range(8))>F('2.718')>1/F('.368')
    for m,c in enumerate([5651,5170,4906,4740,4626],2):
        check(m,F(c,1000))
