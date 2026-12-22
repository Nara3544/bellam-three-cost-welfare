"""Exact upper bounds for the optimized prefix score times z/C."""
from fractions import Fraction as F
from math import isqrt
if not __debug__:
    raise SystemExit("Assertions required; disable Python optimization")
T=F(448146,100000)
def down(x):
    return F(isqrt(int(x*10**20)),10**10)
def verify(m,short,n,*,inactive,credit=False):
    assert inactive>=1 and m+inactive==8
    assert short>T and 2<T and (1-F(2,m))**(-m)>1+T
    R=T
    best=0
    for i in range(2000):
        a=F(i,1000)
        C=(1-a/m)**(-m)
        D=C-1-a
        assert D>=0
        upper=(a+F(1,1000))/C*max(0,down(R-a)+F(1,10**10)-down(D))**2
        if credit:
            y=D/C
            upper *= (1-y/T)/(1+y/(T+1))
        best=max(best,upper)
    assert best*(F(n,n-1) if inactive>1 else 1)<n*(1-T/short),(float(best),float(n*(1-T/short)))
    print('PASS',m,n,credit,best)
if __name__=='__main__':
    verify(7,F(45436,10000),56,inactive=1)
    verify(6,F(4625,1000),26,inactive=2)
    verify(7,F(45436,10000),54,inactive=1,credit=True)
    verify(6,F(4625,1000),25,inactive=2,credit=True)
