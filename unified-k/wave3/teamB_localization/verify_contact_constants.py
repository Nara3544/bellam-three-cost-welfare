"""Rational checks for the finite buyer tail and bridge hole estimates."""
from fractions import Fraction as F
def exp_lower(x):
    s=F(1)
    for i in range(16,0,-1):
        s=1+s*x/i
    return s

def check():
    # q in [1/3, 1]. Top deletion suffices below the first box.
    k=F(91,20)
    assert (1+k)/3 < F(19,10)
    worst=0
    for i in range(333,1000):
        q,Q=F(i,1000),F(i+1,1000)
        # Outward upper log(1/q) by monotone Taylor comparison
        lo,hi=F(0),F(2)
        for _ in range(12):
            m=(lo+hi)/2
            if q*exp_lower(m)>1:hi=m
            else:lo=m
        h=max(0,(1-Q-Q*hi)/(k*Q))
        worst=max(worst,min((1+k)*Q,1+hi*(1-h)))
    print('tail',worst)
    assert worst<F(19,10)
    # If a>1+2r, beta >=9/20 is impossible.
    b=F(9,20)
    for i in range(1,1000):
        r,R=F(i,100),F(i+1,100)
        assert (1+2*r)*(1+r)*(b/R+b*b*(1+1/R)**2/2)>k
    assert b*b*100**2/2>k and 10*b*b*10>k
    e=F(1,10**10)
    assert 36*20*54**2*9*14*e**-2<10**29
    assert F(4,59)-e>F(1,16) and F(1,16)/k>F(1,80)
    assert F(1,576)-480*e>F(1,1000)
    assert 80*(80+6+6+480*e)+80*81+480<20000
    assert 2*80*6+20000<=21000
    assert F(1,10000)>(3*80*6+F(19,10)*20000+F(9,10)*21000)*e
    assert 26*F(59,100)*F(866,1000)<14
    print('PASS')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    check()
