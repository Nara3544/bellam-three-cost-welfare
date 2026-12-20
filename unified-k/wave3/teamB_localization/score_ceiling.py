"""Upper-score chord trials. Run directly for the rational checks."""
from fractions import Fraction as F
from math import isqrt

def verify():
    X=F(34,100)*32
    x=(X-F(13,10))/18
    g=1-x/2+x*x/6-x**3/24
    assert 1-x/2>0 and F(41,51)<F(805,1000)
    assert F(805,1000)*(1-1/X)<F(95,100)*F(96,100)*(g+(1-g)*F(13,10)/X)
    a,c=F(565,1000),F(437,1000)
    for alpha in (F(64,100),F(95,100)):
        assert (a*alpha+c)**2<alpha
    t=F(19,8)
    u=F(34,100)
    assert u>1/(1+t)
    for alpha in (F(95,100),F(1)):
        assert alpha/u+t*t/(1-u)>alpha+t*t+2*t*(a*alpha+c)
    A=1+2*t*a
    T=t*t
    D=T+2*t*c
    assert (A*16000,D*16000,T*16000)==(58940,123462,90250)
    for i in range(220,640):
        d=1/(F(214,10)*(1-F(i+1,1000)*F(5100,4037)))
        for k in (i,i+1):
            z=F(k,1000)
            value=z/d+T/(1-d) if T*d*d<=z*(1-d)**2 else z+T+2*t*F(isqrt(k*10**15),10**9)
            assert value>=A*z+D+A*F(155,100)*F(56,1000)*(F(64,100)-z)/F(36,100),i
    print('PASS upper chord')

if __name__=='__main__':
    verify()
