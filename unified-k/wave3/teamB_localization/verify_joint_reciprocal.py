"""Rational bin proof for the mixed full and score reciprocal inequality."""
from fractions import Fraction as F
from math import isqrt

def check(S,V,c,target,amin,frac):
    # For alpha in [lo,hi], use alpha >= lo in the normalized residual.
    for i in range(amin,target):
        lo,hi=F(i,1000),F(i+1,1000)
        d=1/(S*V*(1-hi*F(51,10)/F(4037,1000)))
        assert d*(5-4*c)<=1
        if d<1 and 4*d*d<=lo*(1-d)**2:
            floor=lo/d+4/(1-d)
        else:
            floor=lo+4+4*F(isqrt(i*10**15),10**9)
        a=5-4*c
        required=a*lo+4+4*c+a*F(155,100)*frac*(F(target,1000)-lo)/(1-F(target,1000))
        if floor<required:raise ValueError((i,float(floor-required)))
    assert (1-c)**2*F(target,1000)>=c*c
    print('PASS',S,V,c,target, target-amin)

if __name__=='__main__':
    from joint_reciprocal import ROWS
    for S,v,c,t in ROWS:
        assert 50<=t<=60
        check(S,F(v,100),F(c,100),10*t,150,F(7,100))
