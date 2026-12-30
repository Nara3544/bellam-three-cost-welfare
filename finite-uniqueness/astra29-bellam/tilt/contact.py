"""Stronger rational contact margin. Also check the scalar constants used with the tilt."""
import sys
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from contact import K,B_CEILING,SLOPE,check,raise_mass,test_mass
eps=F(1,50000)
target=F(19,20)

def main():
    test_mass()
    counts=[]
    for j in range(77):
        b=1+target+F(j,100)
        right=b+F(1,100)
        h=b/(1+K)
        for i in range(16):
            y=b*(1+h)/(1+K+h)
            s=min((right-1-target)/(right-1+h),1-y)
            if y>=1 or b-1-K*s>(1-s)*SLOPE*right:
                counts.append(i)
                break
            check(0<=s<1 and y<1)
            z=max(b/(1+K),b-1-K*s)
            h=max(h,raise_mass(z,y,5))
        else:raise ValueError((b,right))
    check(right>=B_CEILING)
    print('PASS L<19/20, 77 intervals, rational updates',*counts)
    # A>.22, H<20 before the stronger gain bound is used. r<2A.
    a=F(22,100)
    check(1+a+a*a/2>(1+K)*a)
    check(K/(a+a*a/2)-1<20)
    check((K-2)**2<8)
    # A uniform t derivative and a surplus after the perturbation of the mean.
    check(3*K/16<F('.86') and K/(4*B_CEILING)<F('.86'))
    check((1-eps-F('.86'))*F(5,18)>F('.035'))
    check(F('.035')*(1-target)>21*eps)
    check(eps*21<F('.18'))
    # Plateau: A>1/4, r>.006, H<18.
    a=F(1,4)
    check((1-eps)*(1+a+a*a/2)>K*(a+a*a/4))
    check((1-eps)*a*a/(2*K)>F('.006'))
    check(K/a-1<18)
    # Lower bound for the global distance coefficient.
    check((eps/2)*F(3,2)*a/((1+K)**2*(1+a/4)*(1+eps))>F(1,10**7))
    print('PASS rational margins, slope > 7/200, global coefficient > 1/10000000')
if __name__=='__main__':main()

