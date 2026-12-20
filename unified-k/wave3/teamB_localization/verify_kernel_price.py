"""Exact tests for the pointwise budget and the multiplier rounding."""
from fractions import Fraction as F
from kernel_price import strengthen

U=10**9
def md(x,y):return x*y//U
def mu(x,y):return (x*y+U-1)//U
def dd(x,y):return x*U//y
def du(x,y):return (x*U+y-1)//y
def opt(beta,d,P,cap,lam):return d
beta=cap=lam=0
expr=compile(strengthen('opt(beta,mu(c,h),P,cap,lam)'),'<cell>','eval')
count=0
for P in (800000001,19000000000,43000000000):
    for qhi in (P//5,P-1,P):
        c=U+qhi
        for a in (0,1,133000000,440000001,20000000000):
            b=F(a,P+a)
            for h in (1,190000000,699999999):
                upper=F(eval(expr),U)
                for q in (F(qhi,U),F(qhi,2*U)):
                    d=(1+q)*F(h,U)/(1+q*b)
                    assert upper>=d
                    for g in (F(0),F(1,3),F(7,10)):
                        cut=F(h,U)/(g+F(h,U))
                        bound=d*g/(d+g)/(1+q)
                        for w in (0,cut/2,cut,(1+cut)/2,1):
                            ratio=min(g*w,F(h,U)*(1-w))/(1+q*b+q*(1-b)*w)
                            assert ratio<=bound and (w!=cut or ratio==bound)
                            count+=1
print('PASS',count)
