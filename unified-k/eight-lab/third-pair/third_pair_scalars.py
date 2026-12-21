"""Exact scalar checks used by THIRD_PAIR.md; Python standard library."""
from fractions import Fraction as Q

def bern3(f,df,a,b):
    w=(b-a)/3
    return tuple([f(a),f(a)+w*df(a),f(b)-w*df(b),f(b)])

def f(x):
    return 8*x**3-Q(47,5)*x*x+Q(4,5)*x+Q(4,5)
def df(x):
    return 24*x*x-Q(94,5)*x+Q(4,5)
def g(x):
    return -Q(14,5)*x*x+Q(17,10)*x+Q(19,125)
def dg(x):
    return -Q(28,5)*x+Q(17,10)
a=bern3(f,df,Q(0),Q(3,10))
b=bern3(g,dg,Q(3,10),Q(3,5))
if a!=(Q(4,5),Q(22,25),Q(339,500),Q(41,100)) or b!=(Q(41,100),Q(103,250),Q(33,100),Q(41,250)):
    raise ArithmeticError((a,b))
if min(a+b)<=0:
    raise ArithmeticError((a,b))
disc=Q(577,10000)**2-4*Q(7,10)*Q(6061,1000000)
if not disc == -Q(1364151,100000000) < 0:
    raise ArithmeticError(disc)
print("PASS exact cubic absorption and negative pole domain")
