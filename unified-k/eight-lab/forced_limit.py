"""An exact obstruction to the forced majorant alone."""
from fractions import Fraction as F
from a2_hessian import CENTER
a = [F(round(v*10000),10000) for v in CENTER[:-1]]
x = F(round(CENTER[-1]*10000),10000)
q = F(1)
for u in a:
    q *= 1-u

def residual(K):
    A, L, D = 0, 1/q-1-x*sum(a), 1-x
    total = 0
    for u in a:
        total += q*x*u*(K+A-L/D)
        D += x*u
        A += u*(K-L/D)
        L = (1-u)*L + u*K*D
    return 1-total

r = residual(0)
root = r/(r-residual(1))
print(a,x,root*10**9//1)
if not __debug__:
    raise RuntimeError("enable assertions")
assert 4538525597 < root*10**9 < 4538525598
assert r > 0 > residual(F(227,50))
from a2_hessian import ratio
assert ratio(a,x) > F(819612,1000000)
print("PASS forced obstruction, underlying welfare above target")
