"""Rational regression for the generated fixed-point tail charge."""
from fractions import Fraction as F
from live_gap import strengthen

U = 10**9
def md(a,b): return a*b//U
def dd(a,b): return a*U//b

count = 0
for n in (116,120,124,128):
    old = f'dd(md(J,J),{2*n}*P)'
    expr = compile(strengthen(old+'\n'+old,n).splitlines()[0],'<charge>','eval')
    for P in (800000001, 20000000003, 43000000000):
        for qhi in (P//5, P-1, P):
            for j in range(164):
                J = P*j//100
                x = F(J,(n-2)*P)
                exact = (1+F(U,qhi))*F(P,U)*(n-2)*(x*x/2+x**3/3)
                assert 0 <= F(eval(expr),U) <= exact
                count += 1
print('PASS',count)
