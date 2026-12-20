"""Exact rational checks of the density increment and both generated paths."""
from fractions import Fraction as F
from pathlib import Path
from density_price import upgrade

if not __debug__:
    raise RuntimeError("Enable assertions")
U=10**9
A=4064*U//1000
def md(x,y):return x*y//U
def mu(x,y):return -(-x*y//U)
def dd(x,y):return x*U//y
def du(x,y):return -(-x*U//y)

src=Path(__file__).with_name('verify_tangent_price.py').read_text()
result=upgrade(src)
assert result.count('span=dd(md(4037000000,U+p)')==2
assert '69*U/' not in result
trial=result[result.index('span=dd('):result.index('base=max(base+40000000')]
trial=compile(trial.replace('\n        ','\n'),'<price>','exec')
count=0
for price,f in [(58,16),(64,8)]:
    c=F(100-price,price)
    assert (F(78,100)+F(f,100)*(1/c-1)/3)**2*F(155,100)<1
for p in range(12*U,24*U,U//4):
    for g in range(6*U,11*U+1,U//4):
        if not 24*U<=U+p+g<=30*U:continue
        for l in (0,U//5,U//3,U//2,U,5*U):
            P=p+U//30
            K=du(g,p)
            band=(24,29) if U+p+g<=29*U else (29,30)
            price2=0
            exec(trial)
            a=F(4064*(U+p),4064*U+1000*g)-1
            v=F(length,U)
            assert 0<=v<=min(a,F(l,U))
            # 2v/(2+v) is a lower bound on log(1+v).
            integral=2*v/(2+v)-v/(1+a)-(a*v-v*v/2)/(1+a)**2
            assert F(price2,U)<=F(U+p+g,U)*max(0,integral)/(F(4064,1000)*(F(p,U)+v))
            count+=1
print('PASS density',count)
