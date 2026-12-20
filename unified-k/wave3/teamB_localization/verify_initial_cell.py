"""Cross-check the fixed-point cell price in exact fractions."""
from fractions import Fraction as F
from pathlib import Path
from initial_cell import strengthen

if not __debug__:
    raise RuntimeError('enable assertions')
U=10**9
src=strengthen(Path(__file__).with_name('verify_tangent_price.py').read_text())
assert src.count('10*a<=9*P')==2
line=next(s for s in src.splitlines() if 'val=min(val,mu(cap,max(0,slope-dd' in s)
code=compile(line.strip().split(chr(39))[0],'<cell>','exec')
def dd(x,y):return x*U//y
def mu(x,y):return (x*y+U-1)//U
n=0
for P in (U,15*U,43*U):
    for a in (0,U//5,9*P//10,9*P//10+1,P):
        for top in (a+1,a+U//10):
            for box_x in (top-1,top,top+1):
                for lam in (U//2,U,3*U):
                    for slope in (0,U//5,2*U):
                        val=1000*U
                        cap=top+17
                        exec(code)
                        den=P-a if top<box_x and 10*a<=9*P else P
                        assert val>=F(cap,U)*max(0,slope-F(lam*U,den))
                        n+=1
print('PASS initial cell',n)
