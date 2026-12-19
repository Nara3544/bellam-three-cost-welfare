"""Band-specific startup length, base error and optional projected rows."""
from fractions import Fraction as F
from pathlib import Path
import sys, subprocess, tempfile
if not __debug__: raise RuntimeError("assertions required")
here=Path(__file__).resolve().parent
root=here.parents[2]/'continuous'/'global'
floors={20:250,24:185,29:140,30:135,32:120,36:105,42:87,48:75,54:67}
def edit(s,pairs):
    for a,b in pairs:
        assert s.count(a)==1,a
        s=s.replace(a,b)
    return s
delta=F(6,10000)
g=F(801504,1000000)
assert g/(1-g)+delta<F(501,124)
assert F(29)/(1+1/F(405,100))<24
assert 2*24*F(405,100)<14**2
d=F(135,1000)**2/(2*(24+F(135,1000)))
assert d<delta
assert F(30,16)*delta+F(15,4)*(delta-d)+d<F(24,10000)
assert (F(30,16)+1)*delta<F(24,10000)
exec(edit((here/'verify_buyer_grid.py').read_text(),[
    ('N=58000','N=11600'),('F(12,100000)','delta'),('50000)\nscale=1+F(1,50000)','10000)\nscale=1+F(1,10000)')]),{'delta':delta})
for end,num in floors.items():
    x=F(num,1000)
    exec(edit((here/'verify_startup_length.py').read_text(),[
        ('C/59','C/(end+K)'),('F(16500,284089)','x/(1+x)**2')]),
        {'end':end,'x':x,'__name__':'__main__'})
assert sys.argv[1:] in ([],['--python'])
py=bool(sys.argv[1:])
source=root/('startup_independent.py' if py else 'startup_check.cpp')
expr=''.join('u.Shi==%d?%d:'%(k,v) for k,v in list(floors.items())[:-1])+'67'
s=edit(source.read_text(),[
    ('if beta<U:', 'if False and beta<U:'),
    ('41*U//10,0,20*U','41*U//10,('+repr(floors)+')[hi]*U//1000,20*U'),
    ('chosen=max(price,base);chosenerr=err if price>base else 0','chosen,chosenerr=(base,2400000) if band[0]<30 else (price,err)'),
    *[('chosenerr and integral(box,beta,base,0,'+n+')','20<=band[0]<30 and integral(box,beta,price,err,'+n+')') for n in ['N','2048']]
] if py else [
    ('if(beta<U){','if(false && beta<U){'),
    ('41*U/10,0,20*U','41*U/10,('+expr+')*U/1000,20*U'),
    ('I price=max(u.price,base),error=u.price>base?u.error:0;', 'I price=u.price,error=u.error; if(u.Slo<30){price=base;error=2400000;}'),
    *[('error&&integral(b,beta,base,0,'+n+')','u.Slo>=20&&u.Slo<30&&integral(b,beta,u.price,u.error,'+n+')') for n in ['N','2048']]
])
with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)/source.name
    path.write_text(s)
    if py: cmd=[sys.executable,'-IB',str(path)]
    else:
        exe=Path(tmp)/'check'
        subprocess.run(['clang++','-std=c++17','-O3',str(path),'-o',str(exe)],check=True)
        cmd=[str(exe)]
    subprocess.run(cmd,check=True)
