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
from verify_chord import witness
delta=F(24,10000)
g=F(801504,1000000)
assert g/(1-g)+delta<F(501,124)
g0=F(8015037351341863,10**16)
witness(1500,g0/(1-g0)+delta)
a=F(405,100)
assert F(29)/(1+1/a)<24
k=F(11,18)
assert k+19*(k*k/2+k**3/6)>a
assert F(28,1)/(a+1)>F(55,10)
assert (1+F(163,100))/a<F(65,100)
d=(1+1/a)*(F(135,1000)**2/48 + F(55,10)**2/(48*2400))
assert d<delta
assert F(30,16)*delta+3*(delta-d)+F(65,100)*d<F(10,1000)
assert (F(30,16)+F(69,100))*delta<F(62,10000)
assert F(23,1)/F(263,100)>8
v=F(215,1000)
assert 2*v/(2+v)-v/9>a*F(4,100)
e=(1+1/a)*F(185,1000)**2/48
assert F(24,16)*delta+3*(delta-e)+F(65,100)*e<F(10,1000)
exec(edit((here/'verify_startup_length.py').read_text(),[
    ('return E<=0 or h*C*(1+H)>F(16500,284089)*E','return H>F(6,5)'),
    ('PASS length','PASS mass')]),{'__name__':'__main__'})
for end,num in floors.items():
    x=F(num,1000)
    exec(edit((here/'verify_startup_length.py').read_text(),[
        ('C/59','C/(end+K)'),('F(16500,284089)','x/(1+x)**2')]),
        {'end':end,'x':x,'__name__':'__main__'})
assert (1+1/a)*F(15,10000)+min(d,e)>delta
from verify_step_moment import run
import verify_band_mass
floors.update({20:460,24:320,29:225,30:215})
assert sys.argv[1:] in ([],['--python'])
py=bool(sys.argv[1:])
source=root/('startup_independent.py' if py else 'startup_check.cpp')
expr=''.join('u.Shi==%d?%d:'%(k,v) for k,v in list(floors.items())[:-1])+'67'
s=edit(source.read_text(),[
    ('for lo,hi,price,err in bands:', 'for lo,hi,price,err in bands:\n    low_mass=143*U//100 if 24<=lo<30 else 12*U//10'),
    ('val=opt(beta,mu(c,h),P,cap,lam)', '''val=opt(beta,mu(c,h),P,cap,lam)
        slope=du(mu(max(0,mu(P,K)-l-low_mass),U+R),p)
        val=min(val,mu(cap,max(0,slope-dd(lam,P))))'''),
    ('if beta<U:', 'if False and beta<U:'),
    ('41*U//10,0,20*U','41*U//10,('+repr(floors)+')[hi]*U//1000,20*U'),
    ('chosen=max(price,base);chosenerr=err if price>base else 0','chosen,chosenerr=(base+(40000000 if band[0]>=24 and r>=1500000 else 0),6200000 if r>=1500000 else 10000000) if band[0]<30 else (price,err)'),
    *[('chosenerr and integral(box,beta,base,0,'+n+')','20<=band[0]<30 and integral(box,beta,price,err,'+n+')') for n in ['N','2048']]
] if py else [
    ('static bool integral(', 'static I low_mass;\nstatic bool integral('),
    ('for(auto u:bands){', 'for(auto u:bands){low_mass=u.Slo>=24&&u.Slo<30?143*U/100:12*U/10;'),
    ('I value=optimize(beta,mu(c,h),P,cap,lam);','''I value=optimize(beta,mu(c,h),P,cap,lam);
        I slope=du(mu(max<I>(0,mu(P,K)-l-low_mass),U+R),p);
        value=min(value,mu(cap,max<I>(0,slope-dd(lam,P))));'''),
    ('if(beta<U){','    if(false && beta<U){'),
    ('41*U/10,0,20*U','41*U/10,('+expr+')*U/1000,20*U'),
    ('I price=max(u.price,base),error=u.price>base?u.error:0;', 'I price=u.price,error=u.error; if(u.Slo<30){price=base+(u.Slo>=24&&r>=1500000?40000000:0);error=r>=1500000?6200000:10000000;}'),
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
