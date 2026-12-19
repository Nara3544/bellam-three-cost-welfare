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
from math import factorial
assert sum(F(249,100)**i/factorial(i) for i in range(12))>12
assert (1+F(249,100)+(13*F(249,100)-22)/12+F(330,10000))/4<F(110,100)
# Legacy linear bound only. The local error uses the box price and gap.
assert (F(110,100)-F(69,100))*(1+1/F(405,100))>F(5,10)
delta=F(120,10000)
g=F(801504,1000000)
assert g/(1-g)+delta<F(4050,1000)
g0=F(8015037351341863,10**16)
witness(300,g0/(1-g0)+delta)
a=F(405,100)
assert F(29)/(1+1/a)<24
k=F(11,18)
assert k+19*(k*k/2+k**3/6)>a
assert F(28,1)/(a+1)>F(55,10)
assert (1+F(163,100))/a<F(65,100)
d=(1+1/a)*(F(135,1000)**2/48 + F(55,10)**2/(48*328))
assert d<delta
# Legacy linear bound only. The local error uses the box price and gap.
assert F(30,16)*delta+F(110,100)*(delta-d)+F(69,100)*d<F(351,10000)
assert (F(30,16)+F(69,100))*delta<F(308,10000)
assert F(23,1)/F(263,100)>8
v=F(215,1000)
assert 2*v/(2+v)-v/9>a*F(4,100)
e=(1+1/a)*F(185,1000)**2/48
k=F(10,13)
assert k+14*(k*k/2+k**3/6)>a
assert sum(F(12,5)**i/factorial(i) for i in range(12))>11
assert (1+F(12,5)+(12*F(12,5)-20)/9+F(300,10000))/4<F(111,100)
assert (F(24,16)+F(111,100))*delta<=F(314,10000)
assert (F(20,16)+3)*delta<=F(51,1000)
exec(edit((here/'verify_startup_length.py').read_text().replace('F(501,124)','F(4050,1000)'),[
    ('return E<=0 or h*C*(1+H)>F(16500,284089)*E','return H>F(6,5)'),
    ('PASS length','PASS mass')]),{'__name__':'__main__'})
for end,num in floors.items():
    x=F(num,1000)
    exec(edit((here/'verify_startup_length.py').read_text().replace('F(501,124)','F(4050,1000)'),[
        ('C/59','C/(end+K)'),('F(16500,284089)','x/(1+x)**2')]),
        {'end':end,'x':x,'__name__':'__main__'})
assert (1+1/a)*F(90,10000)+min(d,e)>delta
def widened(name):
    exec((here/name).read_text().replace('[(29,225,140)','[(32,195,120),(36,165,105),(29,235,140)').replace('F(501,124)','F(4050,1000)'),{'__name__':'__main__'})
widened('verify_band_mass.py')
widened('verify_step_moment.py')
floors.update({20:460,32:195,36:165,24:320,29:235,30:215})
assert sys.argv[1:] in ([],['--python'])
py=bool(sys.argv[1:])
source=root/('startup_independent.py' if py else 'startup_check.cpp')
expr=''.join('u.Shi==%d?%d:'%(k,v) for k,v in list(floors.items())[:-1])+'67'

import tangent_cut as coupled_cut
s=edit(source.read_text(),[
    ('rhs=md(base,r)', 'J=max(0,md(p,k)-L);rhs=md(base,r+dd(md(J,J),656*P))'),
    ('err*U//100','err*U//100+{24:12,29:18,30:22,32:23,36:14}.get(hi,0)*(U//1000)'),
    ('for lo,hi,price,err in bands:', 'for lo,hi,price,err in bands:\n    low_mass=143*U//100 if 24<=lo<30 else 12*U//10'),
    ('val=opt(beta,mu(c,h),P,cap,lam)', '''val=opt(beta,mu(c,h),P,cap,lam)
        slope=du(mu(max(0,mu(P,K)-l-low_mass),U+R),p)
        val=min(val,mu(cap,max(0,slope-dd(lam,P))))'''),
    ('if beta<U:', coupled_cut.py+'    if False and beta<U:'),
    ('41*U//10,0,20*U','41*U//10,('+repr(floors)+')[hi]*U//1000,20*U'),
    ('    chosen=max(price,base);chosenerr=err if price>base else 0','''    if 24<=band[0]<30:
        G=md(p,k)+4*U
        price2=dd(dd(U+p,band[1]*U+A)+md(dd(band[0]*U,band[0]*U+A),dd(md(G,G),mu(A,U+P))),A)
        base=max(base+40000000,min(69*U//100,price2))
        jlo=max(0,md(p,k)-L)
        gap=md(el(k),r+dd(md(jlo,jlo),656*P))
        chosen,chosenerr=base,mu(band[1]*U//16+11*U//10,12000000)-md(11*U//10-base,min(12000000,gap))
    elif band[0]<24:
        chosen,chosenerr=base,30800000 if r>=9000000 else (31400000 if band[0]>=20 else 51000000)
    else:
        chosen,chosenerr=price,err'''),
    *[('chosenerr and integral(box,beta,base,0,'+n+')','20<=band[0]<30 and integral(box,beta,price,err,'+n+')') for n in ['N','2048']]
] if py else [
    ('I rhs=md(base,r)', 'I J=max<I>(0,md(p,k)-L); I rhs=md(base,r+dd(md(J,J),656*P))'),
    ('static bool integral(', 'static I low_mass;\nstatic bool integral('),
    ('for(auto u:bands){', 'for(auto u:bands){u.error+=(u.Shi==24?12:u.Shi==29?18:u.Shi==30?22:u.Shi==32?23:u.Shi==36?14:0)*(U/1000);low_mass=u.Slo>=24&&u.Slo<30?143*U/100:12*U/10;'),
    ('I value=optimize(beta,mu(c,h),P,cap,lam);','''I value=optimize(beta,mu(c,h),P,cap,lam);
        I slope=du(mu(max<I>(0,mu(P,K)-l-low_mass),U+R),p);
        value=min(value,mu(cap,max<I>(0,slope-dd(lam,P))));'''),
    ('if(beta<U){',coupled_cut.cpp+'    if(false && beta<U){'),
    ('41*U/10,0,20*U','41*U/10,('+expr+')*U/1000,20*U'),
    ('I price=max(u.price,base),error=u.price>base?u.error:0;', '''I price=u.price,error=u.error;
    if(u.Slo>=24&&u.Slo<30){
        I G=md(p,k)+4*U;
        I price2=dd(dd(U+p,u.Shi*U+A)+md(dd(u.Slo*U,u.Slo*U+A),dd(md(G,G),mu(A,U+P))),A);
        price=max<I>(base+40000000,min<I>(69*U/100,price2));
        I jlo=max<I>(0,md(p,k)-L);
        I gain=md(el(k),r+dd(md(jlo,jlo),656*P));
        error=mu(u.Shi*U/16+11*U/10,12000000)-md(11*U/10-price,min<I>(12000000,gain));
    } else if(u.Slo<30){price=base;error=r>=9000000?30800000:u.Slo>=20?31400000:51000000;}'''),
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
