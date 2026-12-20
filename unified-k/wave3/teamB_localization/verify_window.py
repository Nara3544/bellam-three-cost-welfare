"""Replay the 259..300 window. Run with --python for independent integrals."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import tangent_cut
if not __debug__: raise RuntimeError('assertions required')
here=Path(__file__).resolve().parent
assert sum(F(163,100)**i/factorial(i) for i in range(7))>F(506,100)
assert F(506,100)/(F(406,100)*F(163,100)-1)>F(8,10)
assert 1/F(406,100)>F(24,100)
assert F(53)/(1+1/F(406,100))<43 and 2*43*F(406,100)<400
def patch(name,pairs):
    src=(here/name).read_text()
    for a,b in pairs:
        if a not in src:raise ValueError(a)
        src=src.replace(a,b)
    return src
common=[('4050','4052'),('24:12,29:18,30:22,32:23,36:14','24:17,29:22,30:28,32:28,36:20')]
exec(patch('verify_cap4050.py',common),{'__file__':__file__})
tangent_cut.cpp=tangent_cut.cpp.replace('5050','5052')
tangent_cut.py=tangent_cut.py.replace('5050','5052')
# AM-GM for up to 300 live ranks, and a >= z for the hazard debit.
def finite(c,py):
    c=c.replace("s+4*U,h0","s+4037000000,h0").replace("dd(4*U,S)","dd(4037000000,S)")
    if py:
        c=c.replace('        R0=md', """        c1=min(c1,max(du(B+mu(a,U+K),a+U+l) for a in (p,P)))
        cq=max(cq,min(md(5037000000+md(a,U+k),dd(U+r,a+U+r)) for a in (p,P)))
        c1=min(c1,du(mu(S+B-U,U-h0),p+l))
        R0=md""")
    else:
        c=c.replace('        I R0=md', """        c1=min(c1,max(du(B+mu(p,U+K),p+U+l),du(B+mu(P,U+K),P+U+l)));
        cq=max(cq,min(md(5037000000+md(p,U+k),dd(U+r,p+U+r)),md(5037000000+md(P,U+k),dd(U+r,P+U+r))));
        c1=min(c1,du(mu(S+B-U,U-h0),p+l));
        I R0=md""")
    div='//' if py else '/'
    semi='' if py else ';'
    for key,op in [('j','+'),('j0','+')]:
        test='if '+('budget' if key=='j' else 't')+'<='+key+':' if py else 'if('+('budget' if key=='j' else 't')+'<='+key+')'
        assert c.count(test)==1
        c=c.replace(test,f'{key}+=md({key},{key}){div}600{semi}\n        '+test)
    test='budget=logone(c1-U)-'
    assert c.count(test)==1
    z='md(y0,max(0,md(p,k)-L))' if py else 'md(y0,max<I>(0,md(p,k)-L))'
    return c.replace(test,f'budget=logone(c1-U)-md({z},{z}){div}600-')
tangent_cut.cpp=finite(tangent_cut.cpp,False)
tangent_cut.py=finite(tangent_cut.py,True)
assert F(8015037351341863,10**16)/(1-F(8015037351341863,10**16))>F(4037,1000)
# Reset before each box. Integral calls precede recursive child visits.
tangent_cut.cpp="""
    box_mass=low_mass; box_x=box_w=0;
"""+tangent_cut.cpp.replace('I slope=min<I>', 'box_mass=max(low_mass,mass); box_x=x; box_w=w; I slope=min<I>')
tangent_cut.py="""
    global box_mass,box_x,box_w
    box_mass,box_x,box_w=low_mass,0,0
"""+tangent_cut.py.replace('slope=min(U','box_mass,box_x,box_w=max(low_mass,mass),x,w\n        slope=min(U')
exec(patch('verify_tangent_price.py',common+[
    ('static I low_mass;', 'static I low_mass,box_mass,box_x,box_w;'),
    ('-l-low_mass','-l-box_mass'),
    ('        val=min(val,mu(cap',"""        slope-=md(dd(min(a,box_x),P),max(0,box_w-slope))
        val=min(val,mu(cap"""),
    ('        value=min(value,mu(cap',"""        slope-=md(dd(min(a,box_x),P),max<I>(0,box_w-slope));
        value=min(value,mu(cap"""),
    ('11*U//10-base','factor-base'),('11*U/10-price','factor-price'),
    ('+11*U//10,12000000','+factor,12000000'),('+11*U/10,12000000','+factor,12000000'),
    ('        chosen,chosenerr=base,mu(',"""        gtop=min(11*U,mu(P,K))
        logtop=logone(gtop)
        factor=max(base,du(U+logtop+du(mu(gtop+2*U,logtop)-2*gtop,max(p,12*U))+38500000,4037*U//1000))
        chosen,chosenerr=base,mu("""),
    ('        error=mu(u.Shi',"""        I gtop=min<I>(11*U,mu(P,K)), logtop=logone(gtop);
        I factor=max<I>(price,du(U+logtop+du(mu(gtop+2*U,logtop)-2*gtop,max<I>(p,12*U))+38500000,4037*U/1000));
        error=mu(u.Shi"""),
    ('band[1]*U//16','du(band[1]*U,md(4037*U//1000,4037*U//1000))'),
    ('u.Shi*U/16','du(u.Shi*U,md(4037*U/1000,4037*U/1000))'),
    ('dd(md(jlo,jlo),656*P)','md(U+dd(U,P),dd(md(jlo,jlo)+300*md(135000000,135000000),600*P))'),
    ('F(405,100)','F(406,100)'),('330,10000','385,10000'),('300,10000','350,10000'),
    ('120,10000','140,10000'),('12000000','14000000'),('300,g0','258,g0'),
    ('48*328','48*300'),('656*P','600*P'),('351,10000','410,10000'),
    ('308,10000','360,10000'),('30800000','36000000'),('314,10000','366,10000'),
    ('31400000','36600000'),('51,1000','60,1000'),('51000000','60000000'),
    ('90,10000','106,10000'),('9000000','10600000'),
    ('24?12:u.Shi==29?18:u.Shi==30?22:u.Shi==32?23:u.Shi==36?14','24?17:u.Shi==29?22:u.Shi==30?28:u.Shi==32?28:u.Shi==36?20'),
    ('source.read_text()', "source.read_text().replace('A=405*U','A=406*U')")]),{'__file__':__file__})
