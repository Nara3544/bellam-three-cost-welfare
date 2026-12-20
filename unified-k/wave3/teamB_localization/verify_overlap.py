"""Replay the 227..241 window. Run with --python for independent integrals."""
from pathlib import Path
from fractions import Fraction as F
from math import factorial
import tangent_cut
if not __debug__: raise RuntimeError('assertions required')
assert 11*F(16,1000)/4==F(44,1000)
assert 10*F(16,1000)/4==F(40,1000)
here=Path(__file__).resolve().parent
assert sum(F(163,100)**i/factorial(i) for i in range(7))>F(506,100)
assert F(506,100)/(F(406,100)*F(163,100)-1)>F(8,10)
assert 1/F(406,100)>F(24,100)
assert F(53)/(1+1/F(406,100))<43 and 2*43*F(406,100)<400
def patch(name,pairs):
    src=(here/name).read_text()
    for a,b in pairs:
        repeats={'4050':2 if name=='verify_cap4050.py' else 4,
                 '-l-low_mass':2,'dd(md(jlo,jlo),656*P)':2,'F(405,100)':2,
                 '12000000':4,'656*P':2,'30800000':2,'31400000':2,
                 '51000000':2,'9000000':2}
        if src.count(a)!=repeats.get(a,1):raise ValueError((name,a,src.count(a)))
        src=src.replace(a,b)
    return src
common=[('4050','4054'),('24:12,29:18,30:22,32:23,36:14','24:21,29:28,30:33,32:34,36:26')]
exec(patch('verify_cap4050.py',common),{'__file__':__file__})
tangent_cut.cpp=tangent_cut.cpp.replace('5050','5054')
tangent_cut.py=tangent_cut.py.replace('5050','5054')
# AM-GM for up to 241 live ranks, and a >= z for the hazard debit.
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
    decl='' if py else 'I '
    mx='max(' if py else 'max<I>('
    key='x=0' if py else ', x=0'
    assert c.count(key)==1
    c=c.replace(key,('' if py else ';\n        ')+f"""{decl}bonus={mx}0,U-du(mu(B-U,{mx}0,mu(P,K)-l-w-U)),s)){semi}
        {decl}rho=du(mu(E,h1),U-h1){semi}
        {decl}slack={mx}0,t-dd({mx}0,md(p,k)-L),P)){semi}
        {decl}den=mu(mu(B,rho),slack)+mu(bonus,du(S,p)){semi}
        """+('if bonus and den<=bonus:return' if py else 'if(bonus&&den<=bonus)return true;')+"""
        """+('if bonus:bonus+=dd(md(bonus,bonus),den-bonus)' if py else 'if(bonus)bonus+=dd(md(bonus,bonus),den-bonus);')+f"""
        {decl}jlive={mx}0,md(p,k)-L){semi}
        {decl}rp=cq+md(R0-cq,dd(jlive,U+L+jlive)){semi}
        mass=max(mass,dd(rp+md(B,dd(md(budget,j),budget-j))+bonus,B-rp)){semi}
        E=mu(P,K)-l-mass{semi}
        """+('if E<=0:return' if py else 'if(E<=0)return true;')+'\n        '+decl+'x=0')
    for key,op in [('j','+'),('j0','+')]:
        test='if '+('budget' if key=='j' else 't')+'<='+key+':' if py else 'if('+('budget' if key=='j' else 't')+'<='+key+')'
        assert c.count(test)==1
        c=c.replace(test,f'{key}+=md({key},{key}){div}482{semi}\n        '+test)
    start='if budget<=j:' if py else 'if(budget<=j)'
    assert c.count(start)==1
    c=c.replace(start,f'''{decl}lam=md(dd(4037000000,B),dd(l,U+l)){semi}
        {decl}unused={mx}0,md(p,k)-L-du(S+B-U,B)){semi}
        {decl}frac=dd(unused,S){semi}
        j+=md(dd(lam,U-lam),md(frac,frac)){div}2{semi}
        '''+start)
    test='budget=logone(c1-U)-'
    assert c.count(test)==1
    z='md(y0,max(0,md(p,k)-L))' if py else 'md(y0,max<I>(0,md(p,k)-L))'
    return c.replace(test,f'budget=logone(c1-U)-md({z},{z}){div}482-')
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
    ('30:135','30:134'), ('F(135,1000)','F(134,1000)'), ("exec((here/name).read_text()","exec((here/name).read_text().replace('30,215,135','30,215,134')"),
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
        factor=max(base,du(U+logtop+du(mu(gtop+2*U,logtop)-2*gtop,max(p,12*U))+44000000,4037*U//1000))
        chosen,chosenerr=base,mu("""),
    ('        error=mu(u.Shi',"""        I gtop=min<I>(11*U,mu(P,K)), logtop=logone(gtop);
        I factor=max<I>(price,du(U+logtop+du(mu(gtop+2*U,logtop)-2*gtop,max<I>(p,12*U))+44000000,4037*U/1000));
        error=mu(u.Shi"""),
    ('band[1]*U//16','du(min(band[1]*U,U+mu(P,U+K)),md(4037*U//1000,4037*U//1000))'),
    ('u.Shi*U/16','du(min(u.Shi*U,U+mu(P,U+K)),md(4037*U/1000,4037*U/1000))'),
    # Keep a shared integer literal with the same type as box_x in C++.
    ('dd(md(jlo,jlo),656*P)','md(U+dd(U,P),dd(md(jlo,jlo)+241*md(max(box_x,134000000+0*box_x),max(box_x,134000000+0*box_x)),482*P))'),
    ('F(405,100)','F(406,100)'),('330,10000','440,10000'),('300,10000','400,10000'),
    ('120,10000','160,10000'),('12000000','16000000'),('300,g0','226,g0'),
    ('48*328','48*241'),('656*P','482*P'),('351,10000','470,10000'),
    ('308,10000','411,10000'),('30800000','41100000'),('314,10000','418,10000'),
    ('31400000','41800000'),('51,1000','68,1000'),('51000000','68000000'),
    ('90,10000','122,10000'),('9000000','12200000'),
    ('24?12:u.Shi==29?18:u.Shi==30?22:u.Shi==32?23:u.Shi==36?14','24?21:u.Shi==29?28:u.Shi==30?33:u.Shi==32?34:u.Shi==36?26'),
    ('source.read_text()', "source.read_text().replace('A=405*U','A=406*U')")]),{'__file__':__file__})
