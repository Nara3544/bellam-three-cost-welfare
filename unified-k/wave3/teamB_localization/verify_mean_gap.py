"""Replay the 214..226 window. Run with --python for independent integrals."""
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
        repeats={'4050':2 if name=='verify_cap4050.py' else 4,
                 '-l-low_mass':2,'dd(md(jlo,jlo),656*P)':2,'F(405,100)':2,
                 '12000000':4,'656*P':2,'30800000':2,'31400000':2,
                 '51000000':2,'9000000':2}
        if src.count(a)!=repeats.get(a,1):raise ValueError((name,a,src.count(a)))
        src=src.replace(a,b)
    return src
common=[('4050','4055'),('24:12,29:18,30:22,32:23,36:14','24:23,29:30,30:36,32:37,36:29')]
exec(patch('verify_cap4050.py',common),{'__file__':__file__})
tangent_cut.cpp=tangent_cut.cpp.replace('5050','5055')
tangent_cut.py=tangent_cut.py.replace('5050','5055')
# AM-GM for up to 226 live ranks, and a >= z for the hazard debit.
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
        c=c.replace(test,f'{key}+=md({key},{key}){div}452{semi}\n        '+test)
    boost="""
        if lam>=100000000 and s>=24*U and rat>=220000000 and frac<=160000000:
            vlow=U-du(max(0,mu(P,K)-l),s)
            trial=j+md(dd(550000000,450000000),md(md(frac,frac),1550000000))//2
            if vlow>0 and 18*trial<=13*budget:
                good=True
                for low,high in [(lam,250000000),(250000000,350000000),(350000000,450000000),(450000000,500000000),(500000000,550000000)]:
                    length=du(U,md(s,U-du(mu(high,B),4037000000)))
                    diff=max(0,5*U//18-du(length,vlow))
                    if dd(md(diff,diff),length)<mu(du(mu(frac,1550000000),450000000),du(max(0,550000000-low),low)):good=False
                if good:lam=550000000
""" if py else """
        if(lam>=100000000 && s>=24*U && rat>=220000000 && frac<=160000000){
            I vlow=U-du(max<I>(0,mu(P,K)-l),s);
            I trial=j+md(dd(550000000,450000000),md(md(frac,frac),1550000000))/2;
            if(vlow>0 && 18*trial<=13*budget){
                bool good=true;
                I low=lam;
                for(I high:{250000000,350000000,450000000,500000000,550000000}){
                    I length=du(U,md(s,U-du(mu(high,B),4037000000)));
                    I diff=max<I>(0,5*U/18-du(length,vlow));
                    if(dd(md(diff,diff),length)<mu(du(mu(frac,1550000000),450000000),du(max<I>(0,550000000-low),low)))good=false;
                    low=high;
                }
                if(good)lam=550000000;
            }
        }
"""
    start='if budget<=j:' if py else 'if(budget<=j)'
    c=c.replace(start,f'''{decl}lam=md(dd(4037000000,B),dd(l,U+l)){semi}
        {decl}unused={mx}0,md(p,k)-L-du(S+B-U,B)){semi}
        {decl}frac=dd(unused,S){semi}{boost}
        j+=md(dd(lam,U-lam),md(md(frac,frac),{"(1550000000 if lam==550000000 else U)" if py else "(lam==550000000?1550000000:U)"})){div}2{semi}
        '''+start)
    test='budget=logone(c1-U)-'
    assert c.count(test)==1
    z='md(y0,max(0,md(p,k)-L))' if py else 'md(y0,max<I>(0,md(p,k)-L))'
    return c.replace(test,f'budget=logone(c1-U)-md({z},{z}){div}452-')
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
        factor=max(base,du(U+logtop+du(mu(gtop+2*U,logtop)-2*gtop,max(p,12*U))+47000000,4037*U//1000))
        chosen,chosenerr=base,mu("""),
    ('        error=mu(u.Shi',"""        I gtop=min<I>(11*U,mu(P,K)), logtop=logone(gtop);
        I factor=max<I>(price,du(U+logtop+du(mu(gtop+2*U,logtop)-2*gtop,max<I>(p,12*U))+47000000,4037*U/1000));
        error=mu(u.Shi"""),
    ('band[1]*U//16','du(min(band[1]*U,U+mu(P,U+K)),md(4037*U//1000,4037*U//1000))'),
    ('u.Shi*U/16','du(min(u.Shi*U,U+mu(P,U+K)),md(4037*U/1000,4037*U/1000))'),
    # Keep a shared integer literal with the same type as box_x in C++.
    ('dd(md(jlo,jlo),656*P)','md(U+dd(U,P),dd(md(jlo,jlo)+226*md(max(box_x,134000000+0*box_x),max(box_x,134000000+0*box_x)),452*P))'),
    ('))/4<F(110,100)', '))/F(4037,1000)<F(110,100)'),
    ('F(405,100)','F(406,100)'),('330,10000','470,10000'),('300,10000','425,10000'),
    ('120,10000','170,10000'),('12000000','17000000'),('300,g0','213,g0'),
    ('48*328','48*226'),('656*P','452*P'),('351,10000','500,10000'),
    ('308,10000','437,10000'),('30800000','43700000'),('314,10000','444,10000'),
    ('31400000','44400000'),('51,1000','73,1000'),('51000000','73000000'),
    ('90,10000','133,10000'),('9000000','13300000'),
    ('24?12:u.Shi==29?18:u.Shi==30?22:u.Shi==32?23:u.Shi==36?14','24?23:u.Shi==29?30:u.Shi==30?36:u.Shi==32?37:u.Shi==36?29'),
    ('source.read_text()', "source.read_text().replace('A=405*U','A=406*U')")]),{'__file__':__file__})
