"""Apply the dual-gap test to 125 through 128 costs."""
from pathlib import Path
src=Path(__file__).with_name('verify_mean_gap.py').read_text()
for a,b,n in [
 ('213,g0','124,g0',1),('214..226','125..128',1),
 ('4055','4067',1),('5055','5067',2),('226','128',3),('452','256',4),
 ('24:23,29:30,30:36,32:37,36:29','24:4586,29:5655,30:6325,32:6502,36:4200,42:743',1),
 ('24?23:u.Shi==29?30:u.Shi==30?36:u.Shi==32?37:u.Shi==36?29',
  '24?4586:u.Shi==29?5655:u.Shi==30?6325:u.Shi==32?6502:u.Shi==36?4200:u.Shi==42?743',1),
 ('47000000','79750000',2),('470,10000','319,4000',1),
 ('425,10000','725,10000',1),('170,10000','290,10000',1),
 ('17000000','29000000',1),('500,10000','870,10000',1),
 ('437,10000','744,10000',1),('43700000','74400000',1),
 ('444,10000','757,10000',1),('44400000','75700000',1),
 ('73,1000','124,1000',1),('73000000','124000000',1),
 ('133,10000','229,10000',1),('13300000','22900000',1),
]:
    if src.count(a)!=n:raise ValueError((a,src.count(a)))
    src=src.replace(a,b)
src=src.replace("('90,10000','229,10000')","('F(90,10000)','F(229,10000)')").replace("('9000000','22900000')","('>=9000000','>=22900000')").replace("'9000000':2","'>=9000000':2")
src=src.replace('F(406,100)','F(4067,1000)').replace('F(506,100)','F(5067,1000)')
src=src.replace("replace('A=405*U','A=406*U')","replace('A=405*U//100','A=4067*U//1000').replace('A=405*U/100','A=4067*U/1000')")
from adaptive_bins import adapt, normalize
src=adapt(src)
assert src.count('=finite(tangent_cut.')==2
src=src.replace('tangent_cut.cpp=finite(tangent_cut.cpp,False)','from narrow_bins import extend\nfrom finite_hazard import tighten\nfrom adaptive_trials import trials\nfrom prefix_mean import improve\ntangent_cut.cpp=improve(trials(tighten(extend(finite(tangent_cut.cpp,False),False),False,128),False),False)').replace('tangent_cut.py=finite(tangent_cut.py,True)','tangent_cut.py=improve(trials(tighten(extend(finite(tangent_cut.py,True),True),True,128),True),True)')
src=src.replace('134000000+0*box_x','133000000+0*box_x')
for key,bonus in [
    ('        slope-=md(dd(min(a,box_x),P),max(0,box_w-slope))',"""
        spare=max(0,box_w-slope)
        if top<box_x and del_+top>0:
            cost=dd(md(box_x-top,box_x+top),2*mu(P,P))
            save=md(md(spare,max(0,dd(p,U+R)-top)),dd(cost,U+cost))
            slope-=dd(save,del_+top)"""),
    ('        slope-=md(dd(min(a,box_x),P),max<I>(0,box_w-slope));',"""
        I spare=max<I>(0,box_w-slope);
        if(top<box_x && del+top>0){
            I cost=dd(md(box_x-top,box_x+top),2*mu(P,P));
            I save=md(md(spare,max<I>(0,dd(p,U+R)-top)),dd(cost,U+cost));
            slope-=dd(save,del+top);
        }""")]:
    assert src.count(key)==1
    src=src.replace(key,bonus.splitlines()[1]+"\n"+key+"\n"+"\n".join(bonus.splitlines()[2:]))
needle="+'\\n        '+decl+'x=0')"
assert src.count(needle)==1
src=src.replace(needle, """+('''
        if p>mu(L,U+R):
            alpha=du(mu(R,p+L)+L,p-mu(L,U+R))
            w=max(w,mass-mu(alpha,E))
            '''.rstrip() if py else '''
        if(p>mu(L,U+R)){
            I alpha=du(mu(R,p+L)+L,p-mu(L,U+R));
            w=max(w,mass-mu(alpha,E));
        }''')+'\\n        '+decl+'x=0')""")
def refine(data,env):
    Q=10**12

    L=20*Q
    out=[]
    for U,mu,k,rows in data:
        n=4 if U<=36*Q else 1
        for r in range(1,n+1):
            u=L+(U-L)*r//n
            low=out[-1][0] if out else 20*Q
            new=[]
            for t,x,p in rows:
                if t>=u:
                    break
                p=min(p,max(0,low-t))
                while p:
                    try:
                        env['root'](low,t,p)
                        break
                    except AssertionError:
                        p=p*9999//10000
                if 32*Q < U <= 36*Q and p:
                    a,b=0,low-t
                    for _ in range(24):
                        test=(a+b+1)//2
                        if not test:break
                        try:
                            env['root'](low,t,test)
                            a=test
                        except AssertionError:b=test-1
                    p=a
                new.append([t,x,p])
            fine=[]
            for i,(t,x,p) in enumerate(new):
                fine.append([t,x,p])
                if n==1:
                    continue
                end=new[i+1][0] if i+1<len(new) else u
                mid=(t+end)//2
                a,b=0,max(0,low-mid)
                if p:
                    for _ in range(16):
                        test=(a+b+1)//2
                        if not test:
                            break
                        try:
                            env['root'](low,mid,test)
                            a=test
                        except AssertionError:
                            b=test-1
                fine.append([mid,x,a])
            out.append([u,mu,k*(2 if n>1 else 1),fine])
        L=U
    assert all(any(4*row[0]==i*Q for row in out) for seq in steps.values() for i,_ in seq)
    assert all(any(8*row[0]==i*Q for row in out) for i,_ in optional)
    return out

for op in ('/','//'):
    old=f'md(4037*U{op}1000,4037*U{op}1000)'
    assert src.count(old)==1
    src=src.replace(old,old.replace(',4037',',4066'))
optional=list(enumerate((7227,7125,7017,6904,6786,6663,6535),233))
steps={32: [(122,5945),(124,5847),(125,5484),(126,5103),(127,4703)],
       36: [(129, 3800), (130, 3350), (131, 2900), (132, 2400), (134, 1400), (136, 400)]}

def scale(source):
    source=source.replace('30,215,134','30,215,133').replace('30:134','30:133').replace('134,1000','133,1000')
    source=source.replace('))/4<F(111,100)', '))/F(4037,1000)<F(111,100)')
    targets = (['    data=json'] if 'get(cap,0)' in source else
               ['36:105','36,165,105','42:87,48:75,54:67',
                'u.error+=','    low_mass=143'])
    for target in targets:
        assert source.count(target)==1,(target,source.count(target))
    source=source.replace('29,235,140','29,230,140').replace('29:235','29:230')
    source=source.replace('36:105','36:104').replace('36,165,105','36,164,104').replace('36:165','36:164')
    source=source.replace('42:87,48:75,54:67','42:86,48:74,54:66').replace("+'67'","+'66'")
    if 'get(cap,0)' in source:
        assert source.count("env['verify'](data)")==1
        # Build directly from the original mesh, before old root repairs.
        assert source.count("    fun=env.get(")==1
        source=source.split("    fun=env.get(")[0]+"    env['verify'](refine(data,env))\n"
    pairs=[('.get(cap,0)*(Q//1000)', '.get(cap,0)*(Q//100000)')] if 'get(cap,0)' in source else [
        ('.get(hi,0)*(U//1000)', '.get(hi,0)*(U//100000)'),
        (':0)*(U/1000);low_mass', ':0)*(U/100000);low_mass')]
    for a,b in pairs:
        assert source.count(a)==1
        source=source.replace(a,b)
    if 'get(cap,0)' in source:
        source=source.replace("    data=json", "    env['BANDS']=[(end,{29:71,30:84,32:87,36:91}.get(end,price),eps) for end,price,eps in env['BANDS']]\n    data=json")
    else:
        source=source.replace('u.error+=','u.price=(u.Shi==29?71*U/100:u.Shi==30?84*U/100:u.Shi==32?87*U/100:u.Shi==36?91*U/100:u.price);u.error+=')
        source=source.replace('    low_mass=143','    price={29:71,30:84,32:87,36:91}.get(hi,price)\\n    low_mass=143')
    if 'get(cap,0)' in source:
        assert source.count('30:6325')==1
        expr='6325'
        for boundary,total in optional:
            expr=f'({total-1000} if 8*L>={boundary}*Q else {expr})'
        source=source.replace('30:6325',f'30:{expr}')
        for hi,initial in ((32,6502),(36,4200)):
            key=f'{hi}:{initial}'
            assert source.count(key)==1
            expr=str(initial)
            for boundary,amount in steps[hi]:
                expr=f'({amount} if 4*L>={boundary}*Q else {expr})'
            source=source.replace(key,f'{hi}:{expr}')
    else:
        a='chosen,chosenerr=price,err'
        b='I price=u.price,error=u.error;'
        assert source.count(a)==source.count(b)==1
        py,cpp=a,b
        for boundary,total in optional:
            test=f'8*md(p,U+k)>={boundary-8}*U'
            py+=f'\n    if band[1]==30 and {test}:err={total*10000}'
            cpp+=f'\n    if(u.Shi==30 && {test})optional_error={total*10000};'
        cpp=cpp.replace(b,b+'\n    I optional_error=u.error;',1)
        assert source.count('u.price,u.error,')==1
        source=source.replace('u.price,u.error,','u.price,optional_error,')
        for hi,seq in steps.items():
            for boundary,amount in seq:
                test=f'4*md(p,U+k)>={boundary-4}*U'
                py+=f'\n        if band[1]=={hi} and {test}:chosenerr={amount*10000}'
                cpp+=f'\n    if(u.Shi=={hi} && {test})error={amount*10000};'
        flags=py.index('\n    if band[1]==30')
        after=py.index('\n        if band[1]==32')
        py=py[:flags]+py[after:]+py[flags:after]
        source=source.replace(a,py).replace(b,cpp)
    if 'get(cap,0)' not in source:
        assert source.count('witness(124,g0/(1-g0)+delta)')==1
        source=source.replace('witness(124,g0/(1-g0)+delta)', 'from verify_cubic_chord import profile\nwitness(124,g0/(1-g0)+delta,x=F(93565,100000),profile=profile)')
        assert source.count("(here/name).read_text()")==1
        source=source.replace("(here/name).read_text()", "(here/name).read_text().replace('r=(1+4/S)/B','r=(1+F(4037,1000)/S)/B')")
    if 'get(cap,0)' not in source:
        from density_price import upgrade
        assert source.count('69*U/')==2
        source=upgrade(source)
        from local_density import sharpen
        source=sharpen(source)
    if 'get(cap,0)' not in source:
        assert source.count('143*U/')==2
        source=source.replace('143*U/','142*U/').replace("replace('r=(1+4/S)/B'", "replace('F(143,100)','F(142,100)').replace('r=(1+4/S)/B'")
        from live_gap import strengthen as charge
        source=charge(source,128)
        assert source.count('with tempfile.')==1
        source=source.replace('with tempfile.', 'from projected_mass import strengthen as boost\ns=boost(s,128)\nwith tempfile.')
    return source
assert src.count('    return src')==1
src=src.replace('    return src','    return scale(src)')
src=src.replace("common),{'__file__':__file__}", "common),{'__file__':__file__,'refine':refine}")
from interior_tangent import strengthen
import tangent_cut
strengthen(tangent_cut)
normalize(tangent_cut)
assert tangent_cut.cpp.count('ix<4')==tangent_cut.py.count('range(4)')==1
tangent_cut.cpp=tangent_cut.cpp.replace('ix<4','ix<10')
tangent_cut.py=tangent_cut.py.replace('range(4)','range(10)')
exec(src,{'__file__':__file__,'scale':scale,'refine':refine})
