"""Apply the dual-gap test to 173 through 181 costs."""
from pathlib import Path
src=Path(__file__).with_name('verify_mean_gap.py').read_text()
for a,b,n in [
 ('213,g0','172,g0',1),('214..226','173..181',1),
 ('4055','4059',1),('5055','5059',2),('226','181',3),('452','362',4),
 ('24:23,29:30,30:36,32:37,36:29','24:2850,29:3631,30:4236,32:4344,36:3403',1),
 ('24?23:u.Shi==29?30:u.Shi==30?36:u.Shi==32?37:u.Shi==36?29',
  '24?2850:u.Shi==29?3631:u.Shi==30?4236:u.Shi==32?4344:u.Shi==36?3403',1),
 ('47000000','57800000',2),('470,10000','578,10000',1),
 ('425,10000','525,10000',1),('170,10000','210,10000',1),
 ('17000000','21000000',1),('500,10000','620,10000',1),
 ('437,10000','540,10000',1),('43700000','54000000',1),
 ('444,10000','549,10000',1),('44400000','54900000',1),
 ('73,1000','91,1000',1),('73000000','91000000',1),
 ('133,10000','165,10000',1),('13300000','16500000',1),
]:
    if src.count(a)!=n:raise ValueError((a,src.count(a)))
    src=src.replace(a,b)
src=src.replace("('90,10000','165,10000')","('F(90,10000)','F(165,10000)')").replace("('9000000','16500000')","('>=9000000','>=16500000')").replace("'9000000':2","'>=9000000':2")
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
    assert any(row[0]==33*Q for row in out)
    return out

def scale(source):
    source=source.replace('42:87,48:75,54:67','42:86,48:74,54:67')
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
        assert source.count('36:3403')==1
        source=source.replace('36:3403','36:(1452 if L>=33*Q else 3403)')
    else:
        a='chosen,chosenerr=price,err'
        b='I price=u.price,error=u.error;'
        assert source.count(a)==source.count(b)==1
        source=source.replace(a,a+'\n        if band[1]==36 and md(p,U+k)>=32*U:chosenerr=14520000')
        source=source.replace(b,b+'\n    if(u.Shi==36 && md(p,U+k)>=32*U)error=14520000;')
    return source
assert src.count('    return src')==1
src=src.replace('    return src','    return scale(src)')
src=src.replace("common),{'__file__':__file__}", "common),{'__file__':__file__,'refine':refine}")
exec(src,{'__file__':__file__,'scale':scale,'refine':refine})
