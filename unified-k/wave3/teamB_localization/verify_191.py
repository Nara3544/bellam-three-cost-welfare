"""Apply the dual-gap test to 191 through 201 costs."""
from pathlib import Path
src=Path(__file__).with_name('verify_mean_gap.py').read_text()
for a,b,n in [
 ('213,g0','190,g0',1),('214..226','191..201',1),
 ('4055','4057',1),('5055','5057',2),('226','201',3),('452','402',4),
 ('24:23,29:30,30:36,32:37,36:29','24:2415,29:3124,30:3714,32:3804,36:2826',1),
 ('24?23:u.Shi==29?30:u.Shi==30?36:u.Shi==32?37:u.Shi==36?29',
  '24?2415:u.Shi==29?3124:u.Shi==30?3714:u.Shi==32?3804:u.Shi==36?2826',1),
 ('47000000','52300000',2),('470,10000','523,10000',1),
 ('425,10000','475,10000',1),('170,10000','190,10000',1),
 ('17000000','19000000',1),('500,10000','560,10000',1),
 ('437,10000','489,10000',1),('43700000','48900000',1),
 ('444,10000','496,10000',1),('44400000','49600000',1),
 ('73,1000','81,1000',1),('73000000','81000000',1),
 ('133,10000','149,10000',1),('13300000','14900000',1),
]:
    if src.count(a)!=n:raise ValueError((a,src.count(a)))
    src=src.replace(a,b)
src=src.replace("('90,10000','149,10000')","('F(90,10000)','F(149,10000)')").replace("('9000000','14900000')","('>=9000000','>=14900000')").replace("'9000000':2","'>=9000000':2")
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
    return out

def scale(source):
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
    return source
assert src.count('    return src')==1
src=src.replace('    return src','    return scale(src)')
src=src.replace("common),{'__file__':__file__}", "common),{'__file__':__file__,'refine':refine}")
exec(src,{'__file__':__file__,'scale':scale,'refine':refine})
