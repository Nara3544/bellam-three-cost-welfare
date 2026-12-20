"""Try intermediate triangle slopes without changing the baseline proof."""
from fractions import Fraction as F

def trials(code,py):
    start=code.index('        if lam>=' if py else '        if(lam>=')
    end=code.index('        j+=md(dd(lam,U-lam)',start)
    assert '640000000' in code[start:end] and '580000000' in code[start:end]
    choices=[(68,5),(66,7),(65,7),(64,8),(62,10),(60,13),(58,16),(56,16),(54,16),(52,16),(50,16)]
    for x,y in choices:
        assert F(155,100)*(F(78,100)+F(y*(2*x-100),300*(100-x)))**2<1
    if py:
        block=f'''        if lam>=100000000 and s>=24*U and rat>=220000000:
            vlow=U-du(max(0,mu(P,K)-l),s)
            for slope,cap in {choices}:
                if frac>cap*10000000:continue
                target=slope*10000000
                trial=j+md(dd(target,U-target),md(md(frac,frac),1550000000))//2
                if vlow<=0 or trial>=budget:continue
                low=lam
                for high in range(110000000,target+1,10000000):
                    if high<=low:continue
                    length=du(U,md(s,U-du(mu(high,B),4037000000)))
                    diff=max(0,U-du(trial,budget)-du(length,vlow))
                    if dd(md(diff,diff),length)<mu(du(mu(frac,1550000000),U-target),du(target-low,low)):break
                    low=high
                else:
                    lam=target
                    break
'''
    else:
        pairs=','.join('{%d,%d}'%item for item in choices)
        block='''        if(lam>=100000000 && s>=24*U && rat>=220000000){
            I vlow=U-du(max<I>(0,mu(P,K)-l),s);
            constexpr I choices[][2]={PAIRS};
            for(auto &row:choices){
                if(frac>row[1]*10000000)continue;
                I target=row[0]*10000000;
                I trial=j+md(dd(target,U-target),md(md(frac,frac),1550000000))/2;
                if(vlow<=0||trial>=budget)continue;
                I low=lam;
                for(I high=110000000;high<=target;high+=10000000){
                    if(high<=low)continue;
                    I length=du(U,md(s,U-du(mu(high,B),4037000000)));
                    I diff=max<I>(0,U-du(trial,budget)-du(length,vlow));
                    if(dd(md(diff,diff),length)<mu(du(mu(frac,1550000000),U-target),du(target-low,low)))break;
                    low=high;
                }
                if(low==target){lam=target;break;}
            }
        }
'''.replace('PAIRS',pairs)
    assert code[end:].count('lam>=580000000')==1
    return code[:start]+block+code[end:].replace('lam>=580000000','lam>=500000000')
