"""Combined reciprocal estimate with a single full hazard charge."""
ROWS=((26,67,41,50),(27,68,42,55),(28,70,43,60))

def strengthen(source):
    cpp='const I qhi=' in source
    anchor='if(lam>=100000000' if cpp else 'if lam>=100000000'
    assert source.count(anchor)==1
    source=source.replace(anchor,('I rawScore=j, alphaMin=lam;' if cpp else 'rawScore=j;alphaMin=lam')+'\n        '+anchor)
    anchor='I jlive=' if cpp else 'jlive='
    assert source.count(anchor)==1
    extra=''
    for s,v,c,t in ROWS:
        cond=f's>={s}*U and B<=5100000000 and alphaMin>=150000000 and rat>=220000000 and mu(P,K)-l<=md(s,{(100-v)*10**7})'
        if cpp:
            extra+='if('+cond.replace(' and ',' && ')+'){\n'
        else:
            extra+='if '+cond+':\n'
        terms=[('fjoint','min(frac,70000000)'),
               ('trialJ',f'rawScore+md(dd({t*10**7},U-{t*10**7}),md(md(fjoint,fjoint),1550000000))//2'),
               ('mix',f'({500-4*c}*trialJ+{400+4*c}*j0)//100-4*haz')]
        for name,expr in terms:
            if cpp:
                extra+=f'            I {name}='+expr.replace('//','/').replace('min(','min<I>(')+';\n'
            else:
                extra+=f'            {name}={expr}\n'
        if cpp:
            extra+='            if(mix>0)mass=max(mass,dd(rp+md(B,mix)+bonus,B-rp));\n        }\n        '
        else:
            extra+='            if mix>0:mass=max(mass,dd(rp+md(B,mix)+bonus,B-rp))\n        '
    end='rp));' if cpp else 'rp))'
    line=next(line.strip() for line in source.splitlines() if 'mass=max(mass,dd(rp+' in line)
    assert line.endswith(end) and source.count(line)==1
    return source.replace(line,line+'\n        '+extra)
