"""Specialize the dual-gap cut to a variable score-gap lower bound."""
def adapt(src):
    left=src.index('    boost="""')
    right=src.index("    start='if budget<=j:",left)
    block=src[left:right]
    levels=list(range(200000000,580000001,20000000))
    pairs=','.join(f'({a},{b})' for a,b in zip(['lam']+levels,levels))
    old=block.split('for low,high in [')[1].split(']:')[0]
    cpp=block.split('for(I high:{')[1].split('})')[0]
    block=block.replace(old,'BINS_PY').replace(cpp,'BINS_CPP')
    block=block.replace('1550000000','MULT')
    for a,b in [('550000000','580000000'),('450000000','420000000'),
                ('18*trial<=13*budget','trial<budget'),
                ('5*U//18','U-du(trial,budget)'),('5*U/18','U-du(trial,budget)'),
                ('BINS_PY',pairs),('BINS_CPP',','.join(map(str,levels)))]:
        assert block.count(a)==(6 if a=='550000000' else 4 if a=='450000000' else 2 if a.startswith('18*') else 1),a
        block=block.replace(a,b)
    rest=src[right:]
    assert rest.count('lam==550000000')==2
    return src[:left]+block.replace('MULT','1550000000')+rest.replace('lam==550000000','lam==580000000')


def normalize(cut):
    for name, maximum, semi in [('cpp','max<I>',';'),('py','max','')]:
        code=getattr(cut,name)
        gain=f'{maximum}(0,md(p,k)-L)'
        unused=f'{maximum}(0,md(p,k)-L-du(S+B-U,B))'
        prefix='I ' if semi else ''
        test='if(rawJ>=S)return true;' if semi else 'if rawJ>=S:return'
        for a,b in [
                (f'debit=md(y0,{unused})',f'debit={unused}'),
                ('dd(debit,U-h0)','dd(debit,P)'),
                (prefix+'v=dd(z,2*U+z)',prefix+'rawJ='+gain+semi+'\n        '+test+
                 '\n        '+prefix+'v=max(dd(z,2*U+z),dd(rawJ,2*S-rawJ))')]:
            assert code.count(a)==1,a
            code=code.replace(a,b)
        setattr(cut,name,code)
