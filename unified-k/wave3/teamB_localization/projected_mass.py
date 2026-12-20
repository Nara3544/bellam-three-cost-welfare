"""Guarded lower bound on projected mass and logarithmic tail length."""
def strengthen(source,n):
    m=n-2
    cpp='const I qhi=' in source
    old=f'md(dd(md(J,J),{2*m}*P),U+dd(2*J,{3*m}*P))'
    assert source.count(old)==1
    anchor='I base=md(price,el(k))' if cpp else 'base=md(price,el(k))'
    assert source.count(anchor)==1
    # Same sequence of integer operations in both integral engines.
    steps=[
        ('xp','U+dd(md(P,k)+4037000000-dcut,U+P)'),
        ('wlog','dd(xp-U,xp+U)'),
        ('vlog','md(wlog,wlog)'),
        ('tlog','max(0,2*md(wlog,U+md(vlog,U//3+md(vlog,U//5+md(vlog,U//7))))-du(L,p))'),
        ('extra',f'md(p,md(tlog,tlog))//{2*m}'),
        ('candidate','max(tail,extra)'),
        ('limit','mu(xp,R+mu(U+du(U,qlow),du(mu(L,del_+L),qlow-L)+candidate))')]
    if cpp:
        code='I massfloor=el(k), tail='+old+', qlow=dd(p,U+R);\n'
        code+='    if(qlow>L+U/100) for(I dcut:{100000000LL,250000000LL,500000000LL,1000000000LL}){\n'
        for key,val in steps:
            code+='        I '+key+'='+val.replace('//','/').replace('del_','del').replace('max(','max<I>(')+';\n'
        code+='        if(limit<=dcut && xp>=massfloor){massfloor=xp;tail=candidate;break;}\n    }\n    '
    else:
        code='massfloor=el(k);tail='+old+';qlow=dd(p,U+R)\n'
        code+='    if qlow>L+U//100:\n        for dcut in (100000000,250000000,500000000,1000000000):\n'
        for key,val in steps:
            code+='            '+key+'='+val+'\n'
        code+='            if limit<=dcut and xp>=massfloor:\n                massfloor=xp;tail=candidate;break\n    '
    j='I J=max<I>(0,md(p,k)-L);' if cpp else 'J=max(0,md(p,k)-L);'
    assert source.count(j)==1
    return source.replace(j,'').replace(old,'tail').replace(anchor,j+code+anchor.replace('el(k)','massfloor'))
