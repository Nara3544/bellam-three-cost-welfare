"""Use the projection decrement only up to the finite odds allowance."""
def strengthen(source,n,allowance):
    assert n>=3 and 0<allowance<=10**9
    cpp='const I qhi=' in source
    gain='gain' if cpp else 'gap'
    anchor='I gtop=min<I>(11*U,' if cpp else 'gtop=min(11*U,'
    assert source.count(anchor)==1
    clip=f'min<I>({allowance},gain)' if cpp else f'min({allowance},gap)'
    assert source.count(clip)==1
    m=n-2
    steps=[
        ('floorX',f'U+dd(md(P,k)+4037000000-{allowance},U+P)'),
        ('ratioX','dd(floorX-U,floorX+U)'),
        ('sqX','md(ratioX,ratioX)'),
        ('logX','2*md(ratioX,U+md(sqX,U//3+md(sqX,U//5+md(sqX,U//7))))'),
        ('tailX','max(0,logX-du(L,p))'),
        ('dropX',f'md(md(p,md(tailX,tailX))//{2*m},U+dd(2*tailX,{3*m}*U))'),
        ('firstX','max(box_x,133000000)'),
        ('initialX','md(dd(md(firstX,firstX),2*P),U+dd(2*firstX,3*P))'),
        ('creditX','md(floorX,r+md(U+dd(U,P),initialX+dropX))')]
    code=''
    for name,expr in steps:
        if cpp:
            expr=expr.replace('//','/').replace('max(','max<I>(')
            code+=f'I {name}={expr};\n        '
        else:
            code+=f'{name}={expr}\n        '
    code+=gain+'=max('+gain+',creditX)'+(';' if cpp else '')+'\n        '
    return source.replace(anchor,code+anchor)
