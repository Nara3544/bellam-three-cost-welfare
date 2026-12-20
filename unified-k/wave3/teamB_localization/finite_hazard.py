"""Upper bound live hazard sum by AM-GM and keep two more atanh terms."""
def tighten(source, py, n):
    div = '//' if py else '/'
    def sub(old,new):
        nonlocal source
        assert source.count(old)==1,old
        source=source.replace(old,new)
    for v in ('v','vv'):
        q=f'md({v},{v})'
        sub(f'U+{q}{div}3)',f'U+{q}{div}3+md({q},{q}){div}5+md(md({q},{q}),{q}){div}7)')
    start=source.index('budget=logone(c1-U)')
    end=source.index('-dd(debit,P)',start)
    prefix='budget=' if py else 'I budget='
    cap=f"lg-md(lg,lg){div}{2*n}+"+('up' if py else 'cu')+f'(mu(mu(lg,lg),lg),{6*n*n})'
    lines=['lg=logone(c1-U)','haz='+cap,'budget=haz']
    sub(prefix+source[start+7:end],('\n        ' if py else ';\n        ').join(('' if py else 'I ')+x for x in lines))
    sub('t=logone(c1-U)','t=haz')
    return source
