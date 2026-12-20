"""Recover the multiplier and count only live intervals beyond d."""
def strengthen(source,n):
    assert n>=3
    m=n-2
    old=f'dd(md(J,J),{2*n}*P)'
    new=(f'md(U+dd(U,qhi),md(dd(md(J,J),{2*m}*P),'
         f'U+dd(2*J,{3*m}*P)))')
    assert source.count(old)==2
    return source.replace(old,new)
