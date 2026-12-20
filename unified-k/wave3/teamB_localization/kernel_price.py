"""Use the earlier reserve's kernel in the per-buyer startup budget."""
def strengthen(source):
    cpp='const I qhi=' in source
    anchor=('optimize(beta,mu(c,h),P,cap,lam)' if cpp else
            'opt(beta,mu(c,h),P,cap,lam)')
    assert source.count(anchor)==1
    d='du(mu(c,h),U+md(qhi,dd(a,P+a)))'
    return source.replace(anchor,anchor.replace('mu(c,h)',d))
