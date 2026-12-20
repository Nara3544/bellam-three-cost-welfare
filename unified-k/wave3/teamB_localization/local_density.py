"""Use the local S interval and retain the centered kernel correction."""
def sharpen(source):
    for py in (True,False):
        lower,upper=('band[0]*U','band[1]*U') if py else ('u.Slo*U','u.Shi*U')
        anchor="G=md(p,k)+4*U"+("\n" if py else ";")
        assert source.count(anchor)==1
        start=source.index(anchor)
        end=source.index('85*U',start)
        block=source[start:end]
        assert block.count(lower)==3 and block.count(upper)==1,repr(block[:500])
        block=block.replace(lower,f'max({lower},U+md(p,U+k))').replace(upper,f'min({upper},U+mu(P,U+K))')
        block=block.replace('G=md(p,k)+4*U','G=md(p,k)+4037000000')
        assert block.count('du(2*length,span)')==1
        block=block.replace('du(2*length,span)','du(2*length,span)+dd(length+md(length,length)'+('//' if py else '/')+'2,mu(span,span))')
        source=source[:start]+block+source[end:]
    return source
