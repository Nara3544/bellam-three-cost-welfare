"""Account for the compulsory initial drop in the projected density."""
def upgrade(source):
    for py in (True,False):
        old=('base=max(base+40000000,min(69*U//100,price2))' if py else
             'price=max<I>(base+40000000,min<I>(69*U/100,price2));')
        new=('''span=dd(md(4037000000,U+p),4037000000+mu(P,K))
        length=min(l,max(0,span-U))
        if length:
            area=max(0,dd(2*length,2*U+length)-du(2*length,span))
            price2+=dd(md(band[0]*U,area),mu(A,P+length))
        base=max(base+40000000,min(85*U//100,price2))''' if py else
             '''I span=dd(md(4037000000,U+p),4037000000+mu(P,K));
        I length=min(l,max<I>(0,span-U));
        if(length){
            I area=max<I>(0,dd(2*length,2*U+length)-du(2*length,span));
            price2+=dd(md(u.Slo*U,area),mu(A,P+length));
        }
        price=max<I>(base+40000000,min<I>(85*U/100,price2));''')
        if old in source:
            assert source.count(old)==1
            source=source.replace(old,new)
    return source
