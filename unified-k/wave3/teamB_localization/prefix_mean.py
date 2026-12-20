"""Feed the cost floor back into the live hazard budget."""
def improve(code, py):
    anchor='        R0=md(cq,' if py else '        I R0=md(cq,'
    assert code.count(anchor)==1
    insert='''        E0=mu(P,K)-l-low_mass
        if E0<=0:return
        x0=0
        for it in range(6):
            x0=dd(md(md(cq,U+low_mass),md(U+x0,U+x0)),mu(B-U,E0))
            if x0>L:return
        if p+l>x0:
            c1=min(c1,du(mu(S+B-U,max(0,U-md(U+x0,h0))),p+l-x0))
''' if py else '''        I E0=mu(P,K)-l-low_mass;
        if(E0<=0)return true;
        I x0=0;
        for(int it=0;it<6;++it){
            x0=dd(md(md(cq,U+low_mass),md(U+x0,U+x0)),mu(B-U,E0));
            if(x0>L)return true;
        }
        if(p+l>x0)c1=min(c1,du(mu(S+B-U,max<I>(0,U-md(U+x0,h0))),p+l-x0));
'''
    return code.replace(anchor,insert+anchor)
