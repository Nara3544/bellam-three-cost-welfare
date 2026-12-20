"""Bound total low mass from above by first-rank stationarity."""
def strengthen(source):
    cpp='const I qhi=' in source
    def edit(anchor,replacement):
        nonlocal source
        assert source.count(anchor)==1,anchor
        source=source.replace(anchor,replacement)
    if cpp:
        edit('static I low_mass,box_mass','static I low_mass,box_ceiling,box_mass')
        edit('box_mass=low_mass;', 'box_ceiling=0;box_mass=low_mass;')
        edit('box_w=w;','''box_w=w;
        I leftH=md(cq,md(U+L,U+L)), rightH=mu(B-U,L);
        box_ceiling=du(mu(rightH,U+mass+E),leftH+rightH)-U;
        if(box_ceiling<mass)return true;
        ''')
        anchor='I slope=du(mu(max<I>(0,mu(P,K)-l-box_mass)'
        edit(anchor,'''if(box_ceiling && h<U)value=min(value,optimize(box_ceiling,h,P,cap,lam));
        '''+anchor)
    else:
        edit('global box_mass,box_x,box_w','global box_mass,box_x,box_w,box_ceiling\n    box_ceiling=0')
        anchor='box_mass,box_x,box_w=max(low_mass,mass),x,w'
        edit(anchor,anchor+'''
        leftH=md(cq,md(U+L,U+L))
        rightH=mu(B-U,L)
        box_ceiling=du(mu(rightH,U+mass+E),leftH+rightH)-U
        if box_ceiling<mass:return''')
        anchor='slope=du(mu(max(0,mu(P,K)-l-box_mass)'
        edit(anchor,'''if box_ceiling and h<U:val=min(val,opt(box_ceiling,h,P,cap,lam))
        '''+anchor)
    return source
