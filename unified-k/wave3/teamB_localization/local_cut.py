"""Extra startup box rejection, with the same fixed point helpers as STARTUP."""
cpp = """
    if(L<=U){
        const I B=5049*U/1000;
        I s=max(u.Slo*U,U+md(p,U+k)), S=min(u.Shi*U,U+mu(P,U+K));
        I h0=dd(U+r,P+U+r), h1=du(U+R,p+U+R);
        I y0=dd(max<I>(0,U-mu(U+L,h1)),P);
        I c1=du(S+B-U,p+U+l), cq=md(s+4*U,h0);
        I R0=md(cq,U+dd(dd(l,P+l),U+L));
        if(R0>=B)return true;
        if(c1<=U||cq>=B)return true;
        I debit=md(y0,max<I>(0,md(p,k)-L-du(S+B-U,B)));
        I budget=logone(c1-U)-dd(debit,U-h0);
        I rat=dd(U+dd(4*U,S),B), vv=dd(rat,2*U-rat);
        I j=2*md(vv,U+md(vv,vv)/3);
        if(budget<=j)return true;
        I mass=dd(R0+md(B,dd(md(budget,j),budget-j)),B-R0);
        I E=mu(P,K)-l-mass;
        if(E<=0)return true;
        if(u.Slo==24||u.Slo==29){
            I z=md(y0,max<I>(0,md(p,k)-L)), t=logone(c1-U);
            I v=dd(z,2*U+z), j0=2*md(v,U+md(v,v)/3);
            if(t<=j0)return true;
            I w=dd(md(t,j0),t-j0);
            E-=md(135*U/1000,w);
            if(E<=0)return true;
        }
        if(P>=9*U){
            I slope=dd(U-L,mu(U+L,P));
            I saving=md(4*U-L,E)-4*mass;
            if(saving>0)E-=md(slope,saving);
        }
        if(md(md(cq,U+mass),md(U+L,U+L))>mu(mu(B-U,E),L))return true;
    }
"""
py = """
    if L<=U:
        B=5049*U//1000
        s=max(band[0]*U,U+md(p,U+k))
        S=min(band[1]*U,U+mu(P,U+K))
        h0=dd(U+r,P+U+r)
        h1=du(U+R,p+U+R)
        y0=dd(max(0,U-mu(U+L,h1)),P)
        c1=du(S+B-U,p+U+l)
        cq=md(s+4*U,h0)
        R0=md(cq,U+dd(dd(l,P+l),U+L))
        if R0>=B:return
        if c1<=U or cq>=B:return
        debit=md(y0,max(0,md(p,k)-L-du(S+B-U,B)))
        budget=logone(c1-U)-dd(debit,U-h0)
        rat=dd(U+dd(4*U,S),B)
        vv=dd(rat,2*U-rat)
        j=2*md(vv,U+md(vv,vv)//3)
        if budget<=j:return
        mass=dd(R0+md(B,dd(md(budget,j),budget-j)),B-R0)
        E=mu(P,K)-l-mass
        if E<=0:return
        if band[0] in (24,29):
            z=md(y0,max(0,md(p,k)-L))
            t=logone(c1-U)
            v=dd(z,2*U+z)
            j0=2*md(v,U+md(v,v)//3)
            if t<=j0:return
            w=dd(md(t,j0),t-j0)
            E-=md(135*U//1000,w)
            if E<=0:return
        if P>=9*U:
            slope=dd(U-L,mu(U+L,P))
            saving=md(4*U-L,E)-4*mass
            if saving>0:E-=md(slope,saving)
        if md(md(cq,U+mass),md(U+L,U+L))>mu(mu(B-U,E),L):return
"""
