#!/usr/bin/env python3
"""Fraction identity replay for RADIAL_ENVELOPE.md; finite checks, not proof."""
from fractions import Fraction as F
from random import Random

if not __debug__:
    raise RuntimeError("assertions are required")


def prod(xs):
    out = F(1)
    for x in xs:
        out *= x
    return out


def tree(a):
    """Independent coordinate walk. Path multiplicities are preserved."""
    P = [F(1)]
    p = [F(0)]
    for u in a:
        P.append(P[-1]*(1-u))
        p.append(p[-1]+u)
    rows = []

    def go(h, raw, ancestors, parent_rank):
        for j in range(1,parent_rank):
            if h >= P[j]:
                continue
            u = a[j-1]
            child = P[j-1]-u*h/(1-u)
            gain = u*(1-h/P[j])
            b = 1-child+sum(a[i-1]*max(F(0),1-child/P[i])
                            for i in range(1,len(P)))
            assert F(0) <= b and (not ancestors or b < ancestors[-1])
            assert b == p[j]-gain
            rows.append((raw*gain,ancestors,b))
            go(child,raw*gain,ancestors+(b,),j)
    go(F(0),F(1),(),len(P))
    return p,P,rows


def true_value(a,K,r,q,rows):
    A = sum(a)
    C = (1+r)*q
    d = (q-1)*(1+r)-A
    g=h=gp=hp=F(0)
    for raw,anc,b in rows:
        w = raw/prod(r+x for x in anc)
        dw = -w*sum((1/(r+x) for x in anc),start=F(0))
        g += w
        gp += dw
        h += w/(r+b)
        hp += (dw-w/(r+b))/(r+b)
    return C+d*h-K*g,q+(q-1)*h+d*hp-K*gp


def residue_map(a,K,q,rows):
    d1 = q-1
    d0 = d1-sum(a)
    out = {}
    for raw,anc,b in rows:
        # D_K's gain term has no pole at the terminal coordinate b.
        c = raw*(d0-d1*b)/prod(x-b for x in anc)
        out[b] = out.get(b,F(0))+c
        for p in anc:
            c = raw*((d0-d1*p)/(b-p)-K)/prod(x-p for x in anc if x != p)
            out[p] = out.get(p,F(0))+c
    return out


def cutoff(a,K,q,p,P):
    d1 = q-1
    d0 = d1-p[-1]
    c = min(p[-2],d0/d1)
    def line(x):
        i = max(j for j in range(len(p)-1) if p[j] <= x)
        total = sum(a[j-1]*(1-P[i]/P[j]*(1+p[i]-x))*(2-P[j-1])
                    for j in range(1,i+1))
        return d0-d1*x-K*total
    ll = F(0)
    for rr in [x for x in p[1:-1] if x<c]+[c]:
        fl,fr = line(ll),line(rr)
        if fr <= 0:
            assert fl > 0 and rr>ll
            t = ll+(rr-ll)*fl/(fl-fr)
            assert line(t)==0
            return t
        ll = rr
    return c


def qmin(aa,bb,cc,lo,hi):
    if hi == lo:
        return aa*lo**2+bb*lo+cc
    if aa<=0:
        assert hi is not None
        return min(aa*x*x+bb*x+cc for x in [lo,hi])
    z=max(lo,-bb/(2*aa))
    if hi is not None:
        z=min(hi,z)
    return aa*z*z+bb*z+cc


def main():
    R=Random(3418302)
    configs=[
        [F(1,7)],
        [F(1,2),F(1,5)],
        [F(1,4),F(1,6),F(1,3)],
        [F(7,8),F(4,5),F(5,7),F(2,3)],
        [F(49,1000),F(61,1000),F(69,1000),F(76,1000),
         F(81,1000),F(86,1000),F(9,100)],
    ]
    for i in range(100):
        a=[F(R.randint(1,17),20) for _ in range(1+i%7)]
        if i%2:
            a=sorted(a)
        configs.append(a)
    negs=poss=points=passed=refined=wide=0
    for i,a in enumerate(configs):
        K=[F(13,2),F(204903,45097),F(4),F(20)][i%4]
        p,P,rows=tree(a)
        q=1/P[-1]
        d0=q-1-p[-1]
        res=residue_map(a,K,q,rows)
        assert res[0]==d0*a[0]>0
        plus=max(x for x,v in res.items() if v>0)
        assert all(x>=plus or v>=0 for x,v in res.items())
        tplus=cutoff(a,K,q,p,P)
        assert plus<=tplus<=min(p[-2],d0/(q-1))
        wide=(p[-2]>1)+wide
        refined += tplus<min(p[-2],d0/(q-1))
        for r0 in [F(1,100),F(R.randint(2,15),25),F(4)]:
            D,B=true_value(a,K,r0,q,rows)
            S=q-B
            assert S==sum(v/(r0+x)**2 for x,v in res.items())
            t=tplus if S>=0 else F(0)
            negs += S<0
            poss += S>=0
            X0=r0+t
            aa=q
            bb=D+X0*B
            cc=X0*D
            if S>=0:
                vmin=qmin(aa,bb,cc,-r0,None)
                passed += vmin>=0
            for r in [r0/20,r0/2,r0,r0*2,r0*10,F(R.randint(2,45),30)]:
                Dr,Br=true_value(a,K,r,q,rows)
                dx=r-r0
                direct=sum(v/((r0+x)**2*(r+x)) for x,v in res.items())
                assert Dr == D+B*dx+dx*dx*direct
                assert direct>=S/(r+plus)>=S/(r+t)
                E=D+B*dx+S*dx*dx/(r+t)
                assert (r+t)*E==aa*dx*dx+bb*dx+cc
                assert Dr>=E
                if S>=0 and vmin>=0:
                    assert Dr>=0
                points += 1
    assert poss and negs and passed and refined and wide
    print(f"PASS {len(configs)} hazard vectors, {poss} nonnegative-S and {negs} negative-S anchors;")
    print(f"     {points} exact radius evaluations, {passed} whole-halfline certificates,")
    print(f"     {refined} strictly improved cutoffs, {wide} examples with last pole above one")


if __name__=="__main__":
    main()
