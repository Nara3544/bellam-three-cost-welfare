#!/usr/bin/env python3
"""Exact rational identity replay, to run beside verify_radial_envelope.py."""
from fractions import Fraction as F
from random import Random
from verify_radial_envelope import tree, true_value, residue_map

if not __debug__:
    raise RuntimeError("assertions are required")


def main():
    R=Random(52441)
    nsigned=nmid=n0=npass=tests=0
    for k in range(90):
        a=[F(R.randrange(2,23),25) for _ in range(1+k%7)]
        q=1/tree(a)[1][-1]
        _,_,rows=tree(a)
        K=(F(4),F(13,2),F(204903,45097),F(50))[k%4]
        residues=residue_map(a,K,q,rows)
        neg=[p for p,s in residues.items() if s<0]
        t=max(p for p,s in residues.items() if s>0)
        cut=t
        if neg:
            nsigned+=1
            if k%2:
                t=(t+min(neg))/2
                nmid+=1
        n0+=t==0
        assert residues[0]>0
        wt={p:(t-p)*x for p,x in residues.items()}
        assert all(x>=0 for x in wt.values())
        if t==cut:
            assert wt[t]==0
        r0=F(R.randrange(1,18),20)
        v0,b0=true_value(a,K,r0,q,rows)
        W0=(r0+t)*v0
        V0=v0+(r0+t)*b0
        poly1=V0-2*q*r0+sum(x/(r0+p)**2 for p,x in wt.items())
        poly0=W0-q*r0*r0-poly1*r0-sum(x/(r0+p) for p,x in wt.items())
        passwhole=4*q*W0>=V0**2
        npass+=passwhole
        for r in [F(1,100),r0/3,r0,r0*2,F(11,3),F(R.randrange(1,24),30)]:
            v,b=true_value(a,K,r,q,rows)
            W=(r+t)*v
            assert W==q*r*r+poly1*r+poly0+sum(x/(r+p) for p,x in wt.items())
            Wp=v+(r+t)*b
            assert Wp==2*q*r+poly1-sum(x/(r+p)**2 for p,x in wt.items())
            delta=r-r0
            error=delta*delta*sum(x/((r+p)*(r0+p)**2) for p,x in wt.items())
            assert W-W0-V0*delta-q*delta*delta == error
            assert error>=0
            if passwhole:
                assert W>=0 and v>=0
            tests+=1
    assert 0<nsigned<90 and n0 and nmid and npass
    print(f"PASS {tests} exact radial comparisons, {nsigned} signed-residue hazards,")
    print(f"     {nmid} midpoint switches, {n0} zero switches, {npass} full-halfline lower bounds")


if __name__=="__main__":
    main()
