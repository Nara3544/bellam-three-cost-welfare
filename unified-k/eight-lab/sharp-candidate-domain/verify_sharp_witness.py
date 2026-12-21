#!/usr/bin/env python3
"""Independent exact comparison with the pinned A2 rational witness."""
from fractions import Fraction as R
if not __debug__:
    raise RuntimeError("enable assertions")


def p_tree(a,r):
    """Full tree in original seller cost and buyer value coordinates."""
    x=1/(1+r)
    m=len(a)
    Pj=[R(1)]
    for t in a:Pj.append(Pj[-1]*(1-t))
    q=Pj[-1]
    f=[q]+[q*a[j-1]/Pj[j] for j in range(1,m+1)]
    c=[R(0)]+[1-Pj[j]*x for j in range(1,m+1)]
    mean=sum(z*t for z,t in zip(c,f))
    loss_sum,H=R(0),R(0)
    def walk(v,W,next_j):
        nonlocal loss_sum,H
        for j in range(1,next_j):
            if v==c[j]:
                continue
            assert v>c[j]
            t=c[j]-a[j-1]/(1-a[j-1])*(v-c[j])
            assert c[j-1]<=t<c[j]
            E=sum(f[h]*(t-c[h]) for h in range(j))
            loss=W*f[j]*(v-c[j])
            wt=loss/E
            loss_sum+=loss
            H+=wt
            walk(t,wt,j)
    walk(R(1),R(1),m+1)
    return (1+mean*H)/loss_sum


a=tuple(R(i,10**8) for i in (4760681,5984306,6920037,7606151,8134557,8576518,8980633))
x=R(91667995,10**8)
r=1/x-1
k=p_tree(a,r)
K=R(204903,45097)
w=k/(1+k)
cap=R(45436146362329342,10**16)
assert R(819612280863820575,10**18)<w<R(819612280863820576,10**18)<cap/(1+cap)
assert K<cap<R(91,20)<R(231,50)
assert R(907,200)<K
print("PASS actual exact witness odds strictly less than cap")
assert cap-k>R(1,10**17)
print("PASS exact cap gap > 1/10^17")
print("Exact cap displayed welfare lower bound > 819612280863820576/10^18",cap/(1+cap)>R(819612280863820576,10**18))
print("Cap vs milestone odds difference",cap-K)
