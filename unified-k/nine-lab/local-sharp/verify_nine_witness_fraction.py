#!/usr/bin/env python3
"""Literal price-coordinate comparison of the two explicit nine-cost sellers."""
if not __debug__:
    raise RuntimeError("Enable exact comparison assertions")
from fractions import Fraction as R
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
    return (1+mean*H)/(1+mean*H+loss_sum)



CENTER = tuple(map(R, ["0.041180361674201526149586991653785940754173616631912542269150993186390655796398573511766", "0.051168171183488069367165735624458768132153997988345119368928157608205788855541091219851", "0.059139445527946961261978019224369178148983889831629129439462489474342182180946586796106", "0.065153658880152120997573552999215066631937013746628996229249736224554998314156109174973", "0.069786544369037756586140502577561039306106287589483264128253616701753391134156320602610", "0.073562307535173828825995904530682047376872164479373119756005061024392135199002297221851", "0.076851589573854511372023262413510112013184638411277402725473283355516284238049551095684", "0.079919282997401891502002970788331454189995833982674014723121475847951476996693610854439", "0.919212067108201961434549678154440268203272336506199220182747406658677933548172136325190"]))
old=tuple(R(z,10000000) for z in [411804,511682,591394,651537,697865,735623,768516,799193,9192121])
N=8175668239069014854613409629559547932914478684938624341724290736013255
phi=p_tree(CENTER[:-1],1/CENTER[-1]-1)
phi0=p_tree(old[:-1],1/old[-1]-1)
assert R(N-1,10**70)<phi<R(N,10**70)<phi0<R(817566823906909671,10**18)
print("PASS independent exact price-coordinate global feasibility and strict upper witness improvement")
assert phi0-phi>R(1,10**15)
print("PASS exact feasible witness improvement > 1/10^15")
