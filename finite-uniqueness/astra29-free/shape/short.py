#!/usr/bin/env python3
"""Finite part of the width theorem. Check all coordinates against a certified radius."""
from pathlib import Path
import subprocess, sys, os
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'extras'))
from atlas import evaluate
from fixed import req, I, ONE

def verify(s,y):
    row=evaluate(s,y)
    m,r,*a=s.split()
    a=list(map(I.hex,a))
    m=int(m)
    rad=I.rational(F(row.split()[8]))
    req(all((x+rad).hi<ONE//8 for x in a),'radius range')
    rr=I.hex(r)
    coords=[x+I(-rad.hi,rad.hi) for x in a]
    req(100*m*coords[0].lo>13*ONE and 5*m*coords[-1].hi<8*ONE,'length bounds')
    qi=rr+I(-rad.hi,rad.hi)
    for x,y in zip(coords,coords[1:]):
        q=qi  # Intervals for all coordinates include their individual errors.
        L=q*(1/x-1/y)
        req(L.lo>ONE//8 and L.hi*100<93*ONE,('L',m,q,L))
        req(((1+x/q)*L).hi<ONE,'decreasing relative step')
        qi+=x
    # Direct interval bounds on all second differences divided by a^3.
    for x,y,z in zip(coords,coords[1:],coords[2:]):
        curv=(2*y-x/(1-x)-(1-y)*z)/(y**3)
        req(curv.lo*100>ONE and curv.hi<128*ONE,('triple',m,curv))
    # Width difference sign at the two ends. The expression before the
    # omitted positive product has gradient norm <2.
    l=(1-a[0])*a[1]-a[0]
    h=a[-2]-(1-a[-2])*a[-1]
    req((l-2*rad).lo>0 and (h-2*rad).lo>0,'end signs')
    lo=min((2*b-x/(1-x)-(1-b)*z).lo for x,b,z in zip(a,a[1:],a[2:]))
    score=I(lo)-3*rad
    req(score.lo>0,(m,score,rad))
    return score.lo*m**3,rad.hi

def run():
    os.chdir(ROOT)
    minscore=ONE*10
    maxrad=cnt=0
    for start in range(7,500,12):
        ids=list(range(start,min(start+12,500)))
        raw=subprocess.run(['.build/centers',*map(str,ids)],capture_output=True,text=True,check=True).stdout
        bounds=subprocess.run(['.build/centers'],input=raw,capture_output=True,text=True,check=True).stdout
        req(len(raw.splitlines())==len(bounds.splitlines())==len(ids),'length')
        for m,s,r in zip(ids,raw.splitlines(),bounds.splitlines()):
            req(int(s.split()[0])==m,'order')
            sc,ra=verify(s,r)
            maxrad=max(maxrad,ra)
            minscore=min(minscore,sc)
            cnt+=m-2
        print('checked width differences through m',ids[-1],flush=True)
    req(minscore*100>ONE,'claimed margin')
    print(f'PASS m=7..499, lengths, ratios, endpoint signs, {cnt} triples in (.01,128) hazard units, m^3 rescaled difference > .01, diagnostic minimum {minscore/ONE:.8g}, largest radius {maxrad/ONE:.8g}')
if __name__=='__main__':run()
