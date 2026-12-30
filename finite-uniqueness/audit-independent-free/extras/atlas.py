#!/usr/bin/env python3
"""Produce certified enclosures for requested support sizes k (including zero).
Run the uniqueness/curvature proof in replay.py as well.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from math import comb
from pathlib import Path
import argparse, os, subprocess, sys, time

from fixed import I, ONE, req, enclosure

BASE=Path(__file__).resolve().parent.parent
os.chdir(BASE)
OUT=Path('results')
SCR=Path('.build/atlas')
HEAD='k K_lo K_hi welfare_lo welfare_hi r_trial a1_trial am_trial euclidean_radius N'.replace(' ','\t')
SAMPLES={250,500,1000,2000,4000,4001}

def digits(v,n=29,up=False):
    if up:
        j=-((-v*10**n)//ONE)
    else:
        j=(v*10**n)//ONE
    req(j>=0,'nonnegative bound')
    a,b=divmod(j,10**n)
    return f'{a}.{b:0{n}d}'

def evaluate(line,bound):
    kk,*val=line.split()
    mm,*raw=bound.split()
    req(kk==mm,'input order')
    m=int(mm)
    r,*a=map(I.hex,val)
    req(len(a)==m and len(raw)==4,'input length')
    kmin,kmax,amin,mu=map(I.hex,raw)
    req(mu.lo==mu.hi==ONE//256,'strong convexity')
    n=(31 if m<20 else 24 if m<55 else 17 if m<110 else
       15 if m<205 else 13 if m<410 else 11 if m<850 else
       10 if m<1500 else 9 if m<2900 else 8)
    k,gamma,rad,trial,grad,G,err=enclosure(r,a,n,kmin,kmax,amin,mu)
    req(k.lo>0 and G.lo>=amin.lo,'positive odds and denominator')
    vals=[digits(k.lo),digits(k.hi,up=True),digits(gamma.lo),digits(gamma.hi,up=True)]
    refs=[str(float.fromhex(y)) for y in (val[0],val[1],val[-1])]
    # refs are human-readable trial coordinates, not endpoints of an enclosure.
    return '\t'.join([str(m+1),*vals,*refs,digits(rad.hi,n=21,up=True),str(n)])

def single_batch(ks,record=True):
    raw=subprocess.run(['.build/centers',*map(str,(k-1 for k in ks))],
           capture_output=True,text=True,check=True).stdout
    b=subprocess.run(['.build/centers'],input=raw,capture_output=True,text=True,check=True).stdout
    rows=raw.splitlines()
    limits=b.splitlines()
    req(len(rows)==len(limits)==len(ks),'batch')
    for k,x,z in zip(ks,rows,limits):
        req(k==int(x.split()[0])+1,'k')
        s=evaluate(x,z)
        if record:
            path=SCR/f'{k}.row'
            if k<=201 or k in SAMPLES:
                (SCR/f'{k}.hex').write_text(x+'\n')
            path.write_text(s+'\n')
        else:
            print(s)
    return ks[0],ks[-1]

def combine(first,last,name='values'):
    rows=[(SCR/f'{k}.row').read_text().strip() for k in range(first,last+1)]
    txt=HEAD+'\n'+'\n'.join(rows)+'\n'
    (OUT/(name+'.tsv')).write_text(txt)
    centers=''.join((SCR/f'{k}.hex').read_text() for k in range(first,last+1)
                    if k<=201 or k in SAMPLES)
    if centers:(OUT/(name+'-centers.txt')).write_text(centers)
    audit(txt)

def audit(txt):
    rows=txt.strip().splitlines()
    req(rows.pop(0)==HEAD,'header')
    table=[v.split() for v in rows]
    keys=[int(v[0]) for v in table]
    req(keys==list(range(keys[0],keys[-1]+1)) and len(keys)==len(set(keys)),'coverage')
    err=max(F(v[8]) for v in table)
    print(f'k={keys[0]}..{keys[-1]}, rows={len(keys)}, max coordinate radius {float(err):.8g}')
    for name,idx in [('odds',1),('welfare',3)]:
        intervals=[(F(v[idx]),F(v[idx+1])) for v in table]
        req(all(0<l<=h for l,h in intervals),'positive enclosures')
        print(name,'max printed interval width',float(max(b-a for a,b in intervals)))
        for j in range(1,min(9,len(intervals))):
            # Lower bound on (-1)^j Delta^j using endpoints of the printed intervals.
            val=[sum((-1)**i*comb(j,i)*intervals[n+i][i%2] for i in range(j+1)) for n in range(len(keys)-j)]
            low=min(val)
            if low<=0:
                print(name,'no uniform sign certified at difference order',j)
                break
            print(f'PASS {name}, order {j}, smallest lower bound {float(low):.8g}, starts at k={keys[val.index(low)]}')
    return table

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--first',type=int,default=8)
    ap.add_argument('--last',type=int,default=4001)
    ap.add_argument('--jobs',type=int,default=2)
    ap.add_argument('--batch',type=int,default=6)
    ap.add_argument('--name',default='values')
    ap.add_argument('--inspect',action='store_true',help='only check the differences of an existing tsv')
    ap.add_argument('--assemble',action='store_true',help='assemble previously computed rows')
    ap.add_argument('--skip-completed',action='store_true',help='resume a calculation in .build/atlas')
    ap.add_argument('--one',type=int,help='certify a single k on stdout')
    args=ap.parse_args()
    if args.inspect:
        audit((OUT/(args.name+'.tsv')).read_text())
        return
    if args.one is not None:
        req(args.one>=8,'k starts at 8')
        print(HEAD)
        single_batch([args.one],False)
        return
    req(8<=args.first<=args.last and args.jobs>0 and args.batch>0,'arguments')
    OUT.mkdir(exist_ok=True)
    SCR.mkdir(parents=True,exist_ok=True)
    if not args.assemble:
        start=time.monotonic()
        todo=[k for k in range(args.first,args.last+1) if not args.skip_completed or not (SCR/f'{k}.row').is_file()]
        tasks=[todo[i:i+args.batch] for i in range(0,len(todo),args.batch)]
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            for j,(_,k) in enumerate(pool.map(single_batch,tasks)):
                if j%5==0 or j+1==len(tasks):
                    print('Certified through k',k,'elapsed',round(time.monotonic()-start,1),flush=True)
    combine(args.first,args.last,args.name)
if __name__=='__main__':
    main()
