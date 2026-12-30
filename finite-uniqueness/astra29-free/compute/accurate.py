#!/usr/bin/env python3
"""Independent integer validation of the high-precision trial centers.
All m start at 7, displayed k count includes zero cost.
"""
import argparse, math, sys, os, subprocess, time
from functools import lru_cache
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'extras'))
from fixed import I,ONE,req,compute
os.chdir(ROOT)
STORE=Path('.build/high')
OUT=Path('results')
COLUMNS='k K_lo K_hi welfare_lo welfare_hi radius r_trial a1_trial am_trial peak_rank hazard_bends mass_bends N'
HEAD=COLUMNS.replace(' ','\t')
SAMPLES={8,9,10,11,12,13,14,20,25,50,100,200,201,250,400,500,501,1000,2000,3000,4000,4001}

@lru_cache(None)
def charts():
    limits={}
    for line in Path('.build/charts.txt').read_text().splitlines():
        m,*data=line.split()
        m=int(m)
        req(m not in limits and len(data)==2*(m+3),'chart')
        y=[I.hex(z) for z in data]
        limits[m]=[I(l.lo,h.hi) for l,h in zip(y[::2],y[1::2])]
    req(set(limits)==set(range(7,200)),'small counts')
    return limits

def exact(t):
    a,b=t.split(',')
    z=I.hex(a)+I.hex(b)
    req(z.lo==z.hi,'center is dyadic, input needs more bits')
    return z

def check_domain(r,a):
    m=len(a)
    req(m>=7 and r.lo>0 and a[0].lo>0 and a[-1].hi<ONE,'domain')
    req(all(x.hi<y.lo for x,y in zip(a,a[1:])),'ordered trial')
    Q=r+sum(a)
    def within(x,b):req(b.lo<=x.lo<=x.hi<=b.hi,'trial not in chart')
    if m<200:
        br,bq,bk,*steps=charts()[m]
        within(r,br);within(Q,bq)
        for t,b in zip(a,steps):within(t,b)
        return bk,(bq-br).lo
    def box(lo,hi):return I(I.rational(lo).hi,I.rational(hi).lo)
    br=box(.0605,.0777);bq=box(.6122,.6618)
    within(r,br);within(Q,bq)
    within(r-(Q-I.rational(.64))/4,box(.06714,.07252))
    req(sum(x.hi*x.hi for x in a)<=ONE*I.rational(.00256).lo,'B cap')
    req(a[-1].hi<=I.rational(.01124).lo,'last step')
    return box(4.0378,4.05576),(bq-br).lo

def bends(items):
    # Print the sign in the first block and the first index of each sign change.
    parts=[]
    for i,v in enumerate(items,1):
        req(v!=0,('ambiguous sign',i))
        s='+' if v>0 else '-'
        if not parts or parts[-1][0]!=s:parts.append(s+str(i))
    return ','.join(parts)

def geometry(a,rad):
    # All inputs have the same denominator ONE. Each coordinate error is <=rad.
    # The sign expressions have gradient norms below 2, 3, 5 respectively.
    u=[x.lo for x in a]
    req(8*(u[-1]+rad)<ONE and u[0]>rad,'geometry range')
    def checked(v,d):
        req(abs(v)>d,'nonzero sign')
        return v
    def diff1(x,y):return checked((ONE-x)*y-x*ONE,2*rad*ONE)
    def diff2(x,y,z):return checked(z-2*y+x,3*rad)
    def mass(x,y,z):
        return checked(z*ONE**2-2*y*(ONE-z)*ONE+x*(ONE-y)*(ONE-z),5*rad*ONE**2)
    shape=bends(diff1(x,y) for x,y in zip(u,u[1:]))
    req(shape.startswith('+1,-') and shape.count(',')==1,'peak')
    peak=int(shape.split('-')[1])
    return peak,bends(diff2(*t) for t in zip(u,u[1:],u[2:])),bends(mass(*t) for t in zip(u,u[1:],u[2:]))

def digits(v,n=58,up=False):
    j=-((-v*10**n)//ONE) if up else (v*10**n)//ONE
    req(j>=0,'nonnegative')
    a,b=divmod(j,10**n)
    return f'{a}.{b:0{n}d}'

def degree(m):
    for end,N in [(10,60),(13,56),(17,51),(23,48),(32,44),(46,40),(65,37),(92,34),
                  (135,32),(195,30),(280,28),(405,26),(580,25),(850,23),(1250,22),
                  (1800,21),(2450,20),(3200,19)]:
        if m<end:return N
    return 18

def validate(line,N=None):
    m,*values=line.split()
    m=int(m)
    r,*a=map(exact,values)
    req(len(a)==m,'input length')
    limits,loA=check_domain(r,a)
    if N is None:N=degree(m)
    trial,grad,G,err=compute(r,a,N)
    req(limits.lo<=trial.lo<=trial.hi<=limits.hi,'odds range')
    req(G.lo>=loA>0,'denominator')
    # Dual to dr^2 + dQ^2 + sum da_i^2. Any value of shift is valid.
    shift=sum(t.lo+t.hi for t in grad)//(2*(len(grad)+1))
    n2=shift**2+sum(max(abs(t.lo-shift),abs(t.hi-shift))**2 for t in grad)
    gap=-((-128*n2)//loA)
    rad=512*(math.isqrt(n2)+1)
    odds=I(trial.lo-gap,trial.hi)
    gamma=1-1/(1+odds)
    peak,bend,mbend=geometry(a,rad)
    row=[m+1,digits(odds.lo),digits(odds.hi,up=True),digits(gamma.lo),digits(gamma.hi,up=True),
         digits(rad,36,True),digits(r.lo,36),digits(a[0].lo,36),digits(a[-1].lo,36),peak,bend,mbend,N]
    return '\t'.join(map(str,row))

def run_batch(ids,record=True):
    raw=subprocess.run(['.build/fast',*map(str,(k-1 for k in ids))],check=True,text=True,
                       capture_output=True,env=dict(os.environ,STAGES='3')).stdout.splitlines()
    req(len(raw)==len(ids),'batch length')
    for k,s in zip(ids,raw):
        req(1+int(s.split()[0])==k,'batch count')
        result=validate(s)
        if record:
            if k in SAMPLES:(STORE/f'{k}.hex').write_text(s+'\n')
            path=STORE/f'{k}.tmp'
            path.write_text(result+'\n')
            path.replace(STORE/f'{k}.row')
        else:print(result)
    return ids[-1]

def assemble(first,last,name):
    centers=[]
    with (OUT/(name+'.tsv')).open('w') as out:
        print(HEAD,file=out)
        for k in range(first,last+1):
            s=(STORE/f'{k}.row').read_text().strip()
            req(len(s.split())==len(HEAD.split()) and int(s.split()[0])==k,'row')
            print(s,file=out)
            if k in SAMPLES:centers.append((STORE/f'{k}.hex').read_text())
    if centers:(OUT/(name+'-centers.txt')).write_text(''.join(centers))
    print(f'Written k={first}..{last} ({last-first+1} rows).')

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=2)
    ap.add_argument('--first',type=int,default=8)
    ap.add_argument('--last',type=int,default=4001)
    ap.add_argument('--batch',type=int,default=4)
    ap.add_argument('--one',type=int)
    ap.add_argument('--name',default='accurate')
    ap.add_argument('--resume',action='store_true')
    ap.add_argument('--assemble',action='store_true')
    opts=ap.parse_args()
    if opts.one:
        req(opts.one>=8,'k')
        print(HEAD)
        return run_batch([opts.one],False)
    a,b=opts.first,opts.last
    req(8<=a<=b and opts.jobs>0 and opts.batch>0,'arguments')
    STORE.mkdir(parents=True,exist_ok=True)
    if not opts.assemble:
        ks=[k for k in range(a,b+1) if not opts.resume or not (STORE/f'{k}.row').is_file()]
        start=time.monotonic()
        # Interleave large and small rows so that both ends are tested early.
        ks=[k for t in zip(ks[:len(ks)//2],reversed(ks[len(ks)-len(ks)//2:])) for k in t]+([ks[len(ks)//2]] if len(ks)%2 else [])
        todo=[ks[i:i+opts.batch] for i in range(0,len(ks),opts.batch)]
        print('Starting',len(ks),'rows',flush=True)
        with ProcessPoolExecutor(max_workers=opts.jobs) as pool:
            for j,k in enumerate(pool.map(run_batch,todo)):
                if j%5==0 or j+1==len(todo):print(f'Certified {min(len(ks),(j+1)*opts.batch)} of {len(ks)} rows in {time.monotonic()-start:.1f}s',flush=True)
    assemble(a,b,opts.name)
if __name__=='__main__':main()
