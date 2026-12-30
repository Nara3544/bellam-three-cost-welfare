"""Use integer arithmetic on the outward-rounded decimal tables.
Run only after the interval validations. This is an audit, not the generator.
"""
from pathlib import Path
import csv
from collections import Counter
import os, sys

ROOT=Path(__file__).resolve().parents[1]
os.chdir(ROOT)
SCALE=10**58
UNIT=10**22

def need(test,message):
    if not test:raise ValueError(message)

def integer(s):
    a,b=s.split('.')
    need(a.isdecimal() and b.isdecimal() and len(b)<=58,s)
    return int(a+b+'0'*(58-len(b)))

def read(name):
    with Path('results',name+'.tsv').open() as h:
        rdr=csv.DictReader(h,delimiter='\t')
        rows=list(rdr)
        idx=[int(r['k']) for r in rows]
        need(idx==list(range(8,4002)),(name,'missing rows'))
        return rows

def split(s):
    parts=[int(p) for p in s.split(',')]
    need(abs(parts[0])==1 and all(abs(i)<abs(j) and i*j<0 for i,j in zip(parts,parts[1:])),s)
    return parts

def first_ambiguous(points,label):
    for step in range(1,30):
        nxt=[(a-d,b-c) for (a,b),(c,d) in zip(points,points[1:])]
        unknown=next((i for i,(a,b) in enumerate(nxt) if a<=0),None)
        if unknown is not None:
            print('positive differences',label,'1..'+str(step-1),'first unresolved forward order',step,
                  'first uncertified start',unknown+8)
            return step-1
        points=nxt
    raise ValueError('increase scan limit')

def main():
    new=read('accurate')
    old=read('values')
    rowsets={key:[] for key in ('K','welfare','r','a1','am')}
    peaks=[];early=[];late=[];turns=[]
    radmax=(0,-1)
    for one,two in zip(new,old):
        k=int(one['k'])
        rad=integer(one['radius'])
        radmax=max(radmax,(rad,k))
        need(rad>0 and int(one['N'])>0,(k,'radius or truncation order'))
        for key in ['K','welfare']:
            def interval(row):
                lhs,rhs=integer(row[key+'_lo']),integer(row[key+'_hi'])
                need(0<lhs<=rhs,(key,k,lhs,rhs))
                return lhs,rhs
            lo,hi=interval(one)
            lo0,hi0=interval(two)
            need(max(lo,lo0)<=min(hi,hi0),(k,key,'separate enclosures'))
            rowsets[key].append((lo,hi))
        a,b=rowsets['K'][-1]
        c,d=rowsets['welfare'][-1]
        need(c*(SCALE+b)<=b*SCALE and d*(SCALE+a)>=a*SCALE,(k,'odds conversion'))
        for key in ['r','a1','am']:
            coord=integer(one[key+'_trial'])
            rowsets[key].append((coord-rad,coord+rad+UNIT))
        peak=int(one['peak_rank'])
        need(1<peak<k-1,(k,'peak'))
        peaks.append(peak)
        u,v=map(split,(one['hazard_bends'],one['mass_bends']))
        need(abs(u[-1])<=k-3 and abs(v[-1])<=k-3,(k,'out of range'))
        need((u==[-1] if k<411 else len(u)==2 and u[0]==1 and u[1]<0),(k,'hazards',u))
        need((len(v)==2 and v[0]==-1 if k<17 else len(v)==3 and v[0]==1 and v[1]<0),(k,'masses',v))
        turns.append(-u[-1])
        early.append(-v[-2])
        late.append(v[-1])
    print('PASS 3994 rows, k=8..4001. Both enclosures overlap for K and welfare at every k.')
    print('max radius',str(radmax[0]//UNIT),'*10^-36 at k',radmax[1])
    for key,pts in rowsets.items():
        wide=max((b-a,8+i)for i,(a,b) in enumerate(pts))
        print('maximum width',key,wide[0],'*10^-58 at k',wide[1])
        high=first_ambiguous(pts,key)
        need(high>=(12 if key in ('K','welfare') else 3),'difference order')
    print('PASS hazard second differences: negative through k=410, then + -')
    print('PASS mass second differences: - + through k=16, then + - +')
    for key,arr in [('width peak',peaks),('hazard first negative',turns),
                    ('mass first negative',early),('mass last transition',late)]:
        delta=Counter(v-u for u,v in zip(arr,arr[1:]))
        need(set(delta)<={0,1},(key,delta))
        print(key,'range',arr[0],arr[-1],'repeats',delta[0],'increases by 1',delta[1])
    offsets=Counter(u-v for u,v in zip(peaks,late))
    need(set(offsets)=={0,1,2},offsets)
    print('width peak minus mass last transition counts',sorted(offsets.items()))
    print('PASS integer table analysis')

if __name__=='__main__':main()
