"""Finite witness to all three extremal runs in RANKS. Same interval
validation as ACCURATE, independent of the asymptotic formulas.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from csv import DictReader
from pathlib import Path
from time import monotonic
import separation as sep
from fixed import req

sep.store=Path('.build/plateau')
sep.first=23065
sep.last=23269
sep.filename=Path('results/plateau.tsv')
def inspect():
    with sep.filename.open() as f: rows=list(DictReader(f,delimiter='\t'))
    req([int(r['k']) for r in rows]==list(range(sep.first,sep.last+1)),'range')
    def coords(r):
        h=list(map(int,r['hazard_bends'].split(',')))
        f=list(map(int,r['mass_bends'].split(',')))
        req(len(h)==2 and len(f)==3 and h[0]==f[0]==1 and h[1]<0 and f[1]<0<f[2],'signs')
        return [-h[1],-f[1],f[2],int(r['peak_rank'])]
    pts=[coords(r) for r in rows]
    req(all(0<=y-x<=1 for u,v in zip(pts,pts[1:]) for x,y in zip(u,v)),'steps')
    ds=[p-b for a,e,b,p in pts]
    req(ds==[4,3]+[4]*201+[5,4],'gap runs')
    print('PASS plateau, rows',len(pts),'degrees',sorted(set(int(r['N']) for r in rows)))
    for j in [0,1,2,len(pts)-3,len(pts)-2,len(pts)-1]:
        print('k',sep.first+j,'ranks',pts[j],'gap',ds[j])
    print('PASS successive changes -1,+1,200 unchanged,+1,-1')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=3)
    ap.add_argument('--resume',action='store_true')
    ap.add_argument('--inspect',action='store_true')
    opts=ap.parse_args()
    if not opts.inspect:
        start=monotonic()
        sep.store.mkdir(parents=True,exist_ok=True)
        todo=[k for k in range(sep.first,sep.last+1)
              if not opts.resume or not (sep.store/f'{k}.row').exists()]
        print('test rows',len(todo),flush=True)
        with ProcessPoolExecutor(max_workers=opts.jobs) as pool:
            for i,k in enumerate(pool.map(sep.work,todo),1):
                if i%10==0 or i==len(todo):
                    print('tested',i,'k',k,'time',round(monotonic()-start,1),flush=True)
        sep.write()
    inspect()
