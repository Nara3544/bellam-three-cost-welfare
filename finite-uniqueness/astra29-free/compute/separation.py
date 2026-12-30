"""Find the first width-peak/last-mass-transition rank gap of three.
This reruns actual integer interval validations, not a fitted extrapolation.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import subprocess
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import accurate as cert
from fixed import req

first,last=4002,8327
store=Path('.build/extended')
filename=Path('results/separation.tsv')

def work(k):
    raw=subprocess.check_output(['.build/fast',str(k-1)],text=True,env=dict(os.environ,STAGES='3'))
    req(int(raw.split()[0])==k-1,'length')
    try:
        row=cert.validate(raw,9)
    except ArithmeticError:
        row=cert.validate(raw,18)
    path=store/f'{k}.row'
    tmp=path.with_suffix('.tmp')
    tmp.write_text(row+'\n')
    tmp.replace(path)
    return k

def write():
    rows=[]
    for k in range(first,last+1):
        row=(store/f'{k}.row').read_text().strip()
        req(len(row.split())==len(cert.HEAD.split()) and int(row.split()[0])==k,'order')
        rows.append(row)
    filename.write_text(cert.HEAD+'\n'+'\n'.join(rows)+'\n')

def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle,delimiter='\t'))

def inspect():
    rows=read(Path('results/accurate.tsv'))+read(filename)
    req([int(row['k']) for row in rows]==list(range(8,last+1)),'coverage')
    tally=Counter()
    steps=Counter()
    latest=None
    for row in rows:
        k=int(row['k'])
        h=[int(i) for i in row['hazard_bends'].split(',')]
        f=[int(i) for i in row['mass_bends'].split(',')]
        p=int(row['peak_rank'])
        if k>=first:
            req(len(h)==2 and h[0]==1 and 1<-h[1]<=k-3,'hazards')
            req(len(f)==3 and f[0]==1 and 1<-f[1]<f[2]<=k-3,'masses')
        ranks=(p,-h[-1],-f[-2],f[-1])
        if latest:
            for new,old in zip(ranks,latest):
                req(0<=new-old<=1,('rank monotonicity',k,old,new))
        latest=ranks
        gap=p-f[-1]
        if k<last:req(0<=gap<=2,('smaller gap',k,gap))
        else:req(gap==3,('first gap',k,gap))
        tally[gap]+=1
        steps[int(row['N'])]+=1
    companion=read(Path('results/separation-witness.tsv'))
    req(len(companion)==1 and int(companion[0]['k'])==last,'witness')
    for key in ['peak_rank','hazard_bends','mass_bends']:
        req(rows[-1][key]==companion[0][key],key)
    print('PASS all ranks through',last,'are nondecreasing, increments zero or one')
    print('counts',len(rows),sorted(tally.items()))
    print('extra degrees',[(n,steps[n]) for n in (9,18)])
    print('first gap 3 at',last,'ranks',latest)
    print('PASS rank separation')

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--jobs',type=int,default=3)
    ap.add_argument('--resume',action='store_true')
    ap.add_argument('--inspect',action='store_true')
    opts=ap.parse_args()
    if not opts.inspect:
        store.mkdir(parents=True,exist_ok=True)
        todo=[k for k in range(last,first-1,-1) if not opts.resume or not (store/f'{k}.row').exists()]
        start=time.monotonic()
        print('Running',len(todo),'rows',flush=True)
        with ProcessPoolExecutor(max_workers=opts.jobs) as pool:
            for i,k in enumerate(pool.map(work,todo),1):
                if i%50==0 or i==len(todo):
                    print(f'rows {i}/{len(todo)}, k={k}, elapsed {time.monotonic()-start:.2f}s',flush=True)
        write()
    inspect()

if __name__=='__main__':main()
