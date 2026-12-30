#!/usr/bin/env python3
"""General sellers: all finite covers, or a structural audit of saved logs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import re
import subprocess
import time

root=Path(__file__).resolve().parents[1]
os.chdir(root)
build=Path('.build')
results=Path('results')
tools=('trials','closure','top','front','inactive')
stamp=results/'general.sha256'

def check(ok,msg):
    if not ok:raise ValueError(msg)

def digest():
    files=[Path('src/arithmetic.hpp'),Path('general/low.hpp')]
    files.extend(Path('general',name+'.cpp') for name in tools)
    h=hashlib.sha256()
    for p in files:h.update(p.as_posix().encode()+b'\0'+p.read_bytes()+b'\0')
    return h.hexdigest()

def read(name):
    arr=(results/('general-'+name+'.log')).read_text().splitlines()
    check(arr and 'FAIL' not in '\n'.join(arr),name)
    return arr

def audit():
    check(stamp.read_text().strip()==digest(),'source mismatch')
    rows=read('trials')
    check(len(rows)==4,'trials')
    for k,cap,row in zip([8,10,14,26],['4.54370000','4.43300000','4.31300000','4.18100000'],rows):
        check(row.startswith(f'PASS k={k} cap {cap}, U-S lower ') and float(row.split()[-1])>0,row)
    rows=read('closure')
    check(len(rows)==6 and rows[-1]=='PASS low closure','closure')
    for n,row in zip([7,11,23,0],rows):
        check(row.startswith(f'N {n} ratio < ') and float(row.split()[4][:-1])<7.35,row)
    check('13005 cells' in rows[-2] and float(rows[-2].split()[3])<1,rows[-2])
    rows=read('top')
    check(len(rows)==2 and all(z.startswith('PASS ') for z in rows),'top')
    print('PASS trials, closure, contact and prefix slopes')
    inactive=front=0
    for i,cap in enumerate([8,12,24,0]):
        rows=read(f'inactive-{i}')
        line=rows[-1]
        m=re.fullmatch(r'mode (\d+) nodes (\d+) depth (\d+) leaves (\d+) secs [0-9.]+ PASS',line)
        check(m,line)
        plan,n,depth,leaves=map(int,m.groups())
        cnt=[list(map(int,q.split())) for q in rows[:-1]]
        check(i==plan and depth<=141 and n==2*leaves-1,line)
        check(all(1<=j<=25 and z>0 for j,z in cnt) and sum(z for _,z in cnt)==leaves,line)
        inactive+=leaves
        rows=read(f'front-{i}')
        line=rows[-1]
        m=re.fullmatch(r'PASS case (\d+), m cap (\d+), leaves (\d+)',line)
        check(m,line)
        plan,c,n=map(int,m.groups())
        check((i,cap)==(plan,c),line)
        line=rows[-2]
        check(line.startswith(f'case {i} nodes {2*n-1} '),line)
        fst,lst=line.split(' rejected ')
        split=list(map(int,fst.split(' split ')[1].split()))
        count=[int(z.split('=')[1]) for z in lst.split()]
        check(len(split)==9 and sum(split)==n-1 and sum(count)==n,line)
        front+=n
        print(f'PASS mode {i} inactive leaves {leaves}, front leaves {n}')
    print(f'PASS total inactive leaves {inactive}, front leaves {front}')
    print('General source checksum',digest())

def run(item):
    tool,args=item
    name='general-'+tool
    label=name+''.join('-'+str(j) for j in args)
    tmp=build/(label+'.log')
    print('Running',label,flush=True)
    with tmp.open('w') as f:
        p=subprocess.run([str(build/name)]+list(map(str,args)),stdout=f,stderr=subprocess.STDOUT)
    data=tmp.read_text()
    check(p.returncode==0 and 'FAIL' not in data and 'PASS' in data,(label,data[-1200:]))
    (results/(label+'.log')).write_text(data)
    print('Done',label,data.splitlines()[-1],flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit',action='store_true')
    p.add_argument('--jobs',type=int,default=3)
    opts=p.parse_args()
    if opts.audit:
        audit()
        return
    begin=time.monotonic()
    before=digest()
    (build/'tmp').mkdir(exist_ok=True,parents=True)
    results.mkdir(exist_ok=True)
    os.environ['TMPDIR']=str((build/'tmp').resolve())
    flags=['-std=c++20','-ffp-contract=off','-fno-fast-math','-O3','-Wall','-Wextra','-I','src']
    for tool in tools:
        subprocess.run([os.getenv('CXX','c++'),*flags,'general/'+tool+'.cpp',
                        '-o',str(build/('general-'+tool))],check=True)
    jobs=[(q,()) for q in tools[:3]]
    jobs.extend((q,(j,)) for j in range(4) for q in ('inactive','front'))
    with ThreadPoolExecutor(max_workers=opts.jobs) as pool:
        list(pool.map(run,jobs))
    check(before==digest(),'sources changed')
    stamp.write_text(before+'\n')
    audit()
    print(f'Elapsed {time.monotonic()-begin:.2f} s')

if __name__=='__main__':main()

