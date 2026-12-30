"""Rebuild the two certificates with integer round-to-nearest binary64
operators. The original solver and native results are left unchanged.
"""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from compare import compare

root=Path(__file__).resolve().parents[1]
work=root/'.build'/'integer'
out=root/'results'

def rep(s,a,b):
    if a not in s:raise ArithmeticError(a)
    return s.replace(a,b)

def stage():
    work.mkdir(exist_ok=True,parents=True)
    for d in ('src','tests','extras','general','shape','stability'):
        (work/d).mkdir(exist_ok=True)
        for f in (root/d).iterdir():
            if f.is_file() and f.suffix in ('.cpp','.hpp','.sh','.py'):
                shutil.copy2(f,work/d/f.name)
    for f in ('compile.sh','replay.py'):
        shutil.copy2(root/f,work/f)
    def modify(file,items):
        dst=work/'src'/file
        s=dst.read_text()
        for a,b in items:s=rep(s,a,b)
        dst.write_text(s)
    dst=work/'src'/'arithmetic.hpp'
    s='#include "softfloat.hpp"\n'+dst.read_text()
    for j in ('l','h'):
        for op,name,k in [('+','plus',j),('-','minus','h' if j=='l' else 'l')]:
            s=rep(s,'x.'+j+op+'y.'+k,'soft::'+name+'(x.'+j+',y.'+k+')')
        for k in ('l','h'):
            s=rep(s,'x.'+j+'*y.'+k,'soft::times(x.'+j+',y.'+k+')')
        s=rep(s,'x.'+j+'*x.'+j,'soft::times(x.'+j+',x.'+j+')')
        s=rep(s,'1/y.'+j,'soft::reciprocal(y.'+j+')')
    s=rep(s,'x.mag()*x.mag()','soft::times(x.mag(),x.mag())')
    s=rep(s,'std::sqrt(','soft::root(')
    s=rep(s,'std::frexp(','soft::scale(')
    s=rep(s,'y*=2,--j','y=soft::times(y,2),--j')
    dst.write_text(s)
    shutil.copy2(root/'tests'/'softfloat.hpp',work/'src'/'softfloat.hpp')
    modify('metric.cpp', [('up(x.h-p.r)','up(soft::minus(x.h,p.r))'),
                          ('down(p.r+v.l)','down(soft::plus(p.r,v.l))'),
                          ('up(6*p.lower)','up(soft::times(6,p.lower))')])
    modify('collective.hpp',[('up(grid[j].top+e.am.h)','up(soft::plus(grid[j].top,e.am.h))')])
    modify('newton.hpp',[('up(2./3)','up(soft::times(2,soft::reciprocal(3)))')])
    modify('flow.hpp',[('down(1-x)','down(soft::minus(1,x))')])
    for f in [root/'tests'/'softfloat.hpp',root/'tests'/'soft_replay.py',dst]:
        print('SHA256',f.name,hashlib.sha256(f.read_bytes()).hexdigest(),flush=True)

def run(name,args):
    log=work/(name+'.txt')
    print('Starting',name,flush=True)
    with log.open('w') as fp:
        subprocess.run(args,cwd=work,stdout=fp,stderr=subprocess.STDOUT,check=True)
    print('Success',name,flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--stage',action='store_true',help='prepare files and run scalar operator tests only')
    ap.add_argument('--compare',action='store_true',help='inspect prior logs only')
    ap.add_argument('--jobs',type=int,default=3,help='processes per certificate')
    args=ap.parse_args()
    if not args.compare:
        stage()
        tmp=work/'.build'/'tmp'
        tmp.mkdir(exist_ok=True,parents=True)
        os.environ['TMPDIR']=str(tmp)
        cxx=os.getenv('CXX','c++')
        subprocess.run([cxx,'-std=c++20','-O3','-ffp-contract=off','-fno-fast-math',
                        'tests/soft_test.cpp','-o','.build/soft-test'],check=True,cwd=work)
        subprocess.run(['.build/soft-test'],check=True,cwd=work)
        if args.stage:return
        command=lambda p:[sys.executable,'-B',p,'--jobs',str(args.jobs)]
        with ThreadPoolExecutor(max_workers=2) as pool:
            futures=[pool.submit(run,'family',command('replay.py')),
                     pool.submit(run,'reduction',command('general/replay.py'))]
            for f in futures:f.result()
    for name in ['reduction','family']:
        lines=(work/(name+'.txt')).read_text().splitlines()
        for row in lines:
            if row.startswith(('PASS','Source checksum','General source checksum','Elapsed ')):
                print(row)
    compare(out,work/'results')

if __name__=='__main__':
    main()
