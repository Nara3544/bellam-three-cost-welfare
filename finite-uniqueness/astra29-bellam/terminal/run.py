"""Build a fresh copy, check every slab and both cases and aggregate the results."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from dyadic import edit
from mpverify import rewrite
from subspace.poly import header


def main(mode,jobs):
    assert jobs>=1
    log=root/'logs'
    (root/'scratch').mkdir(exist_ok=True)
    assert (root/'subspace/coeff.inc').read_text()==header()
    flags=['-I.','-std=c++20','-fno-fast-math','-ffp-contract=off','-O3']
    cxx=os.environ.get('CXX','c++')
    libs=[]
    with tempfile.TemporaryDirectory(dir=root/'scratch',prefix='term-') as td:
        dest=Path(td)
        if mode=='dyadic':
            edit(dest)
        elif mode=='mp':
            rewrite(dest)
            dirs=[]
            for name in ('mpfr','gmp'):
                p=Path('/opt/homebrew/opt')/name
                if p.is_dir():dirs.extend(['-I'+str(p/'include'),'-L'+str(p/'lib')])
            flags+=shlex.split(os.environ['MP_FLAGS']) if 'MP_FLAGS' in os.environ else dirs
            libs=['-lmpfr','-lgmp']
            cxx=os.environ.get('MP_CXX','g++-16')
            log=log/'mp'
        else:
            shutil.copy(root/'interval.hpp',dest)
            if mode=='san':
                flags+=['-O1','-g','-fsanitize=address,undefined','-fno-sanitize-recover=all']
        log.mkdir(parents=True,exist_ok=True)
        shutil.copytree(root/'subspace',dest/'subspace')
        shutil.copytree(root/'terminal',dest/'terminal')
        env=dict(os.environ,LC_ALL='C',TMPDIR=td)
        for stem in ('lead','driver'):
            subprocess.run([cxx,*flags,('subspace/' if stem=='lead' else 'terminal/')+stem+'.cpp','-o',stem,*libs],
                           cwd=dest,env=env,check=True)
        def task(i):
            command=['./lead'] if i<0 else ['./driver',str(i),str(i+1)]
            res=subprocess.run(command,cwd=dest,env=env,capture_output=True,text=True)
            if res.returncode:
                print(res.stdout,res.stderr,flush=True)
                res.check_returncode()
            assert res.stdout.count('PASS ')==(1 if i<0 else 2)
            if mode=='dyadic':
                assert re.fullmatch(r'DYAD add=(\d+) mul=(\d+) div=(\d+) sqrt=(\d+) log=(\d+)',res.stderr.strip())
            else:
                assert not res.stderr,res.stderr
            print(mode,res.stdout.strip(),flush=True)
            return res.stdout,res.stderr.strip()
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            entries=list(pool.map(task,range(-1,9)))
        text=''.join(x for x,_ in entries)
        out=log/'terminal.txt'
        if mode in ('binary','mp'):
            tmp=dest/'out.txt'
            tmp.write_text(text)
            tmp.replace(out)
        else:
            assert out.read_text()==text
            if mode=='dyadic':
                sums=tuple(map(sum,zip(*[map(int,re.findall(r'\d+',line)) for _,line in entries])))
                lines=[line for _,line in entries]+[
                    'PASS checked endpoints add mul div sqrt log '+' '.join(map(str,sums)),
                    'PASS byte-identical terminal.txt']
                (log/'dyadic').mkdir(exist_ok=True)
                (log/'dyadic/terminal.txt').write_text('\n'.join(lines)+'\n')
                print('PASS integer endpoints',sum(sums))
            else:
                (log/'terminal_san.txt').write_text('PASS ASan and UBSan, byte-identical terminal.txt\n')
        subprocess.run([sys.executable,'-B',str(root/'terminal/check.py'),str(log)],check=True)


if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['binary','mp','dyadic','san'],nargs='?',default='binary')
    parser.add_argument('-j','--jobs',type=int,default=3)
    args=parser.parse_args()
    main(args.mode,args.jobs)

