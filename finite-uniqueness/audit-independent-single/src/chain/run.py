"""Certify a weighted matrix kernel for every pair of widths in the ordered region."""
import argparse, os, sys, shutil, tempfile, shlex, subprocess, re
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mpverify import rewrite
from dyadic import edit

def main(mode):
    out=root/'logs'
    out.mkdir(exist_ok=True)
    (root/'scratch').mkdir(exist_ok=True)
    flags=['-std=c++20','-ffp-contract=off','-fno-fast-math','-O3','-I.']
    cxx=os.environ.get('CXX','c++')
    libs=[]
    entries=[]
    with tempfile.TemporaryDirectory(dir=root/'scratch',prefix='chain-') as td:
        dest=Path(td)
        if mode=='mp':
            rewrite(dest)
            paths=[]
            for opt in ('mpfr','gmp'):
                p=Path('/opt/homebrew/opt')/opt
                if p.is_dir():paths.extend(['-I'+str(p/'include'),'-L'+str(p/'lib')])
            flags+=shlex.split(os.environ['MP_FLAGS']) if 'MP_FLAGS' in os.environ else paths
            cxx=os.environ.get('MP_CXX','g++-16')
            libs=['-lmpfr','-lgmp']
            out=out/'mp'
            out.mkdir(exist_ok=True)
        elif mode=='dyadic':
            edit(dest)
        else:
            for file in root.glob('*.hpp'):shutil.copy(file,dest)
            if mode=='san':flags+=['-O1','-g','-fsanitize=address,undefined','-fno-sanitize-recover=all']
        env=dict(os.environ,LC_ALL='C',TMPDIR=td)
        (dest/'chain').mkdir(exist_ok=True)
        for file in ('kernel.cpp','kernel.hpp','sample.cpp'):
            shutil.copyfile(root/'chain'/file,dest/'chain'/file)
        for probe in ('sample','kernel'):
            subprocess.run([cxx,*flags,'chain/'+probe+'.cpp','-o',probe,*libs],cwd=dest,env=env,check=True)
            name='chain_'+probe
            res=subprocess.run(['./'+probe],cwd=dest,env=env,check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
            if probe=='sample':
                check=subprocess.run([sys.executable,'-B',root/'chain/sample.py'],cwd=dest,env=env,input=res.stdout,check=True,stdout=subprocess.PIPE)
                res.stdout=check.stdout
            result=res
            data=result.stdout.decode()
            assert data.count('PASS ')==1
            log=out/(name+'.txt')
            if mode=='dyadic':
                assert result.stdout==log.read_bytes()
                pat=r'DYAD add=(\d+) mul=(\d+) div=(\d+) sqrt=(\d+) log=(\d+)'
                assert re.fullmatch(pat,result.stderr.decode().strip())
                entries.append(result.stderr.decode().strip())
            elif mode=='san':
                assert result.stdout==log.read_bytes() and not result.stderr
            else:
                assert not result.stderr
                p=dest/'temp.txt'
                p.write_bytes(result.stdout)
                p.replace(log)
            print(mode,data.splitlines()[-1],flush=True)
        if mode=='dyadic':
            totals=tuple(map(sum,zip(*[map(int,re.findall(r'\d+',s)) for s in entries])))
            entries+=['PASS checked endpoints add mul div sqrt log '+' '.join(map(str,totals)),
                      'PASS byte-identical chain_kernel.txt chain_sample.txt']
            (out/'dyadic').mkdir(exist_ok=True)
            (out/'dyadic'/'chain_kernel.txt').write_text('\n'.join(entries)+'\n')
            print('PASS integer endpoints',sum(totals))
        if mode=='san':
            (out/'chain_kernel_san.txt').write_text('PASS ASan and UBSan, two byte-identical chain certificates\n')

if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',nargs='?',default='binary',choices=['binary','mp','dyadic','san'])
    main(ap.parse_args().mode)

