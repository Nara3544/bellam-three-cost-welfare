"""Check the position curvatures with arbitrary discrete final segments."""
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
    with tempfile.TemporaryDirectory(dir=root/'scratch',prefix='shape-') as td:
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
        shutil.copyfile(root/'wide/shape.cpp',dest/'wide.cpp')
        subprocess.run([cxx,*flags,'wide.cpp','-o','wide',*libs],cwd=dest,env=env,check=True)
        for probe in ('1','2'):
            name='wide_shape_'+probe
            result=subprocess.run(['./wide',probe],cwd=dest,env=env,check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
            data=result.stdout.decode()
            assert data.count('PASS shape')==1 and 'beta 0.25000000' in data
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
                      'PASS byte-identical wide_shape_1.txt wide_shape_2.txt']
            (out/'dyadic').mkdir(exist_ok=True)
            (out/'dyadic'/'wide_shape.txt').write_text('\n'.join(entries)+'\n')
            print('PASS integer endpoints',sum(totals))
        if mode=='san':
            (out/'wide_shape_san.txt').write_text('PASS ASan and UBSan, two byte-identical position-curvature certificates\n')

if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('mode',nargs='?',default='binary',choices=['binary','mp','dyadic','san'])
    main(ap.parse_args().mode)

