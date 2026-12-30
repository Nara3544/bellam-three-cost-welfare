"""Use the independent special-function and successor implementation for the 18 finite checks."""
import os,sys,subprocess,tempfile,shlex,shutil
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mpverify import rewrite

def main():
    with tempfile.TemporaryDirectory(prefix='quant-replay-',dir=root/'scratch') as td:
        dest=Path(td)
        env=dict(os.environ,LC_ALL='C',TMPDIR=td)
        rewrite(dest)
        for d,f in [('law','finite.cpp'),('quantization','finitelog.cpp')]:
            (dest/d).mkdir()
            shutil.copyfile(root/d/f,dest/d/f)
        paths=[]
        for opt in ('mpfr','gmp'):
            p=Path('/opt/homebrew/opt')/opt
            if p.is_dir():paths.extend(['-I'+str(p/'include'),'-L'+str(p/'lib')])
        args=shlex.split(os.environ['MP_FLAGS']) if 'MP_FLAGS' in os.environ else paths
        cxx=os.environ.get('MP_CXX','g++-16')
        subprocess.run([cxx,'-std=c++20','-ffp-contract=off','-fno-fast-math','-O3','-I.',*args,
                        'quantization/finitelog.cpp','-o','test','-lmpfr','-lgmp'],cwd=dest,env=env,check=True)
        subprocess.run(['./test'],cwd=dest,env=env,check=True)
if __name__=='__main__':main()
