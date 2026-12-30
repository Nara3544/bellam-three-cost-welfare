"""Rebuild the finite-support uniqueness certificates with sources only.

The new build does not copy any numerical data or logs.  The comparison with
the existing logs is done only after the programs have returned successfully.
Use --compare for byte-level checks in the original environment.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse,os,shutil,subprocess,sys
root=Path(__file__).resolve().parent
jobs=['run','station','global','small']
def rebuild(compare,main_only,alternate,sweep=False,together=False):
    work=root/'scratch'
    work.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=work,prefix='fresh-') as where:
        dst=Path(where)
        for sub in (['','sweep','single'] if together else ['','sweep'] if sweep else ['','defects'] if alternate else ['','global','small']):
            for ext in ['*.cpp','*.hpp','*.py','*.sh']:
                for p in (root/sub).glob(ext):
                    if p.is_symlink():raise ValueError(p)
                    (dst/sub).mkdir(exist_ok=True)
                    if together and p.name=='witness.hpp':
                        # This signature is referenced by an unused inline start routine.
                        # No trial points, evaluation code, or definition are linked.
                        (dst/p.name).write_text('#pragma once\n#include "interval.hpp"\nI capK(int);\n')
                    elif together and not sub and p.suffix=='.cpp' and p.stem not in ('station_domain','plateau','order','ratio'):
                        continue
                    else:shutil.copy2(p,dst/sub)
        assert not any((dst/t).exists() for t in ('logs','scratch','values.csv','small/coordinates.csv','pair13'))
        print('PASS source-only build, no logs, no tables, no prebuilt programs',flush=True)
        env=dict(os.environ,LC_ALL='C',PYTHONDONTWRITEBYTECODE='1',PYTHON=sys.executable)
        env.pop('PYTHONPATH',None)
        for job in (['together'] if together else ['sweep_all'] if sweep else ['defects'] if alternate else jobs[:1] if main_only else jobs):
            print('running',job+'.sh',flush=True)
            log=subprocess.run(['./'+job+'.sh'],cwd=dst,env=env,check=True,text=True,stdout=subprocess.PIPE).stdout
            print(log.rstrip().splitlines()[-1],flush=True)
        files=sorted(p.name for p in (dst/'logs').glob('*.txt') if p.name!='machine.txt')
        if compare:
            for p in files:
                assert (dst/'logs'/p).read_bytes()==(root/'logs'/p).read_bytes(),p
            print('PASS byte-identical',len(files),'files',*files)
        if together:
            print('PASS common proof k>=8 without witness.hpp definitions, trial arrays or per-m programs')
            return
        if sweep:
            print('PASS clean rebuild of sweep and economics k>=8')
            return
        if alternate:
            print('PASS clean rebuild of alternate curvature certificate k>=8')
            return
        print('PASS clean rebuild k>=8' if main_only else 'PASS clean rebuild k>=2, all economic and stationary uniqueness certificates')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    parser=argparse.ArgumentParser()
    parser.add_argument('--compare',action='store_true')
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--main-only',action='store_true')
    group.add_argument('--alternate',action='store_true')
    group.add_argument('--sweep',action='store_true')
    group.add_argument('--together',action='store_true')
    args=parser.parse_args();rebuild(args.compare,args.main_only,args.alternate,args.sweep,args.together)
