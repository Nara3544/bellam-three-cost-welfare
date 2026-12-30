"""Recheck IEEE endpoints using exact integer products and sums in an isolated copy.
The certificate programs keep their own analytic enclosures for special functions."""
from pathlib import Path
import tempfile,os,shutil,subprocess,sys,re
base=Path(__file__).resolve().parent
dstlogs=base/'logs'/'dyadic'

def edit(folder):
    for p in base.iterdir():
        if p.suffix in ('.hpp','.py','.sh','.cpp'):shutil.copy(p,folder)
    def sub(code,old,new):
        assert code.count(old)==1,old
        return code.replace(old,new)
    p=folder/'interval.hpp'
    s=sub(p.read_text(),'struct I{','#include "dyadic.hpp"\nstruct I{')
    s=sub(s,'up(h-l)','dy::upperAdd(h,-l)')
    s=s[:s.index('inline I operator+(I a,I b)')]+(base/'dykernel.inc').read_text()+s[s.index('inline I cube(I a)'):]
    s=sub(s,'a.l<=0?0.:dn(std::sqrt(a.l)),up(std::sqrt(a.h))','dy::lowerSqrt(a.l),dy::upperSqrt(a.h)')
    s=sub(s,'f*=2;--k;}','f*=2;--k;}dy::rangeReduce(x,f,k);')
    p.write_text(s)
    p=folder/'gates.hpp'
    p.write_text(sub(p.read_text(),'dn(1-tau.h)','dy::lowerAdd(1,-tau.h)'))
    p=folder/'mesh.hpp'
    s=p.read_text()
    for a,b in [('dn(A.l/den.h)','dy::lowerDiv(A.l,den.h)'),('up(A.h/den.l)','dy::upperDiv(A.h,den.l)'),
                ('dn(1./d.h)','dy::lowerDiv(1,d.h)'),('up(1./d.l)','dy::upperDiv(1,d.l)')]:
        s=sub(s,a,b)
    p.write_text(s)

def run(folder,key):
    env=dict(os.environ,LC_ALL='C',TMPDIR=str(folder),PYTHONDONTWRITEBYTECODE='1')
    edit(folder)
    if key in ('global','small'):shutil.copytree(base/'global',folder/'global')
    if key in ('sweep','single'):shutil.copytree(base/key,folder/key)
    if key=='example':shutil.copytree(base/'finite-example',folder/'finite-example')
    if key=='fine':
        shutil.copytree(base/'fine',folder/'fine')
        p=folder/'fine/linear.hpp'
        p.write_text(p.read_text().replace('up(up(s[0].mag()+s[1].mag())+s[2].mag())',
            'dy::upperAdd(dy::upperAdd(s[0].mag(),s[1].mag()),s[2].mag())'))
    if key=='defects':shutil.copytree(base/'defects',folder/'defects')
    if key=='small':shutil.copytree(base/'small',folder/'small')
    proc=subprocess.run(['./'+key+'.sh'],cwd=folder,env=env,stderr=subprocess.PIPE,text=True)
    if proc.returncode:print(proc.stderr,file=sys.stderr)
    proc.check_returncode()
    counts=[list(map(int,x)) for x in re.findall(r'DYAD add=(\d+) mul=(\d+) div=(\d+) sqrt=(\d+) log=(\d+)',proc.stderr)]
    assert len(counts)>0
    full=list(map(sum,zip(*counts)))
    names=[]
    for p in sorted((folder/'logs').glob("*.txt")):
        if p.name=='machine.txt':continue
        assert (base/'logs'/p.name).read_bytes()==p.read_bytes(),p.name
        names.append(p.name)
    assert names
    dstlogs.mkdir(parents=True,exist_ok=True)
    with (dstlogs/(key+'.txt')).open('w') as f:
        print(proc.stderr,file=f,end='')
        print("PASS checked endpoints add mul div sqrt log",*full,file=f)
        print("PASS byte-identical",*names,file=f)
    print("PASS",key,"verified integer endpoints",sum(full),"identical logs",len(names))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    keys=sys.argv[1:] or ['run']
    work=base/'scratch'
    work.mkdir(exist_ok=True)
    for key in keys:
        if key not in ('run','shape','stability','station','global','small','continuum','defects','fine','example','sweep','single'):raise ValueError(key)
        with tempfile.TemporaryDirectory(dir=work,prefix='dyadic-') as folder:
            run(Path(folder),key)
