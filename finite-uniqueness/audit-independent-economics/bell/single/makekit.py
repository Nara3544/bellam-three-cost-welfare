"""Build the reduced k>=8 verification kit. See KIT.md for the selection.
All work is confined to a temporary directory inside scratch until success.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse,os,subprocess,sys,zipfile,hashlib,re
root=Path(__file__).resolve().parents[1]
base='''compile.sh together.sh single.sh sweep.sh station_domain.cpp plateau.cpp order.cpp ratio.cpp
interval.hpp scalar.hpp gates.hpp station_base.hpp end.hpp cell.hpp uniform.hpp defect.hpp projected.hpp
moments.hpp symbolic.py contact.py'''.split()
optional='''identity.py sweep_sanity.sh single_sanity.sh sweep_replay.sh'''.split()
def sources():
    names=[root/k for k in base]
    for sub in ['sweep','single']:
        for ext in ['.cpp','.hpp','.py']:
            for k in sorted((root/sub).glob('*'+ext)):
                if k.name.split('.')[0] in ('fields','total','walk','replay','volume','makekit'):continue
                names.append(k)
    return names
def extra():
    files=[root/k for k in optional]
    for name in ['total','fields','walk','replay','volume']:
        files+=sorted((root/'sweep').glob(name+'.*'))
    return files
def write(path,contents,executable=False):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(contents)
    path.chmod(0o755 if executable else 0o644)
def trim(src):
    s=src.read_text()
    def before(data,t):
        assert data.count(t)==1,t
        return data[:data.index(t)]
    if src.name=='gates.hpp':
        assert s.count('#include "witness.hpp"')==1
        s=before(s,'inline Chamber start(').replace('#include "witness.hpp"\n','')
    if src.name=='station_base.hpp':s=before(s,'#define start')
    if src.name=='end.hpp':s=before(s,'struct J{')+'}\n'
    if src.name=='cell.hpp':s=before(s,'struct Cell{')
    if src.name=='uniform.hpp':
        s=before(s,'struct Box {')+s[s.index('struct Square {'):s.index('struct Piece {')]
    if src.name=='symbolic.py':s=before(s,'def check(label,')
    if src.name=='identity.py':s=before(s,'def run(r,a,K,')
    return s
def copy(dst,files):
    for x in files:
        assert x.is_file() and not x.is_symlink()
        write(dst/x.relative_to(root),trim(x),x.suffix=='.sh')
def execute(dst):
    env=dict(os.environ,LC_ALL='C',PYTHONDONTWRITEBYTECODE='1',PYTHON=sys.executable)
    env.pop('PYTHONPATH',None)
    assert not any((dst/f).exists() for f in ('logs','scratch','single/certificate.json','witness.hpp',
                           'domain.cpp','activation.cpp','finite.cpp','finite.hpp','traverse.hpp','cover.hpp'))
    print('PASS reduced sources only, no tables, prior examples, logs or binaries',flush=True)
    proc=subprocess.run(['./together.sh'],cwd=dst,text=True,stdout=subprocess.PIPE,check=True,env=env)
    print(proc.stdout.rstrip().splitlines()[-1],flush=True)
    names=sorted(p.name for p in (dst/'logs').glob('*.txt'))
    for name in names:assert (dst/'logs'/name).read_bytes()==(root/'logs'/name).read_bytes(),name
    assert (dst/'scratch/trial.json').read_bytes()==(root/'single/certificate.json').read_bytes()
    print('PASS reduced build, byte-identical trial and',len(names),'logs',*names,flush=True)
docs='''TRANSFER ACTIVATION COLLAPSE INACTIVE-BOX CONTACT PLATEAU BASE ORDER RATIO SCALAR STATIONARY
WIDTH FINITE TAIL VARIATION ARITHMETIC single/PROOF single/TRIAL single/ACTIVE sweep/PROOF sweep/SUFFIX
sweep/LOCATION sweep/PREFIX sweep/PHASE sweep/HESSIAN sweep/PATH sweep/REPLAY'''.split()
records='''machine single_trial single_interpolate single_active single_check contact plateau station_domain
order ratio sweep_symbolic sweep_jets sweep_small_location sweep_large_location sweep_small_curve
sweep_large_curve sweep_check together single_sanity sweep_volume sweep_replay sweep_total sweep_fields
sweep_walk sweep_sanity sweep_float single_float'''.split()
archive=root/'bellam-k8.zip'
def hashof(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()
def filesof(folder):
    return sorted(p for p in folder.rglob('*') if p.is_file())
def docs_and_checks(dst):
    copy(dst,extra())
    copy(dst,[root/'single/certificate.json'])
    write(dst/'sources.txt',''.join(str(p.relative_to(root))+'\n' for p in sources()))
    for name in records:
        x=Path('logs')/(name+'.txt')
        write(dst/x,(root/x).read_text())
    for k in docs:
        x=Path(k+'.md')
        text=(root/x).read_text()
        if k=='STATIONARY':
            text='# 停留点の最初の領域\n\n'+text[text.index('## 2　'):text.index('## 3　')]
        if k=='FINITE':text=text[:text.index('## 4　')]
        if k=='TAIL':text=text[:text.index('## 3　')]
        if k=='WIDTH':text=text[:text.index('## 3　')]
        if k=='ARITHMETIC':
            text=text[:text.index('## 4　')]+text[text.index('## 6　'):]
        if k=='TRANSFER':
            text=text[:text.index('**別の確認。**')]+text[text.index('## 7　'):text.index('## 8　')]
        if k=='single/PROOF':
            text=text[:text.index('astra29-bellam 直下で次を使う。')]+'同梱の [再現手順](../README.md) に従い ./together.sh を使う。\n\n'+text[text.index('[全判定]'):]
            text=text.replace('宣言だけで使われない古い比較関数は、ソースからの再現で定義を取り除いている。','')
        if k=='sweep/PROOF':
            text=text[:text.index('親ディレクトリで順に次を実行できる。')]+'この章だけの計算は ./sweep.sh で行える。[定理32](../single/PROOF.md) の手順にも含まれる。\n\n'+text[text.index('[main.cpp]'):]
            text=text[:text.index('./sweep_all.sh では')]+text[text.index('正値性の被覆については'):]
            text=text[:text.index('[検査の集計]')]+'[検査の集計](../logs/sweep_check.txt) と [一般分布を含む判定](../logs/together.txt) を参照。\n'
        write(dst/x,text.rstrip()+'\n')
    write(dst/'README.md',(root/'single/intro.txt').read_text())
    for p in dst.rglob('*.md'):
        def internal(m):
            link=(p.parent/m[2]).resolve()
            if link==dst/'SHA256SUMS' or (dst in link.parents and link.is_file()):return m[0]
            return m[1]
        text=re.sub(r'\[([^\[\]\n]+)\]\(([-./\w]+\.[\w-]+)\)',internal,p.read_text())
        write(p,text)
    sums=''.join(hashof(p)+'  '+str(p.relative_to(dst))+'\n' for p in filesof(dst))
    write(dst/'SHA256SUMS',sums)
def pack(dst,out):
    with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for p in filesof(dst):
            entry=zipfile.ZipInfo('bellam-k8/'+p.relative_to(dst).as_posix(),(2026,12,30,0,0,0))
            entry.create_system=3
            entry.external_attr=(p.stat().st_mode&0xffff)<<16
            z.writestr(entry,p.read_bytes(),compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
    with zipfile.ZipFile(out) as z:
        assert z.testzip() is None
        print('PASS deterministic ZIP',len(z.namelist()),'files',out.stat().st_size,'bytes',hashof(out),flush=True)
def verify_archive(src,where):
    files={str(p.relative_to(src)):p for p in filesof(src)}
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None and len(z.namelist())==len(files)
        assert set(z.namelist())=={'bellam-k8/'+k for k in files}
        for key,p in files.items():
            value=z.read('bellam-k8/'+key)
            assert p.read_bytes()==value,key
            path=where/key
            path.parent.mkdir(exist_ok=True,parents=True)
            path.write_bytes(value)
            path.chmod((z.getinfo('bellam-k8/'+key).external_attr>>16)&0o777)
    print('PASS extracted archive agrees with sources; SHA256SUMS regenerated',len(files),'files',flush=True)
    env=dict(os.environ,LC_ALL='C',PYTHONDONTWRITEBYTECODE='1',PYTHON=sys.executable)
    env.pop('PYTHONPATH',None)
    for cmd in [['./together.sh'],[sys.executable,'-B','sweep/total.py'],['./sweep_replay.sh'],
                ['./single_sanity.sh'],['./sweep_sanity.sh']]:
        data=subprocess.check_output(cmd,cwd=where,text=True,env=env)
        if cmd[0]==sys.executable:assert data==(where/'logs/sweep_total.txt').read_text()
        print('PASS from ZIP',cmd[-1],data.splitlines()[-1],flush=True)
    for k in records:
        f=Path('logs')/(k+'.txt')
        assert (where/f).read_bytes()==(src/f).read_bytes(),k
    print('PASS all archive tests and records')

def work():
    if not __debug__:raise RuntimeError('assertions required')
    parser=argparse.ArgumentParser()
    group=parser.add_mutually_exclusive_group()
    for opt in ('test','zip','verify'):group.add_argument('--'+opt,action='store_true')
    parser.add_argument('--list',action='store_true')
    args=parser.parse_args()
    w=root/'scratch';w.mkdir(exist_ok=True)
    files=sources()
    if args.list:
        print(*[p.relative_to(root) for p in files],sep='\n');return
    with TemporaryDirectory(dir=w,prefix='kit-') as temp:
        folder=Path(temp)/"src"
        copy(folder,files)
        if args.test:
            print('PASS reduced source count',len(files),flush=True)
            execute(folder)
        elif args.zip or args.verify:
            docs_and_checks(folder)
            if args.zip:
                out=Path(temp)/'pack.zip'
                pack(folder,out)
                os.replace(out,archive)
            else:verify_archive(folder,Path(temp)/'unpacked')
        else:raise SystemExit('use --test, --zip, --verify, or --list')
if __name__=='__main__':work()
