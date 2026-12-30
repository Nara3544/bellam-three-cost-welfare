"""Recheck logs and compare the two sets of outward decimal bounds.
This does not substitute for the mathematical proof or a fresh replay."""
import argparse,csv,re,shutil,subprocess,sys,tempfile
from pathlib import Path
from fractions import Fraction as F
from verify_values import parse
here=Path(__file__).resolve().parent
logs=here/'logs'
def suite(d):
    work=here/'scratch'
    work.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="audit-",dir=work) as path:
        folder=Path(path)
        (folder/'logs').symlink_to(d,target_is_directory=True)
        for name,expect in [('logs','check'),('bend','bend_check'),('stability','stability_check'),('values','values_check'),
                            ('station','station_check'),('global','global_check'),('small','small_check')]:
            p='verify_'+name+'.py'
            shutil.copy(here/p,folder)
            args=[sys.executable,'-B',p]
            if name=='values':args.append(str(d/'values.txt'))
            text=subprocess.check_output(args,cwd=folder,text=True)
            assert text==(d/(expect+'.txt')).read_text(),(name,text)
            print(d.name,text.splitlines()[-1])
        cont=(d/'continuum.txt').read_text().strip()
        test=re.fullmatch(r'PASS continuum exclusion K>=203/50 on \(G3\) nodes=(\d+) leaves=(\d+) depth=(\d+)',cont)
        assert test and int(test[1])+1==2*int(test[2]) and int(test[3])>0
        print(d.name,cont)
        msg=(d/'solver_box.txt').read_text().splitlines()[-1]
        assert msg.startswith("PASS solver box m>=2048 nondecreasing ")
        print(d.name,msg)
        assert (d/'poly_test.txt').read_text().splitlines()[-1].startswith("PASS polynomial")
    return parse(d/'values.txt')
def compare(A,B):
    assert list(A)==list(B)
    # Exact comparison, including simultaneous consistency of the two columns.
    same=0
    for k in A:
        l,h,r,s=map(F,A[k])
        a,b,c,d=map(F,B[k])
        assert max(l,a,r/(1+r),c/(1+c))<=min(h,b,s/(1+s),d/(1+d)),k
        same+=int(A[k]==B[k])
    print('PASS simultaneous rational intersection for both columns',len(A),'identical rows',same)
def extended(d):
    name=d.name
    for key,path,options in [('sweep_check','sweep/check',[]),('sweep_volume','sweep/volume',[]),
                             ('single_check','single/check',[]),('together','single/check',['--all']),
                             ('wide_check','wide/check',[]),('endpoint_check','endpoint/check',[]),
                             ('chain_check','chain/check',[])]:
        result=subprocess.check_output([sys.executable,'-B',here/(path+'.py'),d,*options],text=True)
        assert result==(d/(key+'.txt')).read_text(),key
        print(name,result.splitlines()[-1])
    for stem in ('subspace','terminal'):
        result=subprocess.check_output([sys.executable,'-B',here/stem/'check.py',d],text=True)
        assert len(result.splitlines())==3
        for line in result.splitlines():print(name,stem,line)
    data=(d/'packing_rim.txt').read_text().strip()
    test=re.fullmatch(r'PASS R < \(68/25\) delta/K nodes=(\d+) leaves=(\d+) depth=(\d+)',data)
    assert test and int(test[1])+1==2*int(test[2]) and int(test[3])>0
    lines=(d/'packing_replace.txt').read_text().splitlines()
    assert len(lines)==3 and lines[2]=='PASS both replacements 0 <= p <= 1/7'
    for j,row in enumerate(lines[:2],1):
        q=re.fullmatch(r'j=(\d+) nodes=(\d+) depth=(\d+) z=(\d+) live=(\d+) late=(\d+) tests=(\d+)',row)
        assert q and int(q[1])==j and int(q[2])%2==1 and int(q[3])>0
        assert int(q[4])>=int(q[5])>=int(q[6])>0 and int(q[7])>=int(q[5])
    print(name,lines[2])
    check=subprocess.check_output([sys.executable,'-B',here/'defects/check.py',d],text=True)
    assert check==(d/'defects_check.txt').read_text()
    print(name,check.splitlines()[-1])
    check=subprocess.check_output([sys.executable,'-B',here/'fine/check.py',d],text=True)
    assert check==(d/'fine_check.txt').read_text()
    print(name,check.strip())
    result=subprocess.check_output([sys.executable,'-B',here/'tilt/check.py',d],text=True)
    assert result==(d/'tilt_check.txt').read_text()
    print(name,result.splitlines()[-1])
    p=d/'curves.txt'
    lines=(d/'formal.txt').read_text().splitlines()
    assert lines[1]=='PASS four endpoint equations: strict interior fixed-point enclosure'
    orders=[int(s.split()[1]) for s in lines if s.startswith('order ')]
    assert orders==list(range(12))
    with p.open() as fp:
        const={}
        dims=tuple(map(int,next(fp).split()))
        assert dims in [(11,7,13,96,48,8,13),(11,7,14,128,54,8,13)]
        for key in ('r','Q','d','K','ell','C','mass','c','nu'):
            k,*a=next(fp).split()
            assert key==k and len(a)==24
            for j in range(12):
                lo,hi=map(F,a[2*j:2*j+2])
                assert lo<=hi
                const[k,j]=(lo,hi)
    for script,result in [('major','differences'),('rates','rates')]:
        args=[sys.executable,'-B',here/'differences'/(script+'.py'),p,here/'values.csv']
        output=subprocess.check_output(args,text=True)
        assert output==(d/(result+'.txt')).read_text()
        print(name,output.splitlines()[-1])
    args=[sys.executable,'-B',here/'verify_interlace.py',d/'interlace.txt']
    print(name,subprocess.check_output(args,text=True).strip())
    return const

def dyadic():
    total=0
    main=logs/'dyadic'
    summaries={'run':'check.txt','stability':'stability_check.txt','shape':'bend_check.txt',
               'global':'global_check.txt','small':'small_check.txt','station':'station_check.txt',
               'continuum':'continuum.txt','defects':'defects_check.txt','fine':'fine_check.txt','example':'example.txt',
               'sweep':'sweep_check.txt','single':'single_check.txt','tilt':'tilt_plateau.txt',
               'wide_shape':'wide_shape_1.txt','wide_pair':'wide_pair.txt','endpoint_prove':'endpoint_prove.txt',
               'packing_replace':'packing_replace.txt','chain_kernel':'chain_kernel.txt',
               'subspace':'subspace.txt','terminal':'terminal.txt'}
    for name in summaries:
        data=(main/(name+'.txt')).read_text().splitlines()
        counts=[list(map(int,x)) for line in data if (x:=re.findall(r'=(\d+)',line)) and line.startswith('DYAD ')]
        assert counts and all(len(x)==5 for x in counts)
        vals=list(map(sum,zip(*counts)))
        assert data[-2].split()==['PASS','checked','endpoints','add','mul','div','sqrt','log',*map(str,vals)]
        assert data[-1].startswith('PASS byte-identical ')
        files=data[-1].split()[2:]
        assert files and all((logs/f).is_file() for f in files)
        assert summaries[name] in files
        print('PASS integer checks',name,sum(vals),'original logs',len(files))
        total+=sum(vals)
    print('PASS stated integer checks',total)

def kit():
    import zipfile
    from single import makekit as k
    with tempfile.TemporaryDirectory(prefix='kit-audit-',dir=here/'scratch') as d:
        dst=Path(d)
        k.copy(dst,k.sources())
        k.docs_and_checks(dst)
        with zipfile.ZipFile(k.archive) as z:
            files={'bellam-k8/'+p.relative_to(dst).as_posix():p for p in k.filesof(dst)}
            assert z.testzip() is None and len(z.namelist())==len(files)
            assert set(files)==set(z.namelist())
            for name,p in files.items():
                assert z.read(name)==p.read_bytes(),name
                assert ((z.getinfo(name).external_attr>>16)&0o111)==(p.stat().st_mode&0o111)
        assert (logs/'kit_build.txt').read_text().split()==[
            'PASS','deterministic','ZIP',str(len(files)),'files',str(k.archive.stat().st_size),'bytes',k.hashof(k.archive)]
        check=(logs/'kit_verify.txt').read_text().splitlines()
        assert check[-1]=='PASS all archive tests and records'
        assert len(check)==7 and all(l.startswith('PASS from ZIP ') for l in check[1:-1])
        assert str(len(files))+' files' in check[0]
        trial=(logs/'kit.txt').read_text().splitlines()
        assert trial[0]=='PASS reduced source count '+str(len(k.sources()))
        assert trial[-1].startswith('PASS reduced build, byte-identical trial and 17 logs ')
        print('PASS archive vs sources, documents, checks and logs',len(files),k.hashof(k.archive))

def short_checks():
    kit()
    def rerun(script,label,*args):
        cmd=[sys.executable,'-B',here/(script+'.py'),*args]
        data=subprocess.check_output(cmd,cwd=here,text=True)
        saved=(logs/(label+'.txt')).read_text()
        if script=='descent_test':
            assert data.split('binary64 examples only')[0]==saved.split('binary64 examples only')[0]
            assert data.endswith('PASS examples from r=2, a=(0,...,0,.98)\n')
        else:
            assert data==saved,label
        print('PASS rechecked',label)
    with tempfile.TemporaryDirectory(prefix='short-',dir=here/'scratch') as folder:
        path=Path(folder)/'coordinates.csv'
        rerun('small/refine','small_refine',path)
        assert path.read_bytes()==(here/'small/coordinates.csv').read_bytes()
        rerun('small/compare','small_compare',path)
    rerun('finite-example/integer','example_integer')
    rerun('sweep/total','sweep_total')
    rerun('sweep/reduce','sweep_symbolic')
    with tempfile.TemporaryDirectory(prefix='trial-',dir=here/'scratch') as folder:
        dest=Path(folder)/'coeff.json'
        subprocess.check_call([sys.executable,'-B',here/'single/propose.py',dest])
        assert dest.read_bytes()==(here/'single/certificate.json').read_bytes()
        rerun('single/verify','single_trial',dest)
        rerun('single/interpolate','single_interpolate',dest)
    for key,fragment in [
        ('sweep_fields','360 cases 5400 enclosures'),('sweep_walk','cases=21 overlaps=13165'),
        ('sweep_sanity','PASS sweep sampler sanitizer'),('single_sanity','complete ASan and UBSan replay'),
        ('together_clean','without witness.hpp definitions, trial arrays or per-m programs')]:
        assert (logs/(key+'.txt')).read_text().splitlines()[-1].endswith(fragment),key
    replay=(logs/'sweep_replay.txt').read_text().splitlines()
    assert replay[::2]==(logs/'sweep_volume.txt').read_text().splitlines()
    for row,key in zip(replay[1::2],('small','large')):
        assert row.startswith('PASS direct '+key+' ') and 'margin=1' in row
        vals=dict(k.split('=') for k in row.split()[3:])
        curve=(logs/('sweep_'+key+'_curve.txt')).read_text().splitlines()[-2]
        expected=dict(k.split('=') for k in curve.split() if '=' in k)
        assert expected['leaves']==vals['leaves']
        for k in ('score','det'):
            # Separate evaluation order of the affine constraints may move an endpoint slightly.
            assert F(vals[k])>0 and abs(F(vals[k])/F(expected[k])-1)<F(1,10**8)
    print('PASS direct curvature replay summaries and clean build')
    assert (logs/'fine_identity.txt').read_text().strip()=='PASS numerical Taylor propagation vs closed forms, values and positions 10 modes 3 enclosures 210'
    rerun('residual/cap','residual_cap')
    rerun('residual/check','residual_check')
    rerun('defects/collect','defects_collect')
    assert (logs/'defects_identity.txt').read_text().splitlines()==[
       'PASS exact value and every Hessian polarization m=1,3,7 D 10 cases 49',
       'PASS rational matrices vs two interval implementations 16900 entries, including a=0',
       'PASS projected polynomial vs integral tape D 27 directions 23']
    rerun('descent_test','descent')
    rerun('transport_test','transport')
    rerun('ties_test','ties')
    rerun('local_test','local')
    rerun('verify_pair13','pair13_check')
    rerun('law/support_test','law_support')
    rerun('law/standalone','law_sweep')
    rerun('law/readback','law_caps_check')
    for script in ['direct','identity']:
        rerun('wide/'+script,'wide_'+script)
    assert (logs/'wide_shape_san.txt').read_text().strip()=='PASS ASan and UBSan, two byte-identical position-curvature certificates'
    assert (logs/'wide_pair_san.txt').read_text().strip()=='PASS ASan and UBSan, two byte-identical two-tail certificates'
    rerun('control/archive','control_zip','--replay')
    rerun('chain/test','chain_test')
    rerun('terminal/test','terminal_test')
    from subspace.poly import header
    assert (here/'subspace/coeff.inc').read_text()==header()
    for stem in ('subspace','terminal'):
        assert (logs/(stem+'_san.txt')).read_text().strip()==f'PASS ASan and UBSan, byte-identical {stem}.txt'
    print('PASS subspace coefficients, two sanitizer logs')
    assert (logs/'chain_kernel_san.txt').read_text().strip()=='PASS ASan and UBSan, two byte-identical chain certificates'
    rerun('packing/check','packing_tests')
    assert (logs/'packing_replace_san.txt').read_text().strip()=='PASS ASan and UBSan, two byte-identical packing certificates'
    rerun('endpoint/paths','endpoint_paths')
    assert (logs/'endpoint_prove_san.txt').read_text().strip()=='PASS ASan and UBSan, two byte-identical endpoint certificates'
    for script in ['check','joint','gain','convex','order','cross','extra','cutoff']:
        rerun('stieltjes/'+script,'stieltjes'+('' if script=='check' else '_'+script))
    rerun('tilt/contact','tilt_contact')
    rerun('tilt/motion','tilt_motion')
    assert (logs/'tilt_san.txt').read_text().strip()=='PASS ASan and UBSan, three byte-identical tilted certificates'
    rerun('uniform-law/profile','uniform_profile')
    rerun('uniform-law/blocks','uniform_blocks')
    rerun('quantization/tree','quant_tree')
    rerun('quantization/match','quant_match')
    rerun('quantization/dual','quant_dual')
    rerun('quantization/check','quant_check')
    rerun('quantization/check','mp/quant_check','--mp')
    data=(logs/'quant_saving.txt').read_text().splitlines()
    assert len(data)==29 and data[-1]=='PASS floating diagnostics only, not interval bounds'
    for m,row in zip([2**p-i for p in range(3,17) for i in (1,0)],data[:-1]):
        v=dict(s.split('=') for s in row.split())
        assert int(v['m'])==m and F(v['residual'])<F('1e-6') and F(v['grad-test'])<F('2e-6')
        if m>65000:assert F('.0325')<F(v['saving'])<F('.033')
    print('PASS diagnostic record, 28 trial Hessian systems')

def run(check_mp,extra,check_dyadic):
    if not __debug__:raise RuntimeError("requires assertions")
    A=suite(logs)
    with (here/'values.csv').open(newline='') as fp:
        rows=iter(csv.reader(fp))
        assert next(rows)==['k','m','gamma_lower','gamma_upper','K_lower','K_upper']
        for k,z in A.items():assert next(rows)==[str(k),str(k-1),*z]
        assert next(rows,None) is None
    print('PASS CSV matches decimal bounds',len(A))
    for label in ['projection','tangent']:
        assert all(t.startswith('PASS') for t in (logs/(label+'.txt')).read_text().splitlines())
        print((logs/(label+'.txt')).read_text().splitlines()[-1])
    if check_mp:compare(A,suite(logs/'mp'))
    if extra:
        code=[sys.executable,'-B',here/'symbolic.py']
        assert subprocess.check_output(code,text=True)==(logs/'symbolic.txt').read_text()
        print('PASS symbolic identities')
        short_checks()
        v=extended(logs)
        dirs=[logs,logs/'mp'] if check_mp else [logs]
        print(subprocess.check_output([sys.executable,'-B',here/'finite-example/verify.py',*dirs],text=True),end='')
        rates=subprocess.check_output([sys.executable,'-B',here/'contraction/verify.py',*dirs],text=True)
        print(rates,end='')
        law=subprocess.check_output([sys.executable,'-B',here/'law/check.py',*dirs],text=True)
        for d,line in zip(dirs,law.splitlines()):assert line==(d/'law_check.txt').read_text().strip()
        print(law,end='')
        if check_mp:
            w=extended(logs/'mp')
            for key,(a,b) in v.items():
                c,d=w[key]
                assert max(a,c)<=min(b,d),key
            print('PASS rational intersection of both scalar expansions',len(v),'coefficients, including zero padding')
    if check_dyadic:dyadic()
if __name__=='__main__':
    cmd=argparse.ArgumentParser()
    cmd.add_argument('--mp',action='store_true')
    cmd.add_argument('--extended',action='store_true')
    cmd.add_argument('--dyadic',action='store_true')
    arg=cmd.parse_args()
    run(arg.mp,arg.extended,arg.dyadic)
