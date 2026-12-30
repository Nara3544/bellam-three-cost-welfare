"""Optional rerun with a second compiler and directed MPFR special functions.

The analytical bounds, predicates and matrix calculations are shared. No file is
changed in the main proof directory other than logs/mp and temporary scratch.
"""
import os
import pathlib
import subprocess
import sys
import shlex
import shutil
import tempfile

P=pathlib.Path
root=P(__file__).resolve().parent
work=root/'scratch'
log=root/'logs'/'mp'

def rewrite(dst):
    for pattern in ('*.hpp','*.cpp','*.py'):
        for p in root.glob(pattern):shutil.copy(p,dst)
    code=(dst/'interval.hpp').read_text()
    a=code.index("inline double up(")
    b=code.index("inline double dn(")
    code=code[:a]+'''inline double up(double x){
 double y=std::nextafter(x,std::numeric_limits<double>::infinity());
 if(!std::isfinite(x)||!std::isfinite(y))fail("nonfinite nextafter");
 return y;
}
'''+code[b:]
    a=code.index("inline I expPoint(")
    b=code.index("inline double lower(")
    code=code[:a]+'#include "mp_special.hpp"\n'+code[b:]
    (dst/'interval.hpp').write_text(code)
    code=(dst/'gates.hpp').read_text()
    a=code.index('inline I eis(')
    b=code.index('inline I hc(I q,I Q)')
    code=code[:a]+'''inline I hcpoint(double q,double Q){
 if(q>=Q)return 0;
 I x(q),y(Q);
 return expI(x)*(1+y)*(pointMP<2>(Q)-pointMP<2>(q))-1+expI(x-y);
}
'''+code[b:]
    (dst/'gates.hpp').write_text(code)

def run(folder,mode=""):
    assert mode in ("","--shape","--stability","--values","--interlace","--station","--global","--small","--continuum","--law","--defects-finite","--defects-uniform","--spectrum","--fine","--example","--sweep","--single")
    dst=P(folder)
    rewrite(dst)
    comp=os.environ.get('MP_CXX','g++-16')
    paths=[]
    for opt in ('mpfr','gmp'):
        d=P('/opt/homebrew/opt')/opt
        if d.is_dir():paths+=['-I'+str(d/'include'),'-L'+str(d/'lib')]
    args=shlex.split(os.environ['MP_FLAGS']) if 'MP_FLAGS' in os.environ else paths
    flags=['-std=c++20','-O3','-ffp-contract=off','-fno-fast-math','-I.']
    env=dict(os.environ,TMPDIR=folder,PYTHONDONTWRITEBYTECODE='1',LC_ALL='C')
    def execute(cmd,path=None):
        with (dst/path).open('w') if path else open(os.devnull,'w') as fh:
            subprocess.run(cmd,cwd=dst,env=env,stdout=fh,check=True)
        if path:
            shutil.copyfile(dst/path,log/path)
            print((dst/path).read_text().splitlines()[-1],flush=True)
    def build(name):
        execute([comp,*flags,*args,name+'.cpp','-o',name,'-lmpfr','-lgmp'])
    (dst/'about.cpp').write_text('#include <mpfr.h>\n#include <cstdio>\nint main(){printf("compiler %s MPFR %s GMP %s\\n",__VERSION__,mpfr_get_version(),gmp_version);}\n')
    build('about')
    execute(['./about'],'machine.txt')
    if mode=='--defects-uniform':
        shutil.copytree(root/'defects',dst/'defects')
        with (dst/'collected.inc').open('w') as fh:
            subprocess.run([sys.executable,'-B','defects/collect.py','--header'],cwd=dst,env=env,stdout=fh,check=True)
        execute([comp,*flags,*args,'defects/uniform.cpp','-o','duniform','-lmpfr','-lgmp'])
        execute(['./duniform'],'defects_uniform.txt')
        return
    if mode=='--defects-finite':
        shutil.copytree(root/'defects',dst/'defects')
        execute([comp,*flags,*args,'defects/finite.cpp','-o','dfinite','-lmpfr','-lgmp'])
        execute(['./dfinite'],'defects_finite.txt')
        return
    if mode=='--single':
        shutil.copytree(root/'single',dst/'single')
        execute([sys.executable,'-B','single/propose.py','trial.json'])
        execute([sys.executable,'-B','single/verify.py','trial.json'],'single_trial.txt')
        execute([sys.executable,'-B','single/interpolate.py','trial.json'],'single_interpolate.txt')
        execute([comp,*flags,*args,'single/active.cpp','-o','active','-lmpfr','-lgmp'])
        execute(['./active'],'single_active.txt')
        execute([sys.executable,'-B','single/check.py','.'],'single_check.txt')
        return
    if mode=='--sweep':
        shutil.copytree(root/'sweep',dst/'sweep')
        p=dst/'sweep'/'second.hpp'
        s=p.read_text()
        before='logI(y/x)+sei(2*y)-sei(2*x)'
        assert s.count(before)==1
        # Twice an exact binary64 input, here in (0,2.1).
        p.write_text(s.replace(before,'pointMP<2>(2*a)-pointMP<2>(2*q)'))
        execute([sys.executable,'-B','sweep/reduce.py','sweep_form.inc'],'sweep_symbolic.txt')
        for key in ('check','main'):
            execute([comp,*flags,*args,'sweep/'+key+'.cpp','-o',key,'-lmpfr','-lgmp'])
        execute(['./check'],'sweep_jets.txt')
        for part in ('small_location','large_location','small_curve','large_curve'):
            execute(['./main',part],'sweep_'+part+'.txt')
        execute([sys.executable,'-B','sweep/check.py','.'],'sweep_check.txt')
        return
    if mode=='--example':
        shutil.copytree(root/'finite-example',dst/'finite-example')
        execute([comp,*flags,*args,'finite-example/check.cpp','-o','example','-lmpfr','-lgmp'])
        name='example.txt'
        with (dst/'finite-example/cases.txt').open() as fp, (dst/name).open('w') as out:
            subprocess.run(['./example'],cwd=dst,env=env,stdin=fp,stdout=out,check=True)
        shutil.copyfile(dst/name,log/name)
        print((dst/name).read_text().splitlines()[-1],flush=True)
        return
    if mode=='--fine':
        shutil.copytree(root/'fine',dst/'fine')
        for part in ('front','witness','interior'):
            name='fine_'+part
            execute([comp,*flags,*args,'fine/'+part+'.cpp','-o',name,'-lmpfr','-lgmp'])
            execute(['./'+name],name+'.txt')
        execute([sys.executable,'-B','fine/check.py','.'],'fine_check.txt')
        return
    if mode=='--spectrum':
        (dst/'contraction').mkdir()
        shutil.copy(root/'contraction/spectrum.cpp',dst/'contraction')
        execute([comp,*flags,*args,'contraction/spectrum.cpp','-o','spectrum','-lmpfr','-lgmp'])
        execute(['./spectrum'],'contraction_spectrum.txt')
        return
    if mode=='--law':
        for name in ('law','small'):(dst/name).mkdir()
        shutil.copy(root/'law/finite.cpp',dst/'law')
        shutil.copy(root/'small/coordinates.csv',dst/'small')
        execute([comp,*flags,*args,'law/finite.cpp','-o','law_finite','-lmpfr','-lgmp'])
        execute(['./law_finite','2500'],'law_finite.txt')
        return
    if mode=='--continuum':
        build('continuum')
        execute(['./continuum'],'continuum.txt')
        return
    if mode=='--small':
        for name in ('small','global'):shutil.copytree(root/name,dst/name)
        execute([sys.executable,'-B','small/contact.py'],'small_contact.txt')
        for part in ('active','plateau'):
            name='small_'+part
            execute([comp,*flags,*args,'small/'+part+'.cpp','-o',name,'-lmpfr','-lgmp'])
            execute(['./'+name],name+'.txt')
        execute([sys.executable,'-B','verify_small.py','.'],'small_check.txt')
        return
    if mode in ('--station','--global'):
        key=mode[2:]
        if key=='global':shutil.copytree(root/'global',dst/'global')
        parts=['domain','uniform','finite'] if key=='station' else ['domain','order','ratio','close']
        for part in parts:
            name=key+'_'+part
            src=name if key=='station' else key+'/'+part
            execute([comp,*flags,*args,src+'.cpp','-o',name,'-lmpfr','-lgmp'])
            cmd=['./'+name]+(['7','191'] if name=='station_finite' else [])
            execute(cmd,name+'.txt')
        execute([sys.executable,'-B','verify_'+key+'.py','.'],key+'_check.txt')
        return
    if mode=="--interlace":
        build("interlace")
        execute(["./interlace","7","2499"],"interlace.txt")
        return
    if mode=="--values":
        for name in ['solver_box','poly_test','values']:
            build(name)
            print('running',name,flush=True)
            cmd=[sys.executable,'-B','poly_test.py','./poly_test'] if name=='poly_test' else ['./'+name]
            if name=='values':cmd += ['7','4000']
            execute(cmd,name+'.txt')
        execute([sys.executable,'-B','verify_values.py','values.txt'],'values_check.txt')
        return
    if mode=="--stability":
        for name in ['limit','stability']:
            build(name)
            print('running',name,flush=True)
            execute(['./'+name],name+'.txt')
        (dst/'logs').symlink_to(log,target_is_directory=True)
        execute([sys.executable,'-B','verify_stability.py'],'stability_check.txt')
        return
    if mode=="--shape":
        for name in ['bend_test','flow_test','bend_uniform','bend_finite']:
            build(name)
            print('running',name,flush=True)
            cmd=[sys.executable,'-B',name+'.py','./'+name] if name.endswith('_test') else ['./'+name]
            execute(cmd,name+'.txt')
        (dst/'logs').symlink_to(log,target_is_directory=True)
        execute([sys.executable,'-B','verify_bend.py'],'bend_check.txt')
        return
    for name in ['crosscheck','domain','activation','order','ratio','plateau','uniform','finite']:
        build(name)
        if name=='crosscheck':
            execute([sys.executable,'-B','check.py','./crosscheck'],'crosscheck.txt')
            continue
        cmd=['./'+name]
        if name=='finite':cmd+=['7','191']
        print('running',name,flush=True)
        execute(cmd,('active' if name=='activation' else name)+'.txt')
    for name in ['active_test','identity','contact','plateau_test']:
        execute([sys.executable,'-B',name+'.py'],name+'.txt')
    # The same coverage checker is run on the files in logs/mp only.
    (dst/'logs').symlink_to(log,target_is_directory=True)
    execute([sys.executable,'-B','verify_logs.py'],'check.txt')

if __name__=='__main__':
    if sys.argv[1:] not in ([], ['--shape'], ['--stability'], ['--values'], ['--interlace'], ['--station'], ['--global'], ['--small'], ['--continuum'], ['--law'], ['--defects-finite'], ['--defects-uniform'], ['--spectrum'], ['--fine'], ['--example'], ['--sweep'], ['--single']):raise ValueError('optional argument --shape, --stability, --values, --interlace, --station, --global, --small, --continuum, --law, --defects-finite, --defects-uniform or --spectrum, --fine or --example or --sweep or --single')
    work.mkdir(exist_ok=True)
    log.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=work,prefix='mpfr-') as folder:
        run(folder,sys.argv[1] if len(sys.argv)>1 else "")
