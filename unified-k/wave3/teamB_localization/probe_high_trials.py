"""Diagnostic replay of old failures only. Never certifies a whole band."""
from pathlib import Path
import subprocess
import tempfile
import sys
from high_trials import strengthen

POINTS = {
    91: [(29,18593836783,501722679,454318382),
         (30,20386441263,420041479,435421188),
         (32,22096476135,402903394,349707674),
         (36,22505902990,385840624,354198029)],
    98: [(30,19751870257,468162147,408203455),(32,20663622143,473004195,342908165),(32,20969373267,430612371,388389314)],
}

def generated(first):
    path=Path(__file__).with_name(f'verify_{first}.py')
    env={'__file__': str(path)}
    exec(path.read_text().split('exec(src,')[0],env)
    src=env['src']
    for name,variable in [('cap4050','check'),('tangent_price','startup')]:
        key=f"exec(patch('verify_{name}.py',common"
        assert src.count(key)==1
        src=src.replace(key,variable+'='+key[4:])
    exec(src,env)
    script=env['startup'][0]
    exec(script[:script.index('from verify_chord')],env)
    block=script[script.index('floors.update'):script.index('with tempfile.')]
    exec(block.replace('py=bool(sys.argv[1:])','py=False'),env)
    return strengthen(env['s'])

def run(first,points):
    src=generated(first)
    tests=[f'(u.Shi=={b}&&p<={p}LL&&P>={p}LL&&k<={k}&&K>={k}&&r==0&&l<={l}&&L>={l})'
           for b,p,k,l in points]
    anchor='auto &[p,P,k,K,r,R,l,L]=b;'
    assert src.count(anchor)==1
    src=src.replace(anchor,anchor+'if(!('+'||'.join(tests)+'))return true;')
    src=src.replace('PASS: all nine startup bands','diagnostic only')
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'probe.cpp'
        path.write_text(src)
        exe=path.with_suffix('')
        subprocess.run(['clang++','-O3','-std=c++17',str(path),'-o',str(exe)],check=True)
        out=subprocess.check_output([str(exe)],text=True)
        for b in sorted({p[0] for p in points}):
            line,=[r for r in out.splitlines() if f',{b}] PASS' in r]
            assert int(line.split()[-1])>0
            print('TARGETS ONLY',first,line)

if __name__=='__main__':
    # Drivers mutate tangent_cut during generation. Isolate each one.
    if len(sys.argv)==1:
        for first in POINTS:
            subprocess.run([sys.executable,'-B',__file__,str(first)],check=True)
    else:
        first=int(sys.argv.pop())
        run(first,POINTS[first])
