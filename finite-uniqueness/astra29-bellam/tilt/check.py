"""Cross-check all records of the seller perturbation against the original band bounds."""
from pathlib import Path
import re, sys
from fractions import Fraction as R
here=Path(__file__).resolve().parents[1]

def read(d,name):
    return (d/(name+'.txt')).read_text().splitlines()

def intervals(line):
    return [(R(a),R(b)) for a,b in re.findall(r'\[([^,\]]+),([^\]]+)\]',line)]

def main(d):
    trial=read(d,'tilt_trial')
    assert trial[-1]=='PASS tilted activation caps k>=8 bands=14 eps=1/50000'
    original=read(d,'active')
    bands=[row for row in original if row.startswith('BAND k=')]
    assert len(trial)==15 and len(bands)==14
    worst=-1
    for old,new in zip(bands,trial):
        assert old.split(' T=')[0]==new.split(' T=')[0]
        [(lo,hi)]=intervals(new)
        assert lo<=hi<0
        worst=max(worst,hi)
    def table(path):
        code=path.read_text()
        part=code.split('const int bands[][2]=')[1].split(';')[0]
        return [tuple(map(int,item)) for item in re.findall(r'\{(\d+),(\d+)\}',part)]
    t=table(here/'tilt/trial.cpp')
    assert t==table(here/'activation.cpp') and len(t)==14
    k=8
    for (end,cap),row in zip(t,bands):
        assert row.startswith('BAND k=%d..%d trial_m=%d '%(k,end+2 if end else 0,k-1))
        assert cap<=(4550 if k<10 else 4440 if k<13 else 4360)
        if k<13:assert end+2<=(9 if k<10 else 12)
        k=end+3 if end else 0
    assert k==0
    assert worst<R('-1.9e-5')
    print('PASS same 14 activation bands, stronger witnesses and 3 plateau caps')
    results=read(d,'tilt_plateau')
    assert len(results)==3
    total=0
    for row,first in zip(results,['8..9','10..12','13+']):
        text=row.split()
        assert text[:3]==['PASS','tilted','k='+first]
        data=dict(zip(text[3::2],map(int,text[4::2])))
        assert data['outer']+1==2*data['leaves'] and data['depth']>0
        assert data['initial_survivors']>0 and data['prefix']>data['early']>0
        total+=data['outer']
    print('PASS 3 tilted plateau covers, outer nodes',total)
    [row]=read(d,'tilt_continuum')
    assert row.startswith('PASS tilted continuum Kc<=4.0381 ')
    data={a:int(b) for a,b in re.findall(r'(nodes|leaves|kept|Taylor)=(\d+)',row)}
    assert 2*data['leaves']==data['nodes']+1 and 0<data['kept']<data['leaves'] and data['Taylor']>0
    [(a,b),(c,e),(p,q),(u,v)]=intervals(row)
    assert 0<a<b and 0<c<e and R('3.2')<p<=q<R('3.98') and R('.05')<u<=v<R('.9')
    limits=read(d,'limit')[1]
    lo,hi=intervals(limits)[2]
    assert R('4.037878')<lo<=hi<R('4.037879')
    slack=R(1,50000)
    assert (1+hi)*(1+slack)/(1-slack)-1<R('4.0381')
    print('PASS tilted global sublevel and continuous initial score')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    main(Path(sys.argv[1]) if len(sys.argv)>1 else here/'logs')

