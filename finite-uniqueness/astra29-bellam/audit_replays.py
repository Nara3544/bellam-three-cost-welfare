"""Optional metadata and coverage checks on the two historical replays.
These are NOT used by the new proofs. Run replay.py to re-evaluate boxes."""
from fractions import Fraction as F
import json,hashlib
from pathlib import Path
from replay import BASE,LAB,SOURCES,ACTIVE,DROP,PY,CPP
def structural():
    lines=iter((BASE/'logs/structure.txt').read_text().splitlines())
    names=[SOURCES/('verify_'+v+'.py') for v in PY]
    names.extend(SOURCES/('verify_'+v+'.cpp') for v in CPP)
    names.append(DROP)
    for p,n in zip(names,[1,1,1,1,5,2,3,1,1,1,30]):
        assert next(lines).split()==[hashlib.sha256(p.read_bytes()).hexdigest(),str(p.relative_to(LAB))]
        total=0
        for i in range(n):
            row=next(lines).split()
            assert row[0]=='PASS' and int(row[-1])>0
            if p==DROP:
                assert row[1]==str(i)
                total+=int(row[2])
    assert next(lines)==f'PASS first drop {total} nodes, 30 slices'
    assert next(lines,None) is None
    print('PASS replay file hashes',len(names),'first drop slices',n,'nodes',total)
def active():
    data=json.loads((BASE/'logs/activation.json').read_text())
    digest=hashlib.sha256()
    for name in ('arith.h','lowgain.h','cover.cpp'):
        digest.update(name.encode()+bytes(1)+(ACTIVE/name).read_bytes()+bytes(1))
    assert digest.hexdigest()==data['source_sha256']
    assert data['flags']==['-O3','-std=c++17','-march=native','-ffp-contract=off','-fno-fast-math']
    parts=data['parts']
    parsed={}
    for row in (BASE/'logs/activation.txt').read_text().splitlines():
        key=row.split()[0]
        if key in parts:
            k,code,text=row.split(None,2)
            assert code=='0' and k not in parsed
            parsed[k]=json.loads(text)
    assert parsed==parts
    bands={}
    for key,z in parts.items():
        a,b,c,d=map(F,key.split('_'))
        assert [a,b,c,d]==[F(str(x)) for x in z['t']+z['K']]
        assert a<b and c<d and z['status']=='PASS' and z['closest']<0
        assert z['splits']+1==sum(z[k] for k in ['test1','test2','cap','weight'])
        bands.setdefault((c,d),[]).append((a,b))
    k=F('3.95')
    assert set(bands)=={(F(0),k),(k,F('4.54362'))}
    for band in bands.values():
        intervals=sorted(band)
        assert intervals[0][0]==F('.226') and intervals[-1][1]==F('2.72')
        assert all(q[1]==r[0] for q,r in zip(intervals,intervals[1:]))
    assert len(parts)==72
    print('PASS historical activation',digest.hexdigest())
    print('PASS matching output and closed tiling',len(parts),'rectangles',
          'splits',sum(z['splits'] for z in parts.values()),
          'evals',sum(z['evals'] for z in parts.values()),
          'closest',max(z['closest'] for z in parts.values()))
if __name__=='__main__':
    if not __debug__:raise RuntimeError("requires assertions")
    structural()
    active()
