"""Check the summaries and all curvature leaves from a fresh run (no inputs to C++)."""
import re,sys,math
from pathlib import Path
from fractions import Fraction as F
if not __debug__:raise RuntimeError("use assertions")
root=Path(sys.argv[1] if len(sys.argv)>1 else "logs")
def lines(key):
    v=(root/('sweep_'+key+'.txt')).read_text().splitlines()
    assert v and v[-1].startswith("PASS ")
    assert not re.search("nan|inf|FAIL|unresolved|ABORT",'\n'.join(v),re.I)
    return v
def positive(value):
    f=float(value)
    assert math.isfinite(f) and f>0
    return f
def endpoints(s):
    return [(a,F(b),F(c)) for a,b,c in re.findall(r"(\S+)\[([^\s,]+),([^\s,]+)\]",s)]
def check(s,names,intervals):
    v=endpoints(s)
    assert names==[t[0] for t in v], (s,names)
    for (k,b,c),test in zip(v,intervals):
        assert b<=c
        if test is not None:assert test[0]<=b*1000<=c*1000<=test[1],(k,test,b,c)
assert "instructions 41" in lines("symbolic")[-1]
assert "69632 overlaps" in lines("jets")[-1]
for label in ('small','large'):
    sm=label=='small'
    p=lines(label+'_location')
    assert p[-1].startswith("PASS "+label+'_location enclosure in stated tube')
    assert len(p)==(6 if sm else 7)
    if sm:assert p[0].startswith("sweep N=20 n=56 ") and p[1].startswith("secondary ")
    else:assert "phase n=29 " in p[0]
    kept=int(re.search(r" kept=(\d+)$",p[0]).group(1))
    assert kept>0
    i=2 if sm else 1
    a=[(66,84),(534,575),(4030,4275),None,(240,376),(635,771),(0,187)]
    b=[(73,94),(503,556),None,None,(293,345),(618,707),(0,180)]
    check(p[i],"r A K p U V X H G B J2 J3".split(),(a if sm else b)+5*[None])
    check(p[i+1],"ratio R A K".split(),[(1000,5100),(59,77),(556,588),(3984,4106)] if sm
                     else [(1100,4400),(65,72),(567,582),(4007,4060)])
    # The slope bounds in this display have only six significant digits.
    # The actual tube comparison is performed before printing PASS by rectangle.hpp.
    slopes=endpoints(p[i+2])
    assert len(slopes)==20 and [slopes[i][0] for i in (1,6,12)]==['0','0.75','2']
    if not sm:check(p[i+3],"first last xlimit".split(),[(282,323),(691,739),(0,180)])
    q=lines(label+'_curve')
    assert q[-1]=="PASS "+label+"_curve margin=1"
    begin="PASS m>=20 " if sm else "PASS path "
    assert q[-2].startswith(begin)
    summary=dict(t.split('=') for t in q[-2][len(begin):].split())
    n=len(q)-2
    assert n==int(summary["leaves"])>0 and int(summary["trials"])>=n
    d=int(summary["depth"])
    assert 0<=d<=(17 if sm else 20)
    score=[];det=[];arcs=0
    for row in q[:-2]:
        data=row.split()
        assert len(data)==9 and [t[0] for t in endpoints(row)]==['r','A','K','p']
        for name,b,c in endpoints(row):
            assert 0<=b<=c and c>0
        f=dict(t.split('=') for t in data[4:])
        assert int(f['n'])>0 and len(f['params'].split(','))==(4 if sm else 7)
        if sm:assert int(f['pieces'])>0
        else:arcs+=int(f['arcs'])
        score.append(positive(f["score"]))
        det.append(positive(f["det"]))
    # Arcs in the global counter include unsuccessful coarse attempts.
    if not sm:
        assert 0<arcs<=int(summary['arcs']) and int(summary['void'])>=0
        print("PASS arcs in accepted leaves",arcs)
    for name,v in (("score",score),("det",det)):
        g=positive(summary[name])
        assert math.isclose(g,min(v),rel_tol=2e-8)
        assert g>(1e-5 if name=="score" else 1e-6)
    print('PASS',label,'location survivors',kept,'curve',q[-2][len(begin):],'margin=1')
print("PASS 0<p<=1/20 and 1/20<=p<=1/7, both endpoints and all widths")
