"""Prepare and check a direct curvature replay without invoking the search."""
import sys,struct,subprocess
from pathlib import Path
from fractions import Fraction as F
import volume
if not __debug__:raise RuntimeError("assertions required")
def bits(v):
    x=float(v)
    assert F(x)==v
    return struct.unpack('>Q',struct.pack('>d',x))[0]
def stream(d,label):
    a=(d/('sweep_'+label+'_curve.txt')).read_text().splitlines()[:-2]
    yield str(len(a))
    for line in a:
        z=volume.parse(line)
        pairs=[bits(t) for interval in z for t in interval]
        args=dict(v.split('=') for v in line.split()[4:])
        h=[float(q) for q in args["params"].split(',')]
        if label=='small':
            assert len(h)==4
            h.extend([1.34,.52,4])
        assert len(h)==7
        yield ' '.join(map(str,[*pairs,int(args['n']),int(args.get('pieces',0)),*map(bits,h)]))
def run(d,executable):
    for label in volume.data:
        volume.check(d,label)
        s='\n'.join(stream(d,label))+'\n'
        out=subprocess.check_output([executable,label],input=s,text=True)
        assert out.startswith("PASS direct "+label+" ") and "margin=1 " in out
        print(out,end='',flush=True)
if __name__=='__main__':run(Path(sys.argv[1]),sys.argv[2])
