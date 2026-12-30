"""Check coverage, precision, consistency and finite differences of the
printed, outward enclosures, using exact rationals. Produces a decimal CSV."""
from fractions import Fraction as Q
from pathlib import Path
import csv,re,sys
from decimal import Decimal,localcontext

logs=Path(__file__).resolve().parent/'logs'
def parse(p):
    out={}
    pattern=re.compile(r'PASS k=(\d+) m=(\d+) deg=(\d+) grad2=(\S+) T=(\S+) radius=(\S+) K=\[(\S+),(\S+)\] gamma=\[(\S+),(\S+)\]')
    chunks=[]
    for line in Path(p).read_text().splitlines():
        if line.startswith('PASS values'):
            chunks.append(line)
        if not line.startswith('PASS k='):continue
        k,m,d,g,t,x,l,h,b,u=pattern.fullmatch(line).groups()
        k=int(k)
        assert int(m)==k-1 and k not in out and 2<=int(d)<=128
        assert 0<Q(g)<Q('1e-21') and 0<Q(t)<Q('1e-21') and 0<Q(x)<Q('1e-9')
        L,H,B,U=map(Q,(l,h,b,u))
        assert 4<L<H<Q('4.55') and Q('.8')<B<U<Q('.82')
        assert H-L<Q('1e-20') and U-B<Q('1e-21')
        assert L/(1+L)<=U and H/(1+H)>=B
        out[k]=(b,u,l,h)
    assert list(out)==list(range(8,4002))
    assert chunks in (['PASS values k=8..192 count=185','PASS values k=193..4001 count=3809'],
                      ['PASS values k=8..4001 count=3994'])
    return out

def decimal(x):
    with localcontext() as c:
        c.prec=36
        return Decimal(x.numerator)/Decimal(x.denominator)

def check(path,save):
    out=parse(path)
    print('PASS values contiguous k=8..4001 count',len(out))
    for j in (0,2):
        boxes=[tuple(map(Q,row[j:j+2])) for row in out.values()]
        assert all(v>u for u,v in boxes)
        width=max(v-u for u,v in boxes)
        label='K' if j else 'gamma'
        print('max width',label,decimal(width))
        for r in range(1,6):
            boxes=[(l-s,h-t) for (l,h),(t,s) in zip(boxes,boxes[1:])]
            v=min(x[0] for x in boxes)
            assert v>0
            print('PASS',label,'alternating difference order',r,'count',len(boxes),
                  'minimum lower bound',decimal(v))
    if save:
        with Path(save).open('w',newline='') as fp:
            w=csv.writer(fp,lineterminator='\n')
            w.writerow(['k','m','gamma_lower','gamma_upper','K_lower','K_upper'])
            for k,row in out.items():w.writerow([k,k-1,*row])
    print('PASS decimal value enclosures and difference signs')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('requires assertions')
    if len(sys.argv)>1:
        check(sys.argv[1],None)
    else:
        check(logs/'values.txt',logs.parent/'values.csv')
