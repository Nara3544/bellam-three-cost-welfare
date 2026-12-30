"""Read the terminal counts of the binary trees, without trusting the searcher's summary."""
from pathlib import Path
import re
import sys


def check(folder):
    p=folder/'subspace.txt'
    lines=p.read_text().splitlines()
    assert len(lines)==19
    match=re.fullmatch(r'PASS prefix derivatives bands 4 nodes (\d+) cuts (\d+) depth (\d+)',lines[0])
    n,c,d=map(int,match.groups())
    assert 0<c<3000000 and n==4+2*c and 0<d<55
    print('PASS derivative inequality',n,'nodes',n-c,'leaves',d,'depth')
    for last in (0,1):
        rows=[]
        for i in range(9):
            line=lines[1+2*i+last]
            match=re.fullmatch(r'PASS band=(\d+) end=(\d+) nodes=(\d+) depth=(\d+) removed=(\d+) affine=(\d+) direct=(\d+)',line)
            b,y,n,d,l0,l1,l2=map(int,match.groups())
            assert b==i and y==last and n+1==2*(l0+l1+l2) and 0<n<=500000000
            assert 0<d<=84 and l1+l2>0 and (not last or l1==0)
            rows.append((n,l0,l1,l2,d))
        n,x,a,b=(sum(v) for v in list(zip(*rows))[:4])
        print('PASS case',last,'nodes',n,'excluded',x,'affine',a,'direct',b,'depth',max(r[-1] for r in rows))


if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    check(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'logs')

