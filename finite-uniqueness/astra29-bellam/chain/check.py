"""Check recomputed counters, with no floating-point comparisons."""
from fractions import Fraction as R
from pathlib import Path
import sys


def main(path):
    w=(path/'chain_kernel.txt').read_text().split()
    assert w[0]=='PASS'
    assert w[1::2]=='limit weight nodes cuts leaves depth squared'.split()
    assert list(map(R,w[2:6:2]))==[R(11,2),R(3,16)]
    n,k,j,d=map(int,w[6:14:2])
    assert n==2*k+1 and n<=100000001 and 0<j<=k+1 and 1<=d<=74
    assert 0<R(w[14])<R(121,4)
    assert (path/'chain_sample.txt').read_text().strip()==(
        'PASS independent rational source, prefix and mass 512 records 3584 enclosures')
    print('PASS kernel bound 11/2, nodes',n,'accepted',j,'excluded',k+1-j,'depth',d)


if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'logs')
