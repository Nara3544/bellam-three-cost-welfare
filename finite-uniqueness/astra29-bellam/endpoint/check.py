"""Reconcile the counters in the endpoint certificates. No numerical replay."""
from pathlib import Path
import sys

def tokens(row,labels):
    words=row.split()
    assert len(words)%2==0 and words[::2]==labels.split()
    return tuple(map(int,words[1::2]))

def main(d):
    data=(d/'endpoint_prove.txt').read_text().splitlines()
    assert len(data)==10
    prev=(0,)*9
    for j,line in enumerate(data[:-1],1):
        z=tokens(line,'band nodes kept excluded kernel_fail depth_fail slices probes depth slice_depth')
        i,n,k,e,f,t,s,p,h,w=z
        assert i==j and n+j==2*(k+e) and f+t<=n-k-e
        assert all(a>=b for a,b in zip(z[1:],prev)) and n>prev[0]
        assert p>=s>=4*k and h<=52 and w<16
        prev=z[1:]
    start="PASS arbitrary tails K=403/100,109/25 major and beta=1/4 "
    assert data[-1].startswith(start)
    assert tokens(data[-1][len(start):],'nodes kept excluded slices depth slice_depth')==(n,k,e,s,h,w)
    assert (d/'endpoint_sample.txt').read_text().strip()==(
        'PASS independent integration and derivatives in actual matrices 128 records 5120 enclosures')
    print('PASS free initial length, arbitrary remaining widths, nodes',n,'accepted',k,'one-dimensional cells',s,'depth matrices',8*s)
if __name__=='__main__':
    if not __debug__:raise ValueError('requires assertions')
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'logs')

