"""Cross-check the shape and two-width replay counters. Does not recompute the boxes."""
from pathlib import Path
from fractions import Fraction as R
import sys,re

def tokens(s,names,cast=int):
    words=s.split()
    assert words[::2]==names.split() and len(words)%2==0
    return list(map(cast,words[1::2]))

def shape(d,n):
    rows=(d/f'wide_shape_{n}.txt').read_text().splitlines()
    assert len(rows)==9
    prev=(0,0,0,0,0)
    for i,line in enumerate(rows[:8],1):
        j,nn,kk,ww,pp,dd=tokens(line,'band boxes kept work peak depth')
        cur=(nn,kk,ww,pp,dd)
        assert i==j and all(a>=b for a,b in zip(cur,prev)) and nn>prev[0]
        assert (nn+j)%2==0 and nn+j>=2*kk
        prev=cur
    assert rows[-1].startswith('PASS shape ')
    k,b,t,e,h,l,p,c,w,lower,gap=tokens(rows[-1][len('PASS shape '):],
       'K beta boxes excluded kept depth peak cells work h gap',R)
    assert k==[R('4.03'),R('4.36')][n-1] and b==R(1,4)
    assert (t,h,w,p,l)==prev and t+8==2*(e+h)
    assert 0<h and 0<=e and 1<=l<=49 and 12<=p<=512 and p.denominator==1
    assert 24*h<=c<=2*p*h and c<=w and c%2==0
    assert lower>1 and gap>0
    return int(t),int(h),int(c)

def pair(d):
    rows=(d/'wide_pair.txt').read_text().splitlines()
    assert len(rows)==7
    prev=(0,0,0,0,0)
    for i,line in enumerate(rows[:6],1):
        j,t,h,w,e,z=tokens(line,'band nodes kept tests excluded depth')
        cur=(t,h,w,e,z)
        assert i==j and all(a>=b for a,b in zip(cur,prev)) and t>prev[0]
        assert t+i==2*(e+h) and h<=w<=t and 0<z<=50
        prev=cur
    frag="PASS two final widths K=403/100 and 109/25 major and beta=1/4 "
    assert rows[-1].startswith(frag)
    assert tuple(tokens(rows[-1][len(frag):],'nodes kept tests excluded depth'))==prev
    assert (d/'wide_sample.txt').read_text().strip()==(
        "PASS rational jets enclosed by actual two-tail matrix, synthetic integral values 192 matrices 1920 entries")
    return prev[:2]

def main(d):
    if not __debug__:raise ValueError('requires assertions')
    n,k,c=map(sum,zip(shape(d,1),shape(d,2)))
    print("PASS position comparison both K and both d endpoints, nodes",n,"accepted",k,"cells",c)
    n,k=pair(d)
    print("PASS mixed Hessian with two final widths, nodes",n,"accepted",k)

if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'logs')

