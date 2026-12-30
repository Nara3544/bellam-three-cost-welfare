"""Summarise the added arithmetic and, optionally, all steps of the common proof."""
from pathlib import Path
from fractions import Fraction as F
import re,sys
if not __debug__:raise RuntimeError("assertions required")
root=Path(sys.argv[1] if len(sys.argv)>1 else "logs")
def lines(k):
    a=(root/(k+".txt")).read_text().splitlines()
    assert a and all(row.startswith("PASS ") for row in a),k
    return a
def field(s,k):
    return int(re.search(r' '+k+r'=(\d+)',s)[1])
u=F(1,3)
low=sum(2*u**(2*k+1)/(2*k+1) for k in range(50))
assert F(.6931471805599452)<low<low+2*u**101/(101*(1-u*u))<F(.6931471805599454)
cert=lines("single_trial")
assert len(cert)==16 and cert[-1]=="PASS one staircase for all m>=7, K<(101+89/m)/25"
assert [row.split()[1] for row in cert[:-1]]=="eps positive-step step-below-one denominator P-low P-high positive-P C-low C-high V D U R S final".split()
for row in cert[:-1]:
    x=row.split()
    assert x[2]=="degree" and 0<=int(x[3])<=35 and 0<=int(x[4])<=51 and int(x[-1])>0
assert lines('single_interpolate')[-1].endswith("positive homogeneous coefficients 112320")
print(cert[-1])
A=lines("single_active")
assert len(A)==3 and "activation k>=8" in A[2]
for i,s in enumerate(A[:-1]):
    assert s.startswith("PASS 0<=p<=1/7 one="+str(i)+" ")
    assert field(s,"nodes")+1==2*field(s,"leaves") and field(s,"depth")<=100
print("PASS one cap, j=1 and j>=2, activation nodes",sum(field(t,"nodes") for t in A[:-1]))
if '--all' in sys.argv:
    for k in [7,9,12]:
        assert F(101,25)+F(89,k*25)<{7:F(455,100),9:F(444,100),12:F(436,100)}[k]
    assert (root/"contact.txt").read_text().splitlines()[-1].startswith("PASS 18 closed intervals")
    rows=lines("plateau")
    assert len(rows)==3
    for label,row in zip(["8..9","10..12","13+"],rows):
        assert row.startswith("PASS k="+label+" ")
        _,_,_,outer,_,leaves,_,depth,*_=row.split()
        assert int(outer)+1==2*int(leaves) and 0<int(depth)<90
    print("PASS nested bounds 4.55, 4.44, 4.36 and equal profits for k>=8")
    region=lines("station_domain")
    assert len(region)==2
    for i,line in enumerate(region):
        assert line.startswith("PASS K<=91/20 large="+str(i)+" ")
        assert field(line,'nodes')+1==2*field(line,'leaves')
    for k in ('order','ratio'):assert len(lines(k))==1 and 'nodes' in lines(k)[0]
    assert lines("sweep_check")[-1].startswith("PASS 0<p<=1/20 and 1/20<=p<=1/7")
    print("PASS all stationary points with K<=91/20 covered by two parameter ranges")
    print("PASS common proof for every k>=8, no individual minimizer calculations")
