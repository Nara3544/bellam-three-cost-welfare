"""Check coverage and summarise the run. File integrity alone is not a proof replay."""
from collections import Counter
from pathlib import Path
import re,sys,subprocess
logs=Path(__file__).resolve().parent/"logs"
if not __debug__:raise RuntimeError("requires assertions")

def load(name):
    lines=(logs/(name+".txt")).read_text().splitlines()
    assert lines and not any(re.search(r"FAIL|ABORT|unresolved",s) for s in lines)
    return lines
def key(row,name):
    return float(re.search(r" "+name+r"=([^ ]+)",row).group(1))
def span(row,name):
    return tuple(map(float,re.search(r" "+name+r"=\[([^,]+),([^]]+)\]",row).groups()))

assert sum(" PASS " in x for x in load("domain"))==6
for name in ["order","ratio","identity","crosscheck"]:
    assert all(x.startswith("PASS") for x in load(name))
sample=load("active_test")
assert len(sample)==2 and sample[0].startswith("PASS direct auctions 80 ") and sample[1].startswith("PASS partial collapse 64 sellers 256 ")
a=load("active")
assert len(a)==43 and a[-1].startswith("PASS activation k>=8 nodes=")
begin=8
total=0
for idx in range(0,len(a)-1,3):
    r=re.match(r"BAND k=(\d+)\.\.(\d+) trial_m=(\d+) ",a[idx])
    first,end,m=map(int,r.groups())
    assert first==begin and m+1==first and span(a[idx],"T")[1]<0
    assert (end>=first or end==0) and (end==0)==(idx==len(a)-4)
    begin=end+1
    for one in (0,1):
        row=a[idx+1+one]
        assert row.startswith("PASS N=") and key(row,"N")==((end-3+one) if end else 0)
        assert key(row,"one")==one and 0<key(row,"K")<4.55
        assert key(row,"nodes")+1==2*key(row,"leaves") and 0<key(row,"depth")<=80
        total+=int(key(row,"nodes"))
assert begin==1 and total==key(a[-1],"nodes")
print(a[-1])
assert load("contact")[-1].startswith("PASS 18 closed intervals")
assert load("plateau_test")[-1].startswith("PASS 126 trees")
rows=load("plateau")
assert len(rows)==3
for label,row in zip(["8..9","10..12","13+"],rows):
    assert row.startswith("PASS k="+label+" ")
    _,_,_,outer,_,leaves,_,depth,*_=row.split()
    assert int(outer)+1==2*int(leaves) and 0<int(depth)<90
print("PASS positive first cutoff implies equal profits, all k>=8")
if sys.argv[1:]==["--sweep"]:
    domain=load("station_domain")
    assert len(domain)==2
    for i,line in enumerate(domain):
        assert line.startswith("PASS K<=91/20 large="+str(i)+" ")
        assert key(line,'nodes')+1==2*key(line,'leaves')
    check=subprocess.check_output([sys.executable,"-B",logs.parent/"sweep"/"check.py",logs],text=True)
    assert check==(logs/"sweep_check.txt").read_text()
    print(check,end="")
    print("PASS sweep plus economic reduction k>=8")
    sys.exit(0)
assert not sys.argv[1:]
t=load("uniform")
assert t[-1].startswith("PASS m>=192 ")
assert sum("relative det" in x for x in t[:-1])==int(t[-1].split()[5])
assert float(t[-1].split()[-1])>.024
print(t[-1])
f=load("finite")
assert len(f)==186 and f[-1]=="PASS m=7..191 count=185"
for i,row in enumerate(f[:-1],7):
    assert row.startswith(f"PASS m={i} k={i+1} ")
    assert key(row,"factor")>=1 and key(row,"err")<1e-7 and key(row,"leaves")>=1
for label in ["c","ma1","mam","r","A","K"]:
    vals=[span(row,label) for row in f[:-1]]
    print(label,min(x[0] for x in vals),max(x[1] for x in vals))
print("error factors",dict(Counter(key(row,"factor") for row in f[:-1])))
print("largest residual row sum",max(key(row,"err") for row in f[:-1]))
print("PASS contiguous support coverage k=8..192 and k>=193")
