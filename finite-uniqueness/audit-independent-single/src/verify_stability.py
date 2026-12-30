"""Independent accounting for uniform Hessian bounds and limiting parameters."""
from collections import Counter
from pathlib import Path
import re
if not __debug__:raise RuntimeError("requires assertions")
logs=Path(__file__).resolve().parent/"logs"
def read(name):
    t=(logs/(name+".txt")).read_text().splitlines()
    assert t and not any("FAIL" in x or "ABORT" in x for x in t)
    return t
def field(s,k):
    return float(re.search(" "+k+r"=([^ ]+)",s).group(1))
def bounds(s,k):
    return tuple(map(float,re.search(" "+k+r"=\[([^,]+),([^]]+)\]",s).groups()))
s=read("stability")
assert s[0]=="Hessian lower bound delta=1"
assert s[-1]=="PASS quantitative check m=7..192+"
assert s[-2].startswith("PASS m>=192 ") and field(s[-2],"pivot")>.0029 and field(s[-2],"leaves")>0
rows=[t for t in s if t.startswith("PASS m=")]
assert len(rows)==185
for m,t in enumerate(rows,7):
    assert field(t,"m")==m and field(t,"leaves")>=1 and field(t,"factor")>=1 and field(t,"err")<1e-7
print("error factors",dict(Counter(field(t,"factor") for t in rows)))
print("largest residual",max(field(t,"err") for t in rows))
print(s[-2])
v=read("limit")
assert len(v)==3 and all(x.startswith("PASS") for x in v)
assert v[0].startswith("PASS sublevel K<=203/50 Q<.98 r>.005")
assert v[1].startswith("PASS continuum stationary") and bounds(v[1],"Jacobian")[0]>0
assert v[2].startswith("PASS expansion mesh=2048 ")
for k,lo,hi in [("r",.0678725052,.0678725053),("A",.5724882349,.5724882351),
                ("K",4.0378781720,4.0378781721),("gamma",.80150373513,.80150373514)]:
    a,b=bounds(v[1],k)
    assert lo<a<=b<hi
for k,lo,hi in [("K1",3.569646116,3.569646117),("gamma1",.1406467954,.1406467956)]:
    a,b=bounds(v[2],k)
    assert lo<a<=b<hi
print("PASS all m>=7 unit margin, limiting stationary point and coefficient")
