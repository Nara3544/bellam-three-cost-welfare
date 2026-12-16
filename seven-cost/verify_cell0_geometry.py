"""Independent exact interval geometry check for the seven-cost cell-0 route.

No mathematical subbox sign or full producer run is certified by this script.
It checks only that named roots, all of which need their own successful proof,
cover the stated domains and that rounded mixed-grid reuse is by containment.
"""
from fractions import Fraction as Q
from itertools import product
assert __debug__

B=1<<36
B40=1<<40
gcdscale=B40//B
old_low=B40//125
old_high=B40//4
cut=(old_low+old_high)//2
g_lower=B//125
g_upper=B//4
hazard_top=10*B//256
h=[g_lower+(B//32-g_lower)*j//8 for j in range(9)]
s=[B//37]+[u*B//256 for u in (14,18,22,27,39)]+[9*B//32]
assert h==[549755813,749471792,949187771,1148903751,1348619730,1548335709,1748051689,1947767668,2147483648]
assert s==[1857283155,3758096384,4831838208,5905580032,7247757312,10468982784,19327352832]
assert h[0]*125<=B and h[-1]*32==B and hazard_top==10*B//256
assert s[0]*37<=B and s[-1]*32==9*B
assert all(a<b for a,b in zip(h,h[1:])) and all(a<b for a,b in zip(s,s[1:]))
assert s[1]>s[0]
uncapped={6,7}
capped={0,1,2,3,4,5}
assert uncapped.isdisjoint(capped) and uncapped|capped==set(range(8))
required={(j,b) for j in capped for b in range(6)}
assert len(required)==36
for j in capped:
    assert Q(h[j+1],B)<=Q(1,36)
    assert 15*B//64==16106127360 and 15*B%64==0
    assert g_lower<15*B//64<g_upper
    for slab in range(1,6):
        # The left child's upper and right child's lower endpoints are identical.
        assert s[slab-1]<s[slab]<s[slab+1]

def old_root(path):
    a=[(old_low,10*B40//256)]+[(old_low,old_high)]*5
    for i,d in enumerate(path):
        axis=max(range(6),key=lambda j:a[j][1]-a[j][0])
        assert axis==i+1
        l,u=a[axis]
        m=(l+u)//2
        assert m==cut
        a[axis]=(l,m) if d=="0" else (m,u)
    return a

R={p:old_root(p[1:]) for p in ("d00000","d00001","d00011","d011")}
assert cut==141836999983
L,H,N=(old_low,cut),(cut,old_high),(old_low,old_high)
A=(old_low,10*B40//256)
assert R["d00000"]==[A,L,L,L,L,L]
assert R["d00001"]==[A,L,L,L,L,H]
assert R["d00011"]==[A,L,L,L,H,H]
assert R["d011"]==[A,L,H,H,N,N]
p_lower,p_upper=cut//gcdscale,(cut+gcdscale-1)//gcdscale
assert (p_lower,p_upper)==(8864812498,8864812499)
assert p_lower*gcdscale<cut<p_upper*gcdscale

parts={"L":(g_lower,p_lower),"X":(p_lower,p_upper),"H":(p_upper,g_upper),"N":(g_lower,g_upper)}
def sampled_cap_reuse(x):
    # Indexed by hazard after a1. Mirror source's exact endpoint inequalities.
    def low(i):return gcdscale*x[i][1]<=cut
    def high(i):return gcdscale*x[i][0]>=cut
    return low(0) and ((low(1) and low(2) and (low(3) or (high(3) and high(4)))) or (high(1) and high(2)))

def as_exact_old_physical(x):
    # Physical points are strictly greater than 1/125; clipping the
    # outward enclosure to that threshold is valid for the containment.
    return [(max(Q(a,B),Q(1,125)),Q(b,B)) for a,b in x]

for kinds in product(parts,repeat=5):
    x=[parts[k] for k in kinds]
    if not sampled_cap_reuse(x):continue
    y=as_exact_old_physical(x)
    # d00000 and d00001 concatenate in a6 as one deliberately merged box.
    old=[ [A,L,L,L,L,N],R["d00011"],R["d011"] ]
    assert any(all(Q(l,B40)<=lo<=hi<=Q(u,B40)
                   for (l,u),(lo,hi) in zip(root[1:],y))
               for root in old)

# Negative check: a coordinate crossing the true 40-bit midpoint is not
# classified as low or high just because of its 36-bit bounding ticks.
assert not sampled_cap_reuse([parts[k] for k in "XLLLL"])
assert not sampled_cap_reuse([parts[k] for k in "LLLXL"])
assert not sampled_cap_reuse([parts[k] for k in "LLLNX"])
assert sampled_cap_reuse([parts[k] for k in "LLLLN"])
print("PASS exact cell-0 root geometry, 36 required switch slices and 6D reuse")
