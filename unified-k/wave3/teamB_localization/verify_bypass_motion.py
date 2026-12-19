"""Exact regression for a parent and all of its common-cutoff leaves."""
from fractions import Fraction as F
from itertools import combinations

count=holes=ties=0
for c,d,e in combinations(range(1,10),3):
    for v in range(c+1,11):
        for q,f,g in combinations(range(1,10),3):
            costs=[F(i,10) for i in (c,d,e)]
            V=F(v,10)
            a=F(q,f)
            x=(1-costs[0])/a
            R=costs[0]/x
            ell=(V-costs[0])/(1-costs[0])
            def sample(A):
                X=1/(R+A)
                C=[1-(1-p)*A*X/(a*x) for p in costs]
                W=1-(1-ell)*A*X
                cum=[F(f,10),F(g,10),F(1)]
                zero=A*cum[0]
                profits=[(W-p)*m for p,m in zip(C,cum)]
                j=profits.index(max(profits))+1
                T=W-max(profits)/zero
                gains=[(W-p)*(m-l)/(zero*X) for p,m,l in zip(C,cum,[zero]+cum)]
                return j,T/X,sum(gains[:j]),profits.count(max(profits))
            j,Z,G,n=sample(a)
            if Z<=0:continue
            for change in (F(1,100),-F(1,100)):
                J,z,gain,N=sample(a-change)
                assert (J,N)==(j,n)
                assert z==Z-change*ell and gain==G+change*ell
            count+=1
            holes+=j>1
            ties+=n>1
assert holes and ties
print('PASS parents, bypasses, ties',count,holes,ties)
