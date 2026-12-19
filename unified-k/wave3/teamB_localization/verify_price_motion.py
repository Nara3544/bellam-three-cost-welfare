"""Right difference quotients from unnormalized bids, including ties."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter

K=F(91,20)
step=F(1,10000)
counts=Counter()
for costs in combinations(range(1,10),3):
    c,d,e=[F(i,10) for i in costs]
    for masses in combinations(range(1,10),3):
        q,f,g=[F(i,10) for i in masses]
        cum=(f,g,F(1))
        mass=(f-q,g-f,1-g)
        x=f*(1-c)/q
        u=1-q/f
        unit=q*x
        mean=sum(m*p for m,p in zip(mass,(c,d,e)))
        if mean>=K*q*c:continue
        for vi in range(costs[0],11):
            v=F(vi,10)
            def sample(s):
                prices=(c-s*(1-c),d,e)
                profits=[a*(v-p) for a,p in zip(cum,prices)]
                top=max(profits)
                j=profits.index(top)+1
                cutoff=v-top/q
                M=sum(m*p for m,p in zip(mass,prices))
                gains=[m*max(v-p,0) for m,p in zip(mass,prices)]
                E=q*v+sum(gains)
                G=sum(gains[:j])
                return j,profits.count(top),cutoff,M,E,G
            j,n,t,M,E,G=sample(0)
            if K*q*t<=M:continue
            J,N,T,moved,D,B=sample(step)
            assert J==j and T<=c-step*(1-c) and K*q*T>moved
            assert (T-t)/step==(-x if j==1 else 0)
            assert (D-E)/step==(B-G)/step==(M-moved)/step==unit*u
            # Combined leaf term G*n(t)/unit. Keep the shifted
            # denominator exact, so there is no tolerance or extrapolation.
            score=K-M/(q*t)
            new=K-moved/(q*T)
            slope=(B*new-G*score)/(step*unit*u)
            ell=(v-c)/(1-c)
            assert slope==new+G/(q*T)-(j==1)*ell*M*x/(q*t*T)
            counts['boundary' if v==c else 'bypass' if j>1 else
                   'tie' if n>1 else 'strict']+=1
assert len(counts)==4
print('PASS',dict(counts))
