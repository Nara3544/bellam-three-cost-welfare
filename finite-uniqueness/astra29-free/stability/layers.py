"""Exact tests for the reversed tree decomposition (P20), the pricing problem
(P26), and the boundary fee (P27). Synthetic rational data, not a proof.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import prod
from support_check import need

ZERO=F(0)
ONE=F(1)


def tree(m):
    a=F(1,16)
    c=[ZERO]+[a+F(i*(3*m+i),10*m*m) for i in range(1,m+1)]
    cumulative=[(1-c[-1])/(1-x) for x in [a]+c[1:]]
    f=[cumulative[0]]+[cumulative[i]-cumulative[i-1] for i in range(1,m+1)]
    ratios=[ZERO]+[f[i]/cumulative[i-1] for i in range(1,m+1)]

    def tr(i,v):
        return c[i]-ratios[i]*(v-c[i])

    @lru_cache(None)
    def E(y):
        return sum(p*max(ZERO,y-u) for p,u in zip(f,c))

    branches={(): (ONE,ONE)}
    def visit(path):
        x,b=branches[path]
        for i in range(1,m+1):
            if c[i]>=x:break
            t=tr(i,x)
            child=path+(i,)
            branches[child]=(t,b*f[i]*(x-c[i])/E(t))
            visit(child)
    visit(())
    need(len(branches)==1+2**(m-1),'tree size')
    need(len(set(x for x,b in branches.values()))==len(branches),'distinct values')
    checks=0
    for s in range(1,min(m,5)):
        lhs={x:w*E(x) for path,(x,w) in branches.items() if len(path)>=s}
        rhs={}
        previous={}
        covered=[]
        for ids in combinations(range(1,m+1),s):
            def compose(z):
                for i in reversed(ids):
                    z=tr(i,z)
                return z
            left,right=sorted((compose(ONE),compose(c[ids[-1]])))
            length=(1-c[ids[-1]])*prod(ratios[i] for i in ids)
            need(length==right-left,'P21 length')
            need((compose(ONE)==left)==bool(s%2),'P22 orientation')
            prefix=ids[:-1]
            if prefix in previous:
                p,q=previous[prefix]
                need(right==p or left==q,'contiguous consecutive cells')
            previous[prefix]=(left,right)
            covered.append((left,right))
            for z,w in branches.values():
                if z<=c[ids[-1]]:continue
                b=w
                v=z
                for i in reversed(ids):
                    if v<=c[i]:
                        b=ZERO
                        break
                    b*=f[i]*(v-c[i])
                    v=tr(i,v)
                    if i!=ids[0]:b/=E(v)
                if b:
                    rhs[v]=rhs.get(v,ZERO)+b
                    need(left<=v<=right,'image in cell')
        covered.sort()
        need(all(t[1]<=u[0] for t,u in zip(covered,covered[1:])),'disjoint interiors')
        need(lhs==rhs,'exact P20 measure')
        checks+=len(lhs)
    return len(branches),checks


def periodic(R,L,price,reverse):
    # Law on [0,1): point mass 3/4 at 0, remaining mass proportional to z
    # on [0,2/5] or its reflection. Both endpoints are fixed.
    M=F(2,5)
    N=R*L
    total=[ZERO]
    first=[ZERO]
    for i in range(N):
        cell=i//L
        l=F(i%L,L)
        r=l+F(1,L)
        if not reverse:l,r=1-r,1-l
        l=min(l,M)
        r=min(r,M)
        prob=(r*r-l*l)/(4*M*M)
        moment=(r**3-l**3)/(6*M*M)
        if not reverse:moment=prob-moment
        if not i%L:prob+=F(3,4)
        total.append(total[-1]+prob)
        first.append(first[-1]+moment+cell*prob)
    need(total[-1]==R,'mass')
    def cost(i,j):
        return price+first[j]-first[i]-F(i,L)*(total[j]-total[i])
    dp=[ZERO]
    for j in range(1,N+1):
        dp.append(min(dp[i]+cost(i,j) for i in range(j)))
    if N<=11:
        opt=R*(price+1)
        for mask in range(1<<(N-1)):
            slots=[0]+[j for j in range(1,N) if mask>>(j-1)&1]+[N]
            opt=min(opt,sum(cost(i,j) for i,j in zip(slots,slots[1:])))
        need(opt==dp[-1],'exhaustive subsets')
    # Direct algebra for the correction in EDGES section 4.
    for i in range(N+1):need(total[i]>=F(i,L),'cumulative dominance')
    return dp[-1]/R


if __name__=='__main__':
    tree_checks=[tree(m) for m in range(3,12)]
    print('PASS trees',len(tree_checks),'nodes and matched atoms',*map(sum,zip(*tree_checks)))
    count=0
    for reverse in (False,True):
        for p in (F(1,200),F(1,10),F(3,5),F(13,8),F(11,2)):
            for L in (5,10):
                values=[periodic(R,L,p,reverse) for R in (1,2,4,8,16)]
                for R,v,w in zip((1,2,4,8),values,values[1:]):
                    need(v-p/R<=w<=v,'edge cost')
                count+=len(values)
    print('PASS grid pricing windows',count)
