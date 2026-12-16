"""Exact rational k=5 upper bound. Stdlib only. Do not run under python -O."""
from fractions import Fraction as Q
from math import prod

if not __debug__:
    raise RuntimeError("Run without -O")

def family(alpha, x):
    """Return seller cost, CDF, mass; buyer values and unnormalized masses."""
    assert 0 < x < 1 and all(0 < a < 1 for a in alpha)
    P = [Q(1)]
    for a in alpha:
        P.append(P[-1]*(1-a))
    p = P[-1]
    c = [Q(0)]+[1-r*x for r in P[1:]]
    F = [p/r for r in P]
    f = [F[0]]+[y-z for y,z in zip(F[1:],F)]
    def E(v):
        return sum(w*max(0,v-u) for u,w in zip(c,f))
    B = {}
    def grow(v, mass):
        B[v] = B.get(v,0)+mass
        for i,a in enumerate(alpha,1):
            if c[i] >= v:
                break
            t = c[i]-a*(v-c[i])/(1-a)
            assert c[i-1] <= t < c[i] and t > 0
            grow(t, mass*f[i]*(v-c[i])/E(t))
    grow(Q(1),Q(1))
    return c,F,f,B

def audit(c,F,f,B):
    """Independent best response: enumerate all cells and endpoints, no use of family thresholds."""
    assert c[0]==0 and all(c[i]<c[i+1] for i in range(len(c)-1))
    assert all(w>0 for w in f+list(B.values())) and sum(f)==1
    assert all(F[i]==sum(f[:i+1]) for i in range(len(f)))
    M = sum(ci*fi for ci,fi in zip(c,f))
    def buyer(v,r):
        bids = [r]+[t for t in c if t>=r]
        choices = [(Q(0),M)]
        for t in bids:
            profit = sum(w*(v-t) for u,w in zip(c,f) if u<=t)
            wel = M+sum(w*(v-u) for u,w in zip(c,f) if u<=t)
            choices.append((profit,wel))
        best = max(q for q,w in choices)
        return min(w for q,w in choices if q==best)
    # Within each cost interval, candidate bids are the reserve and allowed
    # seller atoms. Only reserve profit changes, affinely with slope -F[j].
    # Shutdown switches at r=v. On each remaining open cell welfare is constant.
    cuts = set(c)|set(B)
    for v in B:
        for j in range(len(c)-1):
            for i in range(j+1,len(c)):
                t = v-(v-c[i])*F[i]/F[j]
                if c[j] <= t <= c[j+1]:
                    cuts.add(t)
    cuts = sorted(cuts)
    probes = cuts+[(l+r)/2 for l,r in zip(cuts,cuts[1:])]+[cuts[-1]+1]
    FB = sum(mass*sum(w*max(u,v) for u,w in zip(c,f)) for v,mass in B.items())
    W = [sum(mass*buyer(v,r) for v,mass in B.items()) for r in probes]
    assert max(W)==W[0]
    return max(W)/FB,len(cuts),len(probes),W,FB

if __name__ == '__main__':
    *alpha,x = [Q(n,10**12) for n in
        (87341320220,112671202115,129072804143,141769916827,901996502713)]
    c,F,f,B = family(alpha,x)
    ratio,cuts,probes,W,FB = audit(c,F,f,B)
    assert len(c)==5 and len(B)==9
    lo = Q('0.83065234636779748595')
    hi = lo+Q(1,10**20)
    assert lo < ratio < hi
    # The advertised upper bound is strict for every individual reserve.
    assert all(w < hi*FB for w in W)
    assert ratio/(1-ratio)<Q(490502,100000)
    print('seller atoms:',len(c),'distinct buyers:',len(B))
    print('cuts:',cuts,'probes including endpoints, interiors, tail:',probes)
    print('0.83065234636779748595 < witness ratio < 0.83065234636779748596')
    print('strict uniform margin below RHS:',int((hi-ratio)*10**26),'or more units of 1e-26')
    for v in sorted(B):
        print('buyer',format(float(v),'.12f'),'mass',format(float(B[v]/sum(B.values())),'.12f'))

