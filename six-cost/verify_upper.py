"""Exact rational k=6 upper bound. Stdlib only. Do not run under python -O."""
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
        (68649787158,88102834782,101393447721,110949417010,119018257556,908703919160)]
    c,F,f,B = family(alpha,x)
    ratio,cuts,probes,W,FB = audit(c,F,f,B)
    assert len(c)==6 and len(B)==17
    assert ratio/(1-ratio)<Q(236953,50000)
    assert all(w*286953 < 236953*FB for w in W)
    assert all(w*10**24 < 825755239738097308047643*FB for w in W)
    assert Q(47390534928965,10**13)<ratio/(1-ratio)<Q(47390534928966,10**13)
    assert Q(236953,286953)<Q(24,29)
    assert (cuts,probes)==(19,38)
    print('seller atoms:',len(c),'distinct buyers:',len(B))
    print('cuts:',cuts,'probes including endpoints, interiors, tail:',probes)
    print('upper reference:',str(int(ratio*10**24)).zfill(24))
    print('odds reference:',str(int(ratio/(1-ratio)*10**24)).zfill(25))

