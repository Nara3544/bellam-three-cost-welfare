"""Exact small-grid regression, including every reserve breakpoint per buyer."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def bid(f, c, v, r):
    if r >= v:
        return -1
    return min((p for p in {r, *c} if p >= r),
               key=lambda p: (-(v-p)*sum(w for w,x in zip(f,c) if x<=p), p))


def missed(c, v, p):
    return [max(v-x, 0) if p<x else 0 for x in c]


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def check(c, f, D):
    n = len(c)
    F = [sum(f[:i+1]) for i in range(n)]
    g = list(f)
    for j in sorted(D, reverse=True):
        scale = sum(g[:j+1])/sum(g[:j])
        g[:j] = [w*scale for w in g[:j]]
        g[j] = Q(0)
    pi = []
    for j in range(n):
        if j in D:
            pi.append([dot(f[:j], col)/F[j-1] for col in zip(*pi)])
        else:
            pi.append([Q(i == j) for i in range(n)])
    assert [dot(f, col) for col in zip(*pi)] == g
    for i in range(n):
        assert sum(g[:i+1]) == F[i]*prod(F[j]/F[j-1] for j in D if j>i)
    C = Q(0)
    for i in range(n):
        bound = Q(0)
        for j in D:
            if j > i:
                prob = prod(F[h-1]/F[h] for h in range(i+1,j) if h not in D)
                assert sum(pi[j][:i+1]) == prob
                bound += f[j]*max(1-c[j],0)*prob
        C = max(C, bound)
    cases = 0
    for v in {Q(i, 6) for i in range(8)} | set(c):
        cuts = {Q(0), v, *c}
        for h in (f,g):
            H = [sum(h[:i+1]) for i in range(n)]
            for i,j in combinations(range(n), 2):
                r = v-(v-c[j])*H[j]/H[i]
                if c[i] <= r <= c[i+1]:
                    cuts.add(r)
        points = sorted(cuts)
        cuts.update((x+y)/2 for x,y in zip(points,points[1:]))
        for r in cuts:
            p, t = bid(f,c,v,r), bid(g,c,v,r)
            assert t <= p
            old = missed(c,v,p)
            A = sum(f[j]*(old[j]-dot(pi[j],old)) for j in D)
            assert dot(f,old)-dot(g,missed(c,v,t)) <= A
            assert A <= sum(f[j]*max(v-c[j],0) for j in D)
            if v <= 1:
                assert A <= v*C
            cases += 1
    return cases


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    total = 0
    for n in range(3,6):
        for costs in combinations(range(1,6), n-1):
            c = [Q(0)] + [Q(i,6) for i in costs]
            for weights in ([1]*n, list(range(1,n+1)), list(range(n,0,-1))):
                f = [Q(w,sum(weights)) for w in weights]
                for mask in product((False,True),repeat=n-1):
                    if any(mask):
                        total += check(c,f,{j+1 for j,b in enumerate(mask) if b})
    print('PASS',total,'reserve/value/deletion cases')
