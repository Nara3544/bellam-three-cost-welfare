"""Exact necessary-condition screen. Python 3.12, no optimizer."""
from fractions import Fraction as Q
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from verify_unified import Seller, eval_raw_ordered


def scan(s, D, v):
    peak = u = Q(0)
    for j in range(s.m, 0, -1):
        if j in D:
            u += s.f[j]*max(v-s.c[j], 0)
        else:
            u *= 1-s.a[j-1]
        peak = max(peak, u)
    return peak


def screen(s, K, D):
    assert 0 < s.d/K < s.c[1] and s.c[-1] < 1
    theta = s.adverse_theta(Q(1))
    active = [(i,x) for i,x in enumerate(theta,1) if x > s.d/K]
    assert active
    h = max(x for i,x in active)
    t = [(x, s.f[i]*(1-s.c[i])*(1+s.M/s.E(x))) for i,x in active]
    assert K*s.E(h) > s.M
    floor = max(1+sum(w for x,w in t), (K+1)/(K-s.M/s.E(h)))
    def r(x):
        return scan(s,D,x)/(s.M+s.E(x))
    peak = r(h)
    plain = scan(s,D,Q(1))
    bound = peak + max(0, plain-peak-sum(w*(peak-r(x)) for x,w in t))/floor
    assert 0 <= bound <= plain
    if min(s.c[i] for i in D) >= h:
        assert bound == plain/floor
    return plain, bound


def ordered_tree(s):
    def walk(v, w):
        yield v,w
        for i,x in enumerate(s.adverse_theta(v),1):
            if s.c[i] < v:
                assert 0 < x < v
                yield from walk(x,w*s.f[i]*(v-s.c[i])/s.E(x))
    return list(walk(Q(1),Q(1)))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    rows = json.loads((ROOT/'breaker/wave2_counterexamples.json').read_text())
    count = 0
    for name,d in rows.items():
        if d.get('kind') == 'peak_check':
            continue
        s = Seller(list(map(Q,d['a'])),list(map(Q,d['Y'])))
        K = Q(d['K'])
        assert s.is_ordered_Y() and eval_raw_ordered(s,K)[0] > 1
        tree = ordered_tree(s)
        T = sum(w*(s.M+s.E(v)) for v,w in tree)
        assert sum(w*s.E(v) for v,w in tree[1:])*(K+1) > T
        for mask in range(1,1<<s.m):
            D = {j+1 for j in range(s.m) if (mask>>j)&1}
            plain, bound = screen(s,K,D)
            actual = sum(w*scan(s,D,v) for v,w in tree)/T
            assert actual <= bound <= plain
            count += 1
    print('PASS',count,'tree/subset bounds')
    # A nondiagonal seller passing every plain subset test at these lower bounds.
    s = Seller([Q(1,4),Q(1,25)], [Q(87,100),Q(86,100)])
    K = Q(113,20)
    tau = K/(1+K)
    assert s.q+s.M < tau
    for D in ({1},{2},{1,2}):
        gap = (Q(67,77) if len(D)==1 else Q(1))-tau
        plain, bound = screen(s,K,D)
        assert plain > gap
        if D == {2}:
            assert bound < gap
            print('Top deletion:',bound,'<',gap,'<',plain)
