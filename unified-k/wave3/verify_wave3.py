"""Exact ordered-tree deletion experiment. Run without -O."""
from fractions import Fraction as Q
from pathlib import Path
import json
import sys
root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
from verify_unified import Seller, eval_raw_ordered, fmt_q


def threshold(a, y, K):
    s = Seller(a, y)
    def visit(v, end):
        L = H = Q(0)
        for i in range(1, end):
            gap = v - s.c[i]
            if gap <= 0:
                continue
            u = v - gap / (1 - a[i-1])
            assert 0 < u < v
            mass = s.f[i] * gap
            w = mass / s.E(u)
            l, h = visit(u, i)
            L += mass + w*l
            H += w*(1+h)
        return L, H
    L, H = visit(Q(1), len(a)+1)
    B = 1 + H * sum(c*f for c, f in zip(s.c, s.f))
    assert L > 0
    for t in (K, K+1):
        assert eval_raw_ordered(s, t)[0] == 1-B+t*L
    return B/L, B, L, H


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    rows = json.loads((root/'breaker/wave2_counterexamples.json').read_text())
    count = 0
    for name, d in rows.items():
        if d.get('kind') == 'peak_check':
            continue
        a, y, K = list(map(Q,d['a'])), list(map(Q,d['Y'])), Q(d['K'])
        r = a.index(min(a))
        before, B, L, H = threshold(a, y, K)
        after, Bd, Ld, Hd = threshold(a[:r]+a[r+1:], y[:r]+y[r+1:], K)
        assert before < K < after and 3 < (after-before)/a[r] < 13
        if r == 0:
            t = a[0]
            R = (1+t*y[0]/(1-y[0]))**(len(a)-1)
            from math import prod
            x = [ai*yi/(1-y[0]) for ai, yi in zip(a[1:], y[1:])]
            D = prod(1+v for v in x)*sum(v/(1+v) for v in x)
            assert Hd-H <= t*y[0]*D/(1-y[0])
            assert Hd <= R*H and Bd <= 1+R*(B-1)
            assert L <= (1-t)*Ld + Seller(a,y).q*t*y[0]*(1+H)
        print(name, r+1, fmt_q(before), fmt_q(after), fmt_q((after-before)/a[r]))
        count += 1
    assert count == 10
