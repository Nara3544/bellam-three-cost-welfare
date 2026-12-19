"""Run with Python 3.12 -B. No floating point arithmetic."""
from fractions import Fraction as Q
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from verify_unified import Seller, eval_raw_ordered


def jet(s, K, v):
    """Raw value and derivative from the left. Recursive calls are interior."""
    E = s.E(v)
    F = s.q
    H = K*E-s.M
    correction = Q(0)
    for j in range(1,s.k):
        if v <= s.c[j]:
            break
        f = s.f[j]
        rho = f/F
        t = s.c[j]-rho*(v-s.c[j])
        assert s.c[j-1] < t < s.c[j]
        n, slope = jet(s,K,t)
        H += f*(v-s.c[j])*n
        correction += f*(n-rho*(v-s.c[j])*slope)
        F += f
    return H/E, (K*F+correction-F*H/E)/E


def tests(s,K):
    assert s.is_ordered_Y() and K*(1-s.Y[0]) >= s.d
    end = 1-s.P[-2]*s.Y[-1]
    return [jet(s,K,x)[1] for x in sorted({end,*s.c[1:]})
            if 1-s.Y[0] < x <= end]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    data = json.loads((ROOT/'breaker/witnesses_k8_9_10.json').read_text(),
                      parse_float=str)['exact_verified_witnesses']
    for k in (8,9,10):
        d = data[str(k)]
        s = Seller(list(map(Q,d['a_str'])), [Q(d['x_str'])]*(k-1))
        for key in ("K_upper_lo_str","K_upper_hi_str"):
            suffix = eval_raw_ordered(s,Q(d[key]))[3]
            assert len(suffix)==k-2 and min(suffix)>0
            print(k,key,"minimum suffix floor in millionths",min(suffix)*10**6//1)
        for K in (Q(4), Q(7)):
            slopes = tests(s,K)
            assert len(slopes)==k-2 and min(slopes)>0
            print(k,K,'minimum slope floor in thousandths',min(slopes)*1000//1)
    a = [Q(32,100),Q(1,5),Q(1,1000)]
    s = Seller(a,[Q(93,100)]*3)
    K = Q(517,100)
    assert not eval_raw_ordered(s,K)[-1] and min(tests(s,K))>0
    s = Seller([Q(4,5),Q(4,5),Q(1,10)],[Q(13,20)]*3)
    assert min(tests(s,Q(75)))<0
    print('PASS: sufficient-test miss and negative derivative control')
