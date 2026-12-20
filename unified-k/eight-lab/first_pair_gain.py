"""Exact regression for the first-pair gain decomposition."""
from fractions import Fraction as Q
from math import prod
from swap_order import KF, swap_al


def correction(a, r, j, z):
    u, v = a[:2]
    t = (1-z) * prod(1-h for h in a[2:j])
    change = u*v*t*(1-t)*(u-v)*(r+u+v) / ((r+u+v*t)*(r+v+u*t))
    for i in range(2, j):
        s = (1-z) * prod(1-h for h in a[i+1:j])
        child = a[i]*s
        weight = a[i]*(1-s)/(r+sum(a[:i])+child)
        change += weight * correction(a, r, i, child)
    return change


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for row in ((15,12,10,1,1,1,1), (8,7,6,9,5,10,8), (5,5,9,7,6,5,8)):
        a = [Q(n, 100) for n in row]
        for r in (Q(1, 50), Q(1, 10), Q(15, 64)):
            x = 1/(1+r)
            before = KF(a, x)[2]["G"].v
            after = KF(swap_al(a, 0), x)[2]["G"].v
            assert after-before == correction(a, r, 7, Q(1))
            assert (after > before) == (a[0] > a[1])
    print("PASS first pair gain, 9 exact regressions")
