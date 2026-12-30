"""Rational inequalities used in CONTACT.md. No environmental rounding assumptions."""
from fractions import Fraction as F
from math import factorial

K = F(91, 20)
B_CEILING = F(2718, 1000)
SLOPE = F(368, 1000)


def check(ok):
    if not ok:
        raise ArithmeticError("inequality not certified")


def raise_mass(z, y, degree):
    # H >= log(1+z/(1-y)), with lower bounds z and y, y<1.
    v = z / (z + 2 * (1-y))
    check(0 < v < 1)
    lower = 2 * sum(v**j / j for j in range(1, degree+1, 2))
    return F(int(10000*lower), 10000)


def test_mass():
    check(sum(F(1, factorial(j)) for j in range(8)) > B_CEILING)
    check(SLOPE * B_CEILING > 1)
    z = B_CEILING / (1+K)
    h = F(48, 100)
    check(z > h)
    for _ in range(3):
        y = B_CEILING * (1+h) / (1+K+h)
        check(y < 1)
        h = raise_mass(z, y, 5)
        print("lower mass", h)
    check(B_CEILING*(1+h) > 1+K+h)
    print("PASS B < 2.718")


def test_contact():
    counts = []
    for j in range(18):
        lo, hi = 2 + F(j, 25), 2 + F(j+1, 25)
        h = lo / (1+K)
        for i in range(12):
            y = lo * (1+h) / (1+K+h)
            s = min((hi-2)/(hi-1+h), 1-y)
            if s < 0 or lo-1-K*s > (1-s)*SLOPE*hi:
                counts.append(i)
                break
            check(0 <= s < 1 and y < 1)
            z = max(lo/(1+K), lo-1-K*s)
            h = max(h, raise_mass(z, y, 3))
        else:
            raise ArithmeticError((lo, hi))
    check(hi >= B_CEILING)
    print("PASS 18 closed intervals, updates", *counts)


if __name__ == "__main__":
    test_mass()
    test_contact()
