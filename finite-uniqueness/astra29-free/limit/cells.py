"""Certified local inequalities for two-sided support constraints.
See TWO-SIDED.md, CELLS.md, PRICES.md. No floating point in the tests.
"""
from fractions import Fraction as F
from math import comb
from limit import (Profile, req, rat, ONE, UNIT, exp, hfun, endpoints, sqrt,
                   display, I)


def hull(a, b):
    return I(min(a.lo, b.lo), max(a.hi, b.hi))


class Cells(Profile):
    def basic(self, x):
        w = self.b * exp(self.r - x)
        h = hfun(x, self.Q)
        g = self.S - x*h
        return w, h, g

    def derived(self, x, w, h, g):
        R = x - 1 + w
        U = h - g
        a = R*g/x**2
        b = self.J + (1-w)*U/x
        d = b/a
        d1 = ((-g/x + R*h/x**2)/a
              - d*((x-R)/R - U/g - 2/x))
        M = 1-exp(x-self.Q)
        low = 1-1/g
        return d, d1, M, low

    def check(self, count):
        side = self.basic(self.r)
        a = self.r
        bounds = None
        for i in range(1, count+1):
            b = self.r + (self.Q-self.r)*i/count
            other = self.basic(b)
            x = hull(a, b)
            w, h, g = [hull(u, v) for u, v in zip(side, other)]
            d, d1, M, low = self.derived(x, w, h, g)
            maj = ((h-g)*exp(self.Q-x)/g).hi
            if M.lo > 0:
                maj = min(maj, (low/M).hi)
            safe = 1+d-sqrt(d*(1+d))
            box = [d, d1, M, low, I(maj), safe-I(maj)]
            bounds = box if bounds is None else list(map(hull, bounds, box))
            a, side = b, other
        for label, z in zip(['D/B', 'derivative', 'M', 'low', 'low/M upper',
                             'saving margin lower'], bounds):
            print(label, display(z, 10))
        d, d1, M, low, h, gap = bounds
        req(d.lo > rat('.09').hi and d.hi < rat('3.5').lo, 'D/B range')
        req(d1.lo > 0, 'increasing D/B')
        req(M.hi < rat('.436').lo and low.hi < rat('.282').lo,
            'low support and mass')
        req(h.hi < rat('.65').lo and gap.lo > 0, 'single-slot replacement')
        req(self.hg.hi < rat('3.7').lo, 'left H bound')
        print('left H', display(self.hg, 23))
        for x in (self.r, self.Q):
            d, d1, M, low = self.derived(x, *self.basic(x))
            w, h0, g = self.basic(x)
            A = (x-1+w)*g/x**2
            jump = sqrt(A)*d/d1
            req(jump.hi < rat('.1').lo if x is self.r else
                (jump/(1+d)).lo > rat('.45').hi, 'boundary jumps')
            print('endpoint D/B', display(d, 23))
            print('jump prefactor', display(jump, 23))
            if M.lo > 0:
                print('two-slot price', display((1+d)/(2*low*(1-M))-2, 23))
            print('two-atom price', display(d/2, 23))
        print('PASS local inequalities, panels', count)


def product(a, b):
    c = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def weight():
    # (1 - 2t + (2A-1)t^2)q0^2 - 1.641 t^2((A-1)q0+1-At),
    # q0 = .0678 + sum_{l=1}^8 t^l/l.
    A = F(9,4)
    S = F('1.641')
    q = [F('.0678')]+[F(1,l) for l in range(1,9)]
    c = product([1,-2,2*A-1], product(q, q))
    for j, x in enumerate(q):
        c[j+2] -= S*(A-1)*x
    c[2] -= S
    c[3] += S*A
    n = len(c)-1
    pieces = 8
    step = F('.436')/pieces
    for s in range(pieces):
        x = s*step
        b = [step**i*sum(c[j]*comb(j,i)*x**(j-i) for j in range(i,n+1))
             for i in range(n+1)]
        bez = [sum(b[j]*comb(i,j)/comb(n,j) for j in range(i+1))
               for i in range(n+1)]
        req(min(bez)>0, 'strict weighted curvature')
    print('PASS weighted curvature, degree', n, 'Bernstein panels', pieces)


if __name__ == '__main__':
    weight()
    Cells(endpoints()).check(2048)
