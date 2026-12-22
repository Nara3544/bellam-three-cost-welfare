#!/usr/bin/env python3
"""Compare the interval jets in cover.cpp with 50-digit values (needs mpmath).
usage: python3 unit.py UNIT_BINARY [cases]"""
import random, subprocess, sys
import mpmath as mp
mp.mp.dps = 50; T = mp.mpf(448146)/100000; N = 6
def G(i, x, nu):
    s, om, la, mu, th, pi, et = x; w = om*s; q = mp.e**(-la); y = (1-s)*et; P = q**pi
    m = 1/q-1+w-(1-s)*N*(1-q**(mp.mpf(1)/N))+mu; U = 1-P*y
    S = (1-s)*i*(1-P**(mp.mpf(1)/i)) if i else 0
    z = T*(1-om)*U/m; t = th**-2
    return q*y*(T*(1-y+S-w)-m+T*w*(z-t)/t*2*(1-t**mp.mpf(-.5)))/(U-w)+nu*y
rng = random.Random(5); L = []; C = []
for _ in range(int(sys.argv[2]) if len(sys.argv) > 2 else 400):
    i = rng.randrange(6); k = rng.randrange(7); nu = rng.choice([0, 1.5]); wd = rng.choice([0, 1e-3, 1e-2])
    c = [rng.uniform(.02, .6), rng.uniform(0, .5), rng.uniform(.25, 1), rng.uniform(0, .4), rng.uniform(.3, .98), rng.uniform(.02, .95), rng.uniform(.1, .98)]
    b = [(x, x+wd) for x in c]; L.append(f'{i} {k} {nu} '+' '.join(f'{l!r} {h!r}' for l, h in b)); C.append((i, k, nu, b))
out = subprocess.run([sys.argv[1]], input='\n'.join(L), capture_output=True, text=True).stdout.split('\n')
n = 0; wide = 0
for (i, k, nu, b), l in zip(C, out):
    if l == 'bad': continue
    v = [float(x) for x in l.split()]
    for _ in range(3):
        x = [mp.mpf(rng.uniform(*r)) for r in b]; h = mp.mpf(10)**-12
        def at(d): y = list(x); y[k] += d; return G(i, y, nu)
        f0, fp, fm = at(0), at(h), at(-h); d = (fp-fm)/(2*h); e = (fp-2*f0+fm)/h**2
        for a, z, o in ((f0, 0, 0), (d, 2, 1e-15), (e, 4, 1e-15)):
            assert v[z]-o*(1+abs(v[z])) <= a <= v[z+1]+o*(1+abs(v[z+1])), (i, k, a, v)
        n += 1
    E = mp.e**(-mp.mpf(b[2][0])*7) if abs(b[2][0]*7) <= 8 else None
    if E is not None:  # -a*7 is rounded once in the driver
        assert v[6]*(1-1e-14) <= E <= v[7]*(1+1e-14) and v[7]-v[6] < 1e-12*v[7]
print('PASS', n, 'jet points')
