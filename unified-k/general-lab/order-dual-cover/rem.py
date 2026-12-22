#!/usr/bin/env python3
"""Check the node remainders of cover.cpp from below (needs mpmath).

For random boxes and cells the smallest remainder at the cell's vertices must be
at least sum_k h_k^2/8 * max(-d_k^2 f) over sample points, where f is the stage
reward in all eight coordinates.
usage: python3 rem.py REM_BINARY [boxes] [seed]"""
import random, subprocess, sys
import mpmath as mp
mp.mp.dps = 40; T = mp.mpf(448146)/100000; N = 6; H = mp.mpf(10)**-10
def f(i, x, nu):
    s, om, la, mu, th, pi, pj, et = x; w = om*s; q = mp.e**(-la); y = (1-s)*et; P = q**pi
    m = 1/q-1+w-(1-s)*N*(1-q**(mp.mpf(1)/N))+mu; U = 1-P*y
    S = (1-s)*i*(1-P**(mp.mpf(1)/i)) if i else 0
    G = q*y*(T*(1-y+S-w)-m+2*T*w*(T*(1-om)*U/m*th*th-1)*(1-th))/(U-w)+nu*y
    return (1-q**(pj-pi))*G
rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
boxes = int(sys.argv[2]) if len(sys.argv) > 2 else 60
CELLS = 8; inp = []; jobs = []
for _ in range(boxes):
    n, ny = rng.choice([(20, 12), (40, 24)]); nu = rng.choice([0, 1, 2])
    lo = [rng.uniform(.02, .4), rng.uniform(0, .4), rng.uniform(.25, .9), rng.uniform(0, .4), rng.uniform(.3, .9)]
    big = rng.randrange(5)     # one wide coordinate, so that a lost term is visible
    b = [(l, l+(rng.uniform(.03, .1) if k == big else rng.choice([0, .002, .01]))) for k, l in enumerate(lo)]
    inp.append(f'{n} {ny} {CELLS} {nu} '+' '.join(f'{l!r} {h!r}' for l, h in b))
    for _ in range(CELLS):
        i = rng.randrange(N); c = rng.choice([rng.randrange(n), n-1]); d = rng.choice([c, rng.randrange(c, n)])
        inp.append(f'{i} {c} {d} {rng.randrange(ny)}'); jobs.append((i, nu, b))
r = subprocess.run([sys.argv[1]], input='\n'.join(inp)+'\n', capture_output=True, text=True, check=True)
rows = r.stdout.split('\n')[:-1]; assert len(rows) == len(jobs)
bad = 0; tight = 0
for (i, nu, b), row in zip(jobs, rows):
    v = [float(x) for x in row.split()]; box = b+[(v[0], v[1]), (v[2], v[3]), (v[4], v[5])]; rem = v[6]
    sup = [mp.mpf(0)]*8
    for z in range(5):
        x = [mp.mpf(l if z == 0 else h if z == 1 else rng.uniform(l, h)) for l, h in box]
        f0 = f(i, x, nu)
        for k, (l, h) in enumerate(box):
            if h > l:
                y = list(x); y[k] += H; u = list(x); u[k] -= H
                sup[k] = max(sup[k], -(f(i, y, nu)-2*f0+f(i, u, nu))/H**2)
    need = sum((mp.mpf(h)-l)**2/8*s for (l, h), s in zip(box, sup))
    if need > rem*(1+1e-9)+1e-13: bad += 1
    elif need > 0: tight = max(tight, float(need/rem))
print('FAIL' if bad else 'PASS', len(jobs), 'cells,', bad, 'violations, largest needed/given %.3f' % tight)
sys.exit(bad > 0)
