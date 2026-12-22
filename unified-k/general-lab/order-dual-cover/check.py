#!/usr/bin/env python3
"""Independent checks of cover.cpp (evidence, not part of the proof).

1. Random admissible paths, evaluated with the original formula for F (true S_i
   and m), lie below the certified value of a random box containing them.
2. The reward and the outer coordinates agree with order-dual section 1.
3. A larger comparison cap must break the certificate.
usage: python3 check.py COVER_BINARY [seed] [boxes]
"""
import math, random, subprocess, sys
T = 4.48146; N = 6

def path(rng):
    while True:
        s = math.exp(rng.uniform(math.log(.006), 0)); w = s*rng.random()**rng.choice([1, 4])*.58
        lam = rng.uniform(.2, 1.06)
        g = [rng.gammavariate(rng.choice([.4, 1, 4, 20]), 1)+1e-9 for _ in range(N)]
        h = [lam*x/sum(g) for x in g]; a = [1-math.exp(-x) for x in h]
        Y = [1-s]
        for _ in range(N-1): Y.append(Y[-1]*math.exp(-rng.choice([0, 0, .02, .2])*rng.random()))
        q = math.exp(-lam); R = sum(x*y for x, y in zip(a, Y)); m = 1/q-1-R+w
        if not (0 < m < T*(s-w) and q*(1-w/s) > .345 and 1/q >= (T+1)/T and 1/q <= (T+1)*R): continue
        tm = T*(s-w)/m; t = tm**rng.random()
        P = 1.; S = 0.; F = 0.; A = 1-w/s
        for x, y in zip(a, Y):
            U = 1-P*y; z = T*A*U/m; assert z >= t*(1-1e-12)
            F += q*x*y*(T*(1-y+S-w)-m+T*w*(z-t)/t*2*(1-t**-.5))/(U-w)
            S += x*y; P *= 1-x
        mlow = 1/q-1+w-(1-s)*N*(1-q**(1/N))
        return F, (s, w/s, lam, m-mlow, t**-.5)

def box(binary, b, *extra):
    p = subprocess.run([binary, *extra, '--box', *[repr(x) for r in b for x in r]], capture_output=True, text=True)
    out = []
    for l in p.stdout.split('\n'):
        if l.startswith('n '): out.append(float(l.split()[7]))
    return out

def main():
    binary = sys.argv[1]; rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    want = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    pts = [path(rng) for _ in range(20000)]
    print('max F over random paths', max(p[0] for p in pts))
    assert all(p[1][3] > -1e-12 for p in pts)
    pts.sort(key=lambda p: -p[0]); tested = inside = done = 0; slack = 9.
    rel = (.12, .03, .05, .03, .12)
    while done < want:
        F, o = pts[rng.randrange(0, 400 if done % 2 else len(pts))]
        b = []
        for k, x in enumerate(o):
            wd = rel[k]*(x if k == 0 else 1); l = x-wd*rng.random(); h = l+wd
            if k in (1, 3): l = max(0., l)
            if k == 4: h = min(1., h)
            b.append((l, max(h, x)))
        r = box(binary, b)
        if not r: continue
        done += 1; m = min(r)
        for G, z in pts:
            if all(l <= x <= h for x, (l, h) in zip(z, b)):
                inside += 1; assert G <= m, (G, m, z, b); slack = min(slack, m-G)
    print(f'PASS {done} boxes, {inside} paths inside, min slack {slack:.5f}')
    crit = [(.054, .062), (0., .02), (.5, .55), (0., .03), (.9, 1.)]
    lo = min(box(binary, crit)); hi = min(box(binary, crit, '--cap', '4.7'))
    print('critical box bound', lo, 'with cap 4.7:', hi); assert lo < 1 < hi
main()
