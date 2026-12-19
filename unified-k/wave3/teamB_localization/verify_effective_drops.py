"""Exact budgets and regression identities for EFFECTIVE_DROPS."""
from fractions import Fraction as Q

e = Q(1, 10**11)
assert 29*14 < (e/2)**2 * 10**29
assert Q(1, 6*16*6)-480*e > Q(1, 1000)
assert 6*(37*(40+160)+2*(80*80+240)) <= 130000
assert 960+168*80+130000 <= 300000
assert 80*80 + 480 <= 7000
assert 2*(6*2+36*2) <= 200
assert 39*7000+960+200 <= 300000
assert Q(2, 80*6*8*6) >= Q(1, 12000)
assert 80*(42*2+81+161+3*160)+80*2*80+480 <= 200000
assert 37*161+2*160*42+36+37*160+2*200000 <= 10**6
assert 2*(400000+2*80*6) <= 10**6
assert (Q(1, 12)-3*e)/(6*288)-300000*e > 4*10**6*e

# Independent product-rule expansion and coincident jumps.
for i in range(1, 101):
    g, F, E, A, P, slope, Y, D, w, u, b = [
        Q((i*j)%103+1, 105) for j in range(1, 12)]
    R = ((g-P)*F+A)/E
    J = (1+Y)*P+D-w*R
    dR = (-slope*F-R*F)/E
    dJ = (1+Y)*(slope+R)-w*dR
    assert 2*E*F*J+E**2*dJ == (
        2*E*((1+Y)*(g*F+A)+F*D)+(E**2*(1+Y)+w*F*E)*(slope-R))
    after = (1+Y-b)*P+D-b*(g-P)-w*((g-P)*(F+u)+A+u*P)/E
    assert E**2*(after-J) == -g*E*(w*u+E*b)

# Enumerate every edge of ordered trees, with ties and strict gaps.
for n in range(2, 10):
    for gap in (0, 1):
        u = Q(1, 2*n)
        costs = [Q(0)] + [1-Q(4*n-gap*i, 5*(n+i)) for i in range(1, n+1)]
        def gain(v):
            return v/2+u*sum(max(v-x, 0) for x in costs[1:])
        tree = [(Q(1), Q(1), 0)]
        for v, mass, _ in tree:
            for i, x in enumerate(costs[1:], 1):
                if x >= v:
                    break
                t = x-(v-x)/(n+i-1)
                assert costs[i-1] <= t < x
                tree.append((t, mass*u*(v-x)/gain(t), i))
        for i, x in enumerate(costs[1:], 1):
            budget = u*sum(m*max(v-x, 0) for v, m, _ in tree)
            assert sum(m*gain(v) for v,m,j in tree if j == i) == budget
            assert sum(m*gain(v)**2 for v,m,j in tree if j == i) <= budget*gain(x)
print("PASS budgets, 100 differential identities and 16 ordered trees")
