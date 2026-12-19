"""Exact checks of the variable-gap middle estimate without stationarity."""
from verify_adjacent import Q, Seller, ordered_tree
from verify_first_rational import log_lower, log_upper
from verify_endpoint import eval_raw_ordered, tests
from random import Random


def check(s, K, j):
    x = s.Y[0]
    r, u = 1/x-1, s.a[0]
    R, P = r+u, sum(s.a[:j-1])
    D, b, y = r+P, s.a[j-1], s.Y[j-1]/x
    h = 1-y
    V, U = D+h, D+h+b*y
    A = sum(s.a)
    total = sum(a*z/x for a,z in zip(s.a,s.Y))
    delta = s.d/x
    assert delta < K*r and min(tests(s,K)) > 0
    tree = ordered_tree(s)
    H = sum(w for v,w in tree)-1
    W = e = Q(0)
    for v,w in tree:
        if s.c[j] <= v < 1:
            W += w
            e += w*(v-s.c[j])/(x*s.P[j])
    assert e + U*W == total-P-b*y
    consumed = u/r + log_lower((P-u)/R) + b*y/V
    consumed += u*max(0,total/R-H) + (P-u)*max(0,total/D-H) + b*e/U
    assert W+consumed <= H
    J = eval_raw_ordered(s,K)[1]
    actual = P*J[j-1]-sum(a*z for a,z in zip(s.a[:j-1],J))
    loss = max(0,D*(P-u)-R*(1-P+u))*P/(1-P+u)
    dl = max(0,delta/K-loss)
    F = P*P/(r*D**2)+2*(log_lower(P/r)-P/D)
    first = max(0,u*(u/(r*R)+1/r**2-(1-u)/R**2)
                -u*u/(r*R**2)-2*(log_upper(u/r)-u/R))
    lhs = dl*(F+first+P*(h+b*(y*W-e))/D**2)
    rhs = (1+A-r*H)*2*(P-r*log_lower(P/r))+(y+e)*b*P/D
    assert lhs-rhs <= actual/K
    return int(loss>0)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    rng = Random(5841)
    count = [0,0]
    for _ in range(1500):
        m = rng.randrange(3,9)
        j = rng.randrange(3,m+1)
        a = [Q(rng.randrange(1,17),100) for _ in range(m)]
        x = Q(rng.randrange(64,96),100)
        y = [x]*(j-1)+[x*Q(rng.randrange(89,100),100)]
        while len(y)<m:
            y.append(max(x*Q(85,100), y[-1]-x*Q(rng.randrange(4),100)))
        s = Seller(a,y)
        K = Q(91,20)
        if K*(1-x)<=s.d or sum(a[:j-1])>=1:
            continue
        count[check(s,K,j)] += 1
    assert min(count)>0
    print('PASS zero and positive covariance loss', *count)
