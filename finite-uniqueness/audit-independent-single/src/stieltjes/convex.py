"""Exact computations for COMPARISON.md. Run from the package root with python3 -B."""
from fractions import Fraction as Q
from math import prod, factorial
from random import Random
from check import Jet, measure, actual, ratio


def exponential(x, deg=21):
    """Return lower and upper bounds on exp(-x)."""
    e = Q(1)
    u = Q(1)
    for k in range(1, deg+1):
        u = u*x/k
        e += u
    assert 0 <= x < deg+2
    extra = u*x/(deg+1)/(1-x/(deg+2))
    return 1/(e+extra), 1/e


def grid():
    def p(t):
        return sum(t**i/(i+2) for i in range(5))
    c = Q(11,10)
    upper = []
    for j in range(32):
        h, k = Q(j,100), Q(j+1,100)
        upper.append((c-h*h*p(h))*(p(k)+k**5/(7*(1-k))))
    assert max(upper) < Q(2,3)
    assert sum(c**i/factorial(i) for i in range(6)) > 3
    assert exponential(c,8)[0] > Q(33,100)
    print("PASS (S41) tiles",len(upper),"max tile",upper.index(max(upper)),
          "max upper", max(upper))


def hinge(a, mu, t):
    # integral (t-x)_+ d rho_A = At+1-A+(A-t-1) exp(-t)
    A = sum(a)
    d = sum((t-x)*p for x,(p,g) in mu.items() if x<t)-A*t-1+A
    return sorted(d+(1+t-A)*e for e in exponential(t))


def failure():
    a = [Q(99,100)]*5
    t = Q(99,50)
    lower, upper = hinge(a,measure(a),t)
    assert upper < -Q(15,1000)
    print("PASS counterexample (S34) unrestricted widths .99 x 5, t=1.98,",
          "interval in units 1e-12",lower*10**12//1,-(-upper*10**12//1))


def operator(b,h,u):
    v = Jet(u,Q(1))
    s = h+(1-b)*(1-h)*v
    z = h-b*(1-h)*v
    assert 0<=z.x<=s.x<=1
    f = s*s-b*v/(1+b*v)*z*z
    result = f.x+(1-u)*f.d
    d = (1-b+2*b*u)/(1+b*u)**2
    assert result == d-(1-h)**2*((1-2*b)*(1-u)**2+b)
    assert result >= (1-b)**2*(2*u-u*u)


def compare(a):
    b, tail = a[0],a[1:]
    A,Y = sum(a),sum(tail)
    P = prod(1-t for t in a)
    assert A<=1 or P>=exponential(Q(11,10))[1]
    u = measure(a)
    v = measure(tail)
    w = {x:t for x,(t,g) in u.items()}
    for y,(p,g) in v.items():
        w[b+y] -= (1-b)*p
        if Y>1 and y>0:
            assert w[b+y] >= b*b*p/5
    assert min(w.values())>=0 and w[0]==b and sum(w.values())==b+b*Y
    assert sum(t*x for x,t in w.items())==b*b*Y
    assert sum((b-x)*t for x,t in w.items() if 0<x<b)==sum((x-b)*t for x,t in w.items() if x>b)
    # Concavity on the intervals between successive atoms.
    mass = moment = Q(0)
    for x in sorted(u)+[A]:
        if x>0:
            h = x*mass-moment-A*x-1+A
            assert all(h+(1+x-A)*e>0 for e in exponential(x))
        if x<A:
            p = u[x][0]
            mass += p
            moment += p*x
    if a==sorted(a) and max(a)<=Q(8,25) and P>=exponential(Q(11,10))[1]:
        for i in range(1,len(a)):
            X = sum(a[:i])+a[i]*Q(2,3)
            assert ratio(a,X)<1/exponential(X)[1]-1-X
    for r in (Q(1,1000),Q(7,9),Q(11)):
        g = actual(a,Q(1),r)[1]
        z = r+b
        m0,g0 = actual(tail,Q(1),z)
        assert g==g0+b*(1+Y-z*(m0-1))
    return len(v),len(u)


def main():
    if not __debug__:
        raise RuntimeError("assertions required")
    grid()
    failure()
    rng = Random(4220771)
    for i in range(500):
        b = Q(rng.randrange(1,100),100)
        u = Q(rng.randrange(41),40)
        p = Q(rng.randrange(101),100)
        h = (b*u+p)/(1+b*u)
        operator(b,h,u)
    print("PASS operator (S38) tests",500)
    systems = []
    for n in range(1,8):
        for i in range(6):
            w = [rng.randrange(1,101) for _ in range(n)]
            if i%2:
                w.sort()
            systems.append([Q(x,sum(w)+rng.randrange(1,25)) for x in w])
    systems.extend([[Q(1,1000)]+[Q(1001,1000*n)]*n for n in (7,8,9)])
    systems.extend([[Q(3,500), Q(8,100)]+[Q(93,700)]*7,
                    [Q(1,1000),Q(17,100)]+[Q(84,700)]*7])
    records = [compare(a) for a in systems]
    print("PASS comparisons (S34),(S36),(S37),(S40) systems",len(systems),
          "of which Y>1",sum(sum(a[1:])>1 for a in systems),
          "inherited atoms",sum(k for k,n in records),
          "hinge endpoints excluding zero",sum(n for k,n in records),
          "gain recursions",3*len(systems))


if __name__=='__main__':
    main()

