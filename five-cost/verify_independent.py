"""Independent exact reconstruction for five seller costs via directional bids.

Only the five trial parameters are inputs. This script uses no formula for the
trial buyer's thresholds, support, masses, reported payoff, or loss. It finds
each downward correction from jumps in actual reserve welfare.
"""

from fractions import Fraction as R


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


x = R(901996502713, 10**12)
a = [R(n, 10**12) for n in
     (87341320220, 112671202115, 129072804143, 141769916827)]
p = R(1)
rev = [p]
for alpha in reversed(a):
    p *= 1 - alpha
    rev.append(p)
cdf = rev[::-1]
cost = [R(0)] + [1 - x * p / t for t in cdf[1:]]
mass = [cdf[0]] + [q - t for t, q in zip(cdf, cdf[1:])]
check(all(w > 0 for w in mass) and sum(mass) == 1, "seller masses")
check(cost == sorted(set(cost)) and cost[-1] < 1, "seller support")
mu = sum(c*u for c, u in zip(cost, mass))


def gains(v, n):
    """Gains when the n cheapest seller costs trade."""
    return sum(mass[j]*(v - cost[j]) for j in range(n))


def first(v):
    return sum(u*max(v, c) for c, u in zip(cost, mass))


def response(v, t, side):
    """Welfare at reserve t + side*epsilon, with infinitesimal epsilon>0.

    An action record is (profit constant, profit epsilon coefficient, -count).
    The opt-out action has count zero. More accepted costs means strictly
    larger acceptance, so max lexicographic gives exactly adverse ties.
    """
    check(side in (-1, 0, 1) and (t, side) >= (0, 0), "invalid reserve")
    actions = [(0, 0, 0)]
    n = 0
    for j, c in enumerate(cost):
        if (c, 0) >= (t, side):
            actions.append(((v - c)*cdf[j], 0, -(j + 1)))
        if (c, 0) <= (t, side):
            n += 1
    actions.append(((v - t)*cdf[n-1], -side*cdf[n-1], -n))
    return mu + gains(v, -max(actions)[2])


def cuts(v):
    """All changes to feasible actions, acceptance, or profit order."""
    out = set(cost) | {v}
    for j, upper in enumerate(cost[1:]):
        for i in range(j+1, len(cost)):
            t = v - (v-cost[i])*cdf[i]/cdf[j]
            if cost[j] < t < upper:
                out.add(t)
    return out


# The root is the only prescribed buyer. For this instance each jump at t<v
# in the open-buyer welfare is upward. A buyer located at t has an opposite
# jump there. Infer its unnormalized weight from that jump by direct division.
m = {R(1): R(1)}
processed = set()
events = set()
while set(m) - processed:
    v = max(set(m) - processed)
    processed.add(v)
    events.update(cuts(v))
    for t in sorted(t for t in cuts(v) if 0 < t < v):
        up = response(v,t,1) - response(v,t,-1)
        check(up >= 0, "unexpected downward jump while open")
        if not up:
            continue
        down = response(t,t,-1) - response(t,t,1)
        check(down > 0 and t not in processed, "noncausal cancellation")
        m[t] = m.get(t, 0) + m[v]*up/down
    check(len(m) <= 9, "more than nine buyer values")

check(len(m) == 9 and len(events) == 11, "support/event counts")
normalizer = sum(m.values())
buyer = {v: w/normalizer for v, w in m.items()}
check(min(buyer.values()) > 0 and sum(buyer.values()) == 1, "buyer law")
fb = sum(buyer[v]*first(v) for v in buyer)
check(fb > 0, "benchmark")


def welfare(t, side):
    return sum(w*response(v, t, side) for v, w in buyer.items())


points = sorted(events)
check(points[0] == 0 and points[-1] == 1, "event endpoints")
best = welfare(0,0)
for t, u in zip(points, points[1:]):
    check(welfare(t,1) == welfare(u,-1) == best, "nonflat open cell")
tail = welfare(points[-1],1)
check(tail == mu < best, "tail")
for t in points:
    check(welfare(t,0) <= best, "profitable endpoint")
    if 0 < t < 1 and t in buyer:
        check(best - welfare(t,0) == buyer[t]*(first(t)-mu),
              "incorrect simultaneous shutdown and tie")
check(welfare(R(1),0) == tail, "root shutdown")
ratio = best/fb
lo = R(83065234636779748595, 10**20)
hi = R(83065234636779748596, 10**20)
check(lo < ratio < hi and (hi-ratio)*10**26 > 888204, "witness bound")
print("PASS: 5 seller, 9 buyer, 11 endpoints, 10 open cells and one tail")
print("floor(10^30 * maximum ratio) =", (ratio*10**30)//1)
print("floor(10^26 * upper margin) =", ((hi-ratio)*10**26)//1)
