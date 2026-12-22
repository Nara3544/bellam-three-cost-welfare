#!/usr/bin/env python3
"""Refine the r threshold and identify the achieving g at r=0.

The exploration in explore_r_direction.py shows the integral test fails at
r=0 (sum/rhs ~ 1.002) and passes for r >= ~0.05.  This script:

1. Binary-searches the exact threshold r* where the test transitions.
2. At r=0, identifies which quadrature cell achieves the supremum and what
   g value the optimize() function selects.
3. Checks whether that g is physically realizable under the startup-hole
   constraints of BRIDGE.md section 5.

Run: python3 -B refine_threshold.py
"""
from math import isqrt

U = 10**9
A = 4075 * U // 1000
SAFE = 10**7 * U


def up(x, y):
    return (x + y - 1) // y


def md(x, y):
    assert x >= 0 and y >= 0
    return x * y // U


def mu(x, y):
    assert x >= 0 and y >= 0
    return up(x * y, U)


def dd(x, y):
    assert x >= 0 and y > 0
    return x * U // y


def du(x, y):
    assert x >= 0 and y > 0
    return up(x * U, y)


def cu(x, n):
    assert x >= 0 and n > 0
    return (x + n - 1) // n


def sd(x):
    assert 0 <= x < SAFE
    if not x:
        return 0
    return isqrt(x * U)


def su(x):
    return sd(x) + 1


def el(x):
    assert 0 <= x <= 2 * U
    v = U
    for j in range(16, 0, -1):
        v = U + md(x, v) // j
    return v


def phi(x):
    assert 0 <= x <= 2 * U
    v = 2 * U
    for j in range(16, 1, -1):
        v = U + up(mu(x, v), j)
    return v


def logone(l):
    y = U + l
    b = U
    k = 0
    while y >= 2 * b:
        b *= 2
        k += 1
    w = du(y - b, y + b)
    v = mu(w, w)
    s = U // 16
    for j in range(19, 0, -2):
        s = up(U, j) + mu(v, s)
    return 2 * mu(w, s) + k * 693147181


def optimize_verbose(beta, d, p, cap, lam):
    """Return (value, g_achieving, case) from optimize()."""
    if not d or not cap or mu(beta, p) <= lam:
        return 0, 0, "zero"
    if cap < p and md(md(sd(beta), d), p - cap) > mu(su(mu(lam, p)), d + cap):
        v = du(mu(beta, d), d + cap) - dd(lam, p - cap)
        val = mu(cap, max(0, v))
        return val, cap, "endpoint"
    t = max(0, su(mu(beta, p)) - sd(lam))
    val = mu(mu(t, t), du(d, p + d))
    # The achieving g for the unrestricted maximum:
    # g* = p * (sqrt(beta*p) - sqrt(lam)) / (sqrt(beta*p) + sqrt(lam)) * ... 
    # Actually from STARTUP.md: max = d/(p+d) * (sqrt(beta*p)-sqrt(lam))_+^2
    # achieved at g where derivative vanishes.
    # d/dg [beta*d*g/(d+g) - lam*g/(p-g)] = 0
    # beta*d*d/(d+g)^2 = lam*p/(p-g)^2
    # sqrt(beta)*d/(d+g) = sqrt(lam*p)/(p-g)
    # sqrt(beta)*d*(p-g) = sqrt(lam*p)*(d+g)
    # g*(sqrt(beta)*d + sqrt(lam*p)) = sqrt(beta)*d*p - sqrt(lam*p)*d
    # g = d*(sqrt(beta)*p - sqrt(lam*p)) / (sqrt(beta)*d + sqrt(lam*p))
    sb = sd(beta)
    sl = sd(lam)
    num = md(d, max(0, md(sb, p) - md(sl, p)))
    den = md(sb, d) + md(sl, p)
    g_star = dd(num, den) if den > 0 else 0
    return val, min(g_star, cap), "interior"


def integral_verbose(p, P, k, K, r, R, l, L, beta, price, error, N,
                     box_mass, box_x, box_w):
    """Replicate integral() with per-cell diagnostics."""
    qhi = du(P, U + r)
    c = U + qhi
    del_ = du(mu(P, R), U + R)
    J = max(0, md(p, k) - L)
    massfloor = el(k)
    tail = md(dd(md(J, J), 214 * P), U + dd(2 * J, 321 * P))
    qlow = dd(p, U + R)
    if qlow > L + U // 100:
        for dcut in (100000000, 250000000, 500000000, 1000000000):
            xp = U + dd(md(P, k) + 4037000000 - dcut, U + P)
            wlog = dd(xp - U, xp + U)
            vlog = md(wlog, wlog)
            tlog = max(0, 2 * md(wlog, U + md(vlog, U // 3 + md(vlog, U // 5 + md(vlog, U // 7)))) - du(L, p))
            extra = md(p, md(tlog, tlog)) // 214
            candidate = max(tail, extra)
            limit = mu(xp, R + mu(U + du(U, qlow), du(mu(L, del_ + L), qlow - L) + candidate))
            if limit <= dcut and xp >= massfloor:
                massfloor = xp
                tail = candidate
                break
    base = md(price, massfloor)
    lm = md(base, U + dd(U, qhi))
    rhs = md(base, r + md(U + dd(U, qhi), tail)) - error + max(0, l - logone(l))
    cells = []
    total = 0
    for i in range(N):
        a = l * i // N
        b = l * (i + 1) // N
        top = cu(L * (i + 1), N)
        corr = U + du(mu(top, top), 2 * p)
        cap = del_ + cu(L * (2 * i + 1), 2 * N)
        v1 = cu(L * (N - i), N)
        v2 = cu(L * (N - i - 1), N)
        h1 = mu(v1, phi(min(K, du(v1, p))))
        h2 = mu(v2, phi(min(K, du(v2, p))))
        wt = dd(U + a, 2 * (U + cu(l * (i + 1), N)))
        h = h1 - md(h1 - h2, wt)
        lam = dd(md(lm, md(U + a, U + a)), corr)
        d_val = du(mu(c, h), U + md(qhi, dd(a, P + a)))
        value, g_star, case = optimize_verbose(beta, d_val, P, cap, lam)
        slope = du(mu(max(0, mu(P, K) - l - box_mass), U + R), p)
        spare = max(0, box_w - slope)
        slope -= md(dd(min(a, box_x), P), max(0, box_w - slope))
        if top < box_x and del_ + top > 0:
            cost = dd(md(box_x - top, box_x + top), 2 * mu(P, P))
            save = md(md(spare, max(0, dd(p, U + R) - top)), dd(cost, U + cost))
            slope -= dd(save, del_ + top)
        slope_val = mu(cap, max(0, slope - dd(lam, P)))
        value = min(value, slope_val)
        mult = du(mu(cu(L, N), corr), md(U + a, U + b))
        contrib = mu(mult, value)
        total += contrib
        cells.append({
            'i': i, 'a': a, 'b': b, 'cap': cap, 'd': d_val, 'lam': lam,
            'value': value, 'g_star': g_star, 'case': case,
            'mult': mult, 'contrib': contrib, 'slope_val': slope_val,
        })
    return total, rhs, cells, dict(qhi=qhi, c=c, del_=del_, J=J,
                                    massfloor=massfloor, tail=tail,
                                    base=base, lm=lm)


def prove_constraints(p, P, k, K, r, R, l, L, Slo, Shi):
    hi = (Shi - 1) * U
    lo = (Slo - 1) * U
    if md(p, U + k) > hi or mu(P, U + K) < lo:
        return None
    P = min(P, du(hi, U + k))
    p = max(p, dd(lo, U + K))
    if p > P:
        return None
    k = max(k, dd(U + dd(md(U + l, U + A), P), A))
    K = min(K, du(hi, p) - U)
    if k > K:
        return None
    if mu(A, K) <= U:
        return None
    L = min(L, du(mu(P, mu(A, K) - U), U + A) - U)
    if l > L:
        return None
    expk = el(k)
    gap = max(0, expk - U - k)
    if md(U + r, expk) + md(p, gap) > U + A:
        return None
    R = min(R, du(U + A - md(p, gap), expk) - U)
    if r > R:
        return None
    return p, P, k, K, r, R, l, L


def compute_beta(p, P, k, K, r, R, l, L):
    return du(mu(mu(K, P) - l, U + R), U + R + P)


P_LEAF = 20961800435
K_LEAF = 431128679
L_LEAF = 388398758


def test_at_r(r_val, N=2048):
    """Test the integral at a specific r with tight box on other coords."""
    Slo, Shi = 30, 32
    price = 87 * U // 100
    error = 8595 * (U // 100000)
    # Apply the Shi==32 error steps
    S_approx = md(P_LEAF, U + K_LEAF)
    if 4 * S_approx >= 118 * U:
        error = 80870000
    if 4 * S_approx >= 120 * U:
        error = 76090000
    if 4 * S_approx >= 121 * U:
        error = 72730000
    if 4 * S_approx >= 122 * U:
        error = 69180000
    if 4 * S_approx >= 123 * U:
        error = 65430000

    res = prove_constraints(P_LEAF, P_LEAF, K_LEAF, K_LEAF,
                            r_val, r_val, L_LEAF, L_LEAF, Slo, Shi)
    if res is None:
        return None
    p, P, k, K, r, R, l, L = res
    beta = compute_beta(p, P, k, K, r, R, l, L)
    low_mass = 12 * U // 10
    total, rhs, cells, info = integral_verbose(
        p, P, k, K, r, R, l, L, beta, price, error, N,
        low_mass, 0, 0)
    return total, rhs, cells, info, beta, error


def main():
    print("=== Refining the r threshold ===")
    print()

    # Binary search for the threshold
    lo, hi = 0, 50_000_000  # r in [0, 0.05]
    print(f"{'r':>12} {'sum/rhs':>12} {'pass':>6}")
    print("-" * 34)
    for _ in range(20):
        mid = (lo + hi) // 2
        result = test_at_r(mid, N=2048)
        if result is None:
            print(f"{mid/U:>12.8f} {'REJECTED':>12}")
            lo = mid
            continue
        total, rhs, cells, info, beta, error = result
        ratio = total / rhs if rhs > 0 else float('inf')
        passed = total < rhs
        print(f"{mid/U:>12.8f} {ratio:>12.8f} {str(passed):>6}")
        if passed:
            hi = mid
        else:
            lo = mid
    print()
    print(f"Threshold r* ≈ {hi/U:.8f} (passes above, fails below)")
    print()

    # Now examine r=0 in detail
    print("=== Detailed cell analysis at r=0 ===")
    result = test_at_r(0, N=2048)
    if result is None:
        print("REJECTED at r=0")
        return
    total, rhs, cells, info, beta, error = result
    print(f"total={total}  rhs={rhs}  ratio={total/rhs:.8f}")
    print(f"beta={beta/U:.8f}  error={error/U:.8f}")
    print(f"qhi={info['qhi']/U:.8f}  del={info['del_']/U:.8f}  J={info['J']/U:.8f}")
    print(f"massfloor={info['massfloor']/U:.8f}  tail={info['tail']/U:.8f}")
    print(f"base={info['base']/U:.8f}  lm={info['lm']/U:.8f}")
    print()

    # Find the top contributing cells
    cells_sorted = sorted(cells, key=lambda c: -c['contrib'])
    print("Top 10 contributing cells:")
    print(f"{'i':>6} {'s≈a/L':>10} {'cap':>10} {'g*':>10} {'case':>10} "
          f"{'value':>12} {'contrib':>12} {'cum%':>8}")
    print("-" * 90)
    cum = 0
    for c in cells_sorted[:10]:
        cum += c['contrib']
        s_approx = c['a'] / L_LEAF if L_LEAF > 0 else 0
        print(f"{c['i']:>6} {s_approx:>10.6f} {c['cap']/U:>10.6f} "
              f"{c['g_star']/U:>10.6f} {c['case']:>10} "
              f"{c['value']:>12} {c['contrib']:>12} {100*cum/total:>7.2f}%")
    print()

    # Analyze the achieving g pattern
    print("=== Achieving g pattern (first 20 cells) ===")
    print(f"{'i':>6} {'s_lower':>10} {'s_upper':>10} {'cap':>10} {'g*':>10} "
          f"{'g*/cap':>8} {'case':>10}")
    print("-" * 70)
    for c in cells[:20]:
        ratio_gc = c['g_star'] / c['cap'] if c['cap'] > 0 else 0
        print(f"{c['i']:>6} {c['a']/U:>10.6f} {c['b']/U:>10.6f} "
              f"{c['cap']/U:>10.6f} {c['g_star']/U:>10.6f} "
              f"{ratio_gc:>8.4f} {c['case']:>10}")
    print()

    # Key question: is the achieving g physically realizable?
    # At r=0, the constraint is g(1+s) <= s (from BRIDGE.md eq 5: g <= p-q+s
    # with q=p at r=0).  The cap in the code is del + L*(2i+1)/(2N).
    # At r=0, R=0, so del=0, and cap = L*(2i+1)/(2N) ≈ L*i/N ≈ s_mid.
    # The true constraint is g <= s (where s is the position in the cell).
    # So cap ≈ s_mid is approximately the true bound.  The achieving g*
    # from optimize() may exceed the true physical bound g <= s.
    print("=== Physical realizability check ===")
    print("At r=0: q=p, so BRIDGE.md eq(5) gives g(1+s) <= p-q+s = s.")
    print("The code's cap = del + L*(2i+1)/(2N).  At r=R=0, del=0.")
    print("cap ≈ L*(2i+1)/(2N) ≈ s_mid (midpoint of cell i).")
    print("True bound: g <= s for s in [a,b] = [l*i/N, l*(i+1)/N].")
    print()
    print(f"{'i':>6} {'cap':>10} {'s_lower':>10} {'s_upper':>10} "
          f"{'g*':>10} {'g*>s_up?':>10}")
    print("-" * 60)
    for c in cells[:20]:
        exceeds = "YES" if c['g_star'] > c['b'] else "no"
        print(f"{c['i']:>6} {c['cap']/U:>10.6f} {c['a']/U:>10.6f} "
              f"{c['b']/U:>10.6f} {c['g_star']/U:>10.6f} {exceeds:>10}")


if __name__ == "__main__":
    main()
