#!/usr/bin/env python3
"""Explore the [30,32] leaf obstruction in the r direction.

The unresolved leaf is at (p,k,r,l) = (20961800435, 431128679, 0, 388398758)/1e9.
This script replicates the integral test from the generated verify_98 C++ source
in exact Python fixed-point arithmetic, then varies r to find whether a positive
lower bound on r excludes the leaf.

Key question: is r=0 physical under the startup hole hypothesis?

From BRIDGE.md section 5: r = p/q - 1 where p = P(1) and q = P_0(1).
The startup hole [1,d) has P > P_0 throughout, and P is constant on the hole
with right contact d, so p = P(1) = P(d) = P_0(d) > P_0(1) = q.
Therefore r > 0 strictly for any actual startup hole.  r=0 would mean
P(1) = P_0(1), i.e. level 1 is a contact, contradicting L = d-1 > 0.

Run: python3 -B explore_r_direction.py
"""
from math import isqrt
import sys

U = 10**9
A = 4075 * U // 1000          # cap 4.075 (verify_98.py)
SAFE = 10**7 * U


def up(x, y):
    return (x + y - 1) // y


def md(x, y):
    assert x >= 0 and y >= 0
    v = x * y // U
    assert 0 <= v < SAFE
    return v


def mu(x, y):
    assert x >= 0 and y >= 0
    v = up(x * y, U)
    assert 0 <= v < SAFE
    return v


def dd(x, y):
    assert x >= 0 and y > 0
    v = x * U // y
    assert 0 <= v < SAFE
    return v


def du(x, y):
    assert x >= 0 and y > 0
    v = up(x * U, y)
    assert 0 <= v < SAFE
    return v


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


def optimize(beta, d, p, cap, lam):
    if not d or not cap or mu(beta, p) <= lam:
        return 0
    if cap < p and md(md(sd(beta), d), p - cap) > mu(su(mu(lam, p)), d + cap):
        v = du(mu(beta, d), d + cap) - dd(lam, p - cap)
        return mu(cap, max(0, v))
    t = max(0, su(mu(beta, p)) - sd(lam))
    return mu(mu(t, t), du(d, p + d))


# ---------------------------------------------------------------------------
# Leaf coordinates (scaled by 1e9).  The unresolved message prints lower
# bounds; we take a tight box around the leaf by setting upper bounds equal
# to lower bounds plus a small spread, then also test the exact point.
# ---------------------------------------------------------------------------

P_LEAF = 20961800435
K_LEAF = 431128679
L_LEAF = 388398758   # this is l (lower bound on L) from the unresolved message


def integral_test(p, P, k, K, r, R, l, L, beta, price, error, N,
                  box_mass, box_x, box_w, low_mass):
    """Replicate the generated integral() from verify_98's C++ source."""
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
    if rhs <= 0:
        return False, 0, rhs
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
        assert h1 >= h2
        wt = dd(U + a, 2 * (U + cu(l * (i + 1), N)))
        h = h1 - md(h1 - h2, wt)
        lam = dd(md(lm, md(U + a, U + a)), corr)
        value = optimize(beta, du(mu(c, h), U + md(qhi, dd(a, P + a))), P, cap, lam)
        slope = du(mu(max(0, mu(P, K) - l - box_mass), U + R), p)
        spare = max(0, box_w - slope)
        slope -= md(dd(min(a, box_x), P), max(0, box_w - slope))
        if top < box_x and del_ + top > 0:
            cost = dd(md(box_x - top, box_x + top), 2 * mu(P, P))
            save = md(md(spare, max(0, dd(p, U + R) - top)), dd(cost, U + cost))
            slope -= dd(save, del_ + top)
        value = min(value, mu(cap, max(0, slope - dd(lam, P))))
        mult = du(mu(cu(L, N), corr), md(U + a, U + b))
        total += mu(mult, value)
        if total >= rhs:
            return False, total, rhs
    return total < rhs, total, rhs


def compute_beta(p, P, k, K, r, R, l, L):
    """The beta upper bound from prove()."""
    return du(mu(mu(K, P) - l, U + R), U + R + P)


def prove_constraints(p, P, k, K, r, R, l, L, Slo, Shi):
    """Apply the prove() domain constraints; return refined box or None."""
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


def main():
    Slo, Shi = 30, 32
    # Band [30,32]: price=87*U/100 (from main's u.price assignment for Shi==32),
    # error adjusted by the Shi==32 steps in prove().
    price = 87 * U // 100
    error = 8595 * (U // 100000)   # u.error += 8595*(U/100000) for Shi==32

    print("=== Leaf exploration: [30,32] band, cap A=4.075 ===")
    print(f"Leaf: p={P_LEAF}/1e9={P_LEAF/U:.6f}  k={K_LEAF}/1e9={K_LEAF/U:.6f}  "
          f"l={L_LEAF}/1e9={L_LEAF/U:.6f}")
    print(f"Band price={price/U:.4f}  base error={error/U:.6f}")
    print()

    # First, understand the box at the leaf.  The unresolved message prints
    # lower bounds.  We need to guess reasonable upper bounds.  Let us start
    # with a tight box and expand.
    #
    # From the depth-72 replay, the box has been subdivided ~72 times.
    # We take upper bounds slightly above lower bounds.

    print("--- Step 1: Apply prove() domain constraints at the leaf ---")
    # Start with a box centered near the leaf
    p0, P0 = P_LEAF, P_LEAF + 1000
    k0, K0 = K_LEAF, K_LEAF + 1000
    r0, R0 = 0, 100000000  # r in [0, 0.1]
    l0, L0 = L_LEAF, L_LEAF + 1000

    result = prove_constraints(p0, P0, k0, K0, r0, R0, l0, L0, Slo, Shi)
    if result is None:
        print("Domain constraints reject the initial box (unexpected)")
        return
    p, P, k, K, r, R, l, L = result
    print(f"After constraints: p=[{p/U:.6f},{P/U:.6f}] k=[{k/U:.6f},{K/U:.6f}]")
    print(f"                   r=[{r/U:.6f},{R/U:.6f}] L=[{l/U:.6f},{L/U:.6f}]")
    print(f"S = 1+p(1+k) in [{1 + p/U*(1+k/U):.4f},{1 + P/U*(1+K/U):.4f}]")
    print()

    # Compute beta
    beta = compute_beta(p, P, k, K, r, R, l, L)
    print(f"beta = {beta/U:.6f}")
    base_price = dd(U + dd(md(p, k), U + p), A)
    print(f"base price = {base_price/U:.6f}")
    print()

    # Now vary r and see when the integral test passes.
    # We fix the other coordinates at their leaf values (tight box).
    print("--- Step 2: Vary r, tight box on other coordinates ---")
    print(f"{'r':>10} {'R':>10} {'integral(N=64)':>16} {'sum/rhs':>12} {'integral(2048)':>16} {'sum/rhs':>12}")
    print("-" * 80)

    for r_val in [0, 10**6, 10**7, 5*10**7, 10**8, 2*10**8, 5*10**8, 10**9]:
        # Tight box: lower = upper = leaf value for p,k,l; vary r
        pp, PP = P_LEAF, P_LEAF
        kk, KK = K_LEAF, K_LEAF
        ll, LL = L_LEAF, L_LEAF
        rr, RR = r_val, r_val

        # Apply domain constraints
        res = prove_constraints(pp, PP, kk, KK, rr, RR, ll, LL, Slo, Shi)
        if res is None:
            print(f"{r_val/U:>10.6f} {'REJECTED by domain':>26}")
            continue
        pp, PP, kk, KK, rr, RR, ll, LL = res

        beta = compute_beta(pp, PP, kk, KK, rr, RR, ll, LL)

        # For the integral we need box_mass, box_x, box_w from the prove()
        # precomputation.  At a tight leaf these come from the L<=U block.
        # We approximate them as 0 for a first pass (the generated code sets
        # box_mass=low_mass, box_x=box_w=0 before the L<=U block, then updates).
        low_mass = 142 * U // 100  # for Slo in [24,30); for [30,32] it is 12*U/10
        low_mass = 12 * U // 10    # Slo=30 is not < 30, so low_mass = 12*U/10

        ok64, sum64, rhs64 = integral_test(
            pp, PP, kk, KK, rr, RR, ll, LL, beta, price, error, 64,
            low_mass, 0, 0, low_mass)
        ok2048, sum2048, rhs2048 = integral_test(
            pp, PP, kk, KK, rr, RR, ll, LL, beta, price, error, 2048,
            low_mass, 0, 0, low_mass)

        ratio64 = sum64 / rhs64 if rhs64 > 0 else float('inf')
        ratio2048 = sum2048 / rhs2048 if rhs2048 > 0 else float('inf')
        print(f"{rr/U:>10.6f} {RR/U:>10.6f} {str(ok64):>16} {ratio64:>12.6f} "
              f"{str(ok2048):>16} {ratio2048:>12.6f}")

    print()
    print("--- Step 3: At r=0, vary the box spread to understand sensitivity ---")
    for spread in [0, 100, 1000, 10000, 100000, 1000000]:
        pp, PP = P_LEAF, P_LEAF + spread
        kk, KK = K_LEAF, K_LEAF + spread
        rr, RR = 0, spread
        ll, LL = L_LEAF, L_LEAF + spread
        res = prove_constraints(pp, PP, kk, KK, rr, RR, ll, LL, Slo, Shi)
        if res is None:
            print(f"spread={spread/U:.8f}: REJECTED by domain")
            continue
        pp, PP, kk, KK, rr, RR, ll, LL = res
        beta = compute_beta(pp, PP, kk, KK, rr, RR, ll, LL)
        low_mass = 12 * U // 10
        ok, total, rhs = integral_test(
            pp, PP, kk, KK, rr, RR, ll, LL, beta, price, error, 2048,
            low_mass, 0, 0, low_mass)
        ratio = total / rhs if rhs > 0 else float('inf')
        print(f"spread={spread/U:.8f}: ok={ok}  sum={total}  rhs={rhs}  ratio={ratio:.6f}")


if __name__ == "__main__":
    main()
