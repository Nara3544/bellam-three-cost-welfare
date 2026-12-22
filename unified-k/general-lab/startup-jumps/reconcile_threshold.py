#!/usr/bin/env python3
"""Reconcile pointwise threshold (.01628) vs band-level (r>=.005 passes).

Hypothesis: the Python pointwise test (refine_threshold.py) passes
box_x=0, box_w=0 to integral_verbose, omitting the WINDOW and
INITIAL_RATIO slope reductions that C++ prove() computes in its L<=U
block.  The C++ unresolved leaf has box_x=0.335, box_w=1.809,
box_mass=1.936 -- substantial values that significantly reduce the
integral upper bound.

This script replicates the integral test with the EXACT box coordinates
and box_mass/box_x/box_w extracted from the C++ debug run, then sweeps r
to find the corrected pointwise threshold.

Run: python3 -B reconcile_threshold.py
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


def optimize(beta, d, p, cap, lam):
    if not d or not cap or mu(beta, p) <= lam:
        return 0
    if cap < p and md(md(sd(beta), d), p - cap) > mu(su(mu(lam, p)), d + cap):
        v = du(mu(beta, d), d + cap) - dd(lam, p - cap)
        return mu(cap, max(0, v))
    t = max(0, su(mu(beta, p)) - sd(lam))
    return mu(mu(t, t), du(d, p + d))


def integral_test(p, P, k, K, r, R, l, L, beta, price, error, N,
                  box_mass, box_x, box_w):
    """Exact replica of C++ integral() with all box parameters."""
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


# Exact box from C++ debug output at the unresolved leaf:
# UNRESOLVED p=20969373267 k=430612371 r=0 L=388389314 bm=1935868610 bx=335350223 bw=1809295841
# DEEP p=20969373267 P=20969861837 k=430612371 K=430631494 r=0 R=2195 l=388389314 L=388408202
#   bm=1935868610 bx=335350223 bw=1809295841 beta=393353031 pr=870000000 er=80870000

LEAF_BOX = {
    "p": 20969373267, "P": 20969861837,
    "k": 430612371,   "K": 430631494,
    "l": 388389314,   "L": 388408202,
    "box_mass": 1935868610,
    "box_x": 335350223,
    "box_w": 1809295841,
    "beta": 393353031,
    "price": 870000000,
    "error": 80870000,
}


def test_at_r(r_val, R_val, N=2048, use_cpp_params=True):
    """Test the integral at a specific r using the exact C++ leaf box."""
    b = LEAF_BOX
    if use_cpp_params:
        box_mass, box_x, box_w = b["box_mass"], b["box_x"], b["box_w"]
    else:
        # Old Python pointwise test parameters
        box_mass, box_x, box_w = 12 * U // 10, 0, 0

    ok, total, rhs = integral_test(
        b["p"], b["P"], b["k"], b["K"],
        r_val, R_val,
        b["l"], b["L"],
        b["beta"], b["price"], b["error"], N,
        box_mass, box_x, box_w,
    )
    return ok, total, rhs


def main():
    print("=== Reconciliation: pointwise threshold with vs without C++ box params ===")
    print()
    print(f"Leaf box: p=[{LEAF_BOX['p']/U:.6f},{LEAF_BOX['P']/U:.6f}] "
          f"k=[{LEAF_BOX['k']/U:.6f},{LEAF_BOX['K']/U:.6f}] "
          f"L=[{LEAF_BOX['l']/U:.6f},{LEAF_BOX['L']/U:.6f}]")
    print(f"C++ params: box_mass={LEAF_BOX['box_mass']/U:.6f} "
          f"box_x={LEAF_BOX['box_x']/U:.6f} box_w={LEAF_BOX['box_w']/U:.6f}")
    print(f"Old Python: box_mass={12*U//10/U:.6f} box_x=0 box_w=0")
    print()

    # First, verify at r=0 with both parameter sets
    print("--- At r=0 ---")
    for label, use_cpp in [("C++ params", True), ("Old Python (bx=bw=0)", False)]:
        ok, total, rhs = test_at_r(0, 2195, N=2048, use_cpp_params=use_cpp)
        ratio = total / rhs if rhs > 0 else float("inf")
        print(f"  {label:26s}: ok={ok}  sum={total}  rhs={rhs}  ratio={ratio:.6f}")
    print()

    # Now sweep r with C++ params to find the corrected threshold
    print("--- r sweep with C++ box params (N=2048) ---")
    print(f"{'r':>12} {'sum/rhs':>12} {'pass':>6}")
    print("-" * 34)

    # Binary search for threshold with C++ params
    lo, hi = 0, 50_000_000
    for _ in range(20):
        mid = (lo + hi) // 2
        ok, total, rhs = test_at_r(mid, mid + 2195, N=2048, use_cpp_params=True)
        ratio = total / rhs if rhs > 0 else float("inf")
        print(f"{mid/U:>12.8f} {ratio:>12.8f} {str(ok):>6}")
        if ok:
            hi = mid
        else:
            lo = mid
    print()
    print(f"Corrected threshold r* ≈ {hi/U:.8f} (with C++ box params)")
    print(f"Original threshold r* ≈ 0.01628098 (without, bx=bw=0)")
    print()

    # Also sweep with old params for direct comparison
    print("--- r sweep with OLD Python params (bx=bw=0, N=2048) ---")
    print(f"{'r':>12} {'sum/rhs':>12} {'pass':>6}")
    print("-" * 34)
    lo, hi = 0, 50_000_000
    for _ in range(20):
        mid = (lo + hi) // 2
        ok, total, rhs = test_at_r(mid, mid + 2195, N=2048, use_cpp_params=False)
        ratio = total / rhs if rhs > 0 else float("inf")
        print(f"{mid/U:>12.8f} {ratio:>12.8f} {str(ok):>6}")
        if ok:
            hi = mid
        else:
            lo = mid
    print()
    print(f"Old-params threshold r* ≈ {hi/U:.8f}")


if __name__ == "__main__":
    main()
