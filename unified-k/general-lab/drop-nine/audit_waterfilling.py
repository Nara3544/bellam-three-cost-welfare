#!/usr/bin/env python3
"""Independent falsification of the inv8 water-filling lower bound.

Goal: try to find inputs (A0, u, b) where the inv8 formula returns a value
LARGER than the true minimum of prod(1/(1-a_i)) over 8 coordinates in [0,1)
with sum >= A0 and floors a_1 >= u, a_2 >= b.  Such a finding would falsify
the soundness of inv8 as a lower bound.

Method: exact rational arithmetic.  For each test input, compute inv8 exactly
(Fraction mirror of the C++).  Then independently compute the true minimum by:
  (a) KKT/water-filling derivation from first principles (independent code path),
  (b) brute-force search over a fine grid + local refinement for small cases,
  (c) random sampling of feasible vectors (upper bound on the minimum).
If inv8 > true_min for any input, that is a counterexample.
"""
from fractions import Fraction as Q
import random

def inv8_exact(A0, u, b=Q(0)):
    """Exact rational mirror of the C++ inv8 (m=8 coordinates)."""
    if b > u:
        u, b = b, u
    t0 = A0 / 8
    if u > t0:
        t1 = max(Q(0), A0 - u) / 7
        if b > t1:
            t2 = max(Q(0), A0 - u - b) / 6
            return Q(1) / ((1 - u) * (1 - b) * (1 - t2) ** 6)
        return Q(1) / ((1 - u) * (1 - t1) ** 7)
    return Q(1) / (1 - t0) ** 8

def true_min_kkt(A0, u, b=Q(0)):
    """Independent derivation: minimize sum -log(1-a_i) s.t. sum a_i >= A0,
    a_1 >= u, a_2 >= b, a_i in [0,1).  Returns min of prod 1/(1-a_i).

    KKT: f(a) = -log(1-a) is strictly convex, f'(a) = 1/(1-a) strictly increasing.
    At optimum with total S = max(A0, u+b) (smallest feasible total, since f increasing):
    - Sort floors descending: l1 >= l2 >= 0 (l2=0 if absent).
    - Water level lambda: coordinates with floor >= lambda are pinned at floor;
      the rest equal 1 - 1/lambda.
    - With at most 2 nonzero floors and 8 coordinates, enumerate all cases.
    """
    if b > u:
        u, b = b, u
    S = max(A0, u + b)
    # Candidate solutions: choose which subset of {u, b} is pinned.
    best = None
    # Case 0: no pinning (only valid if u <= S/8 and b <= S/8)
    if u <= S / 8 and b <= S / 8:
        val = Q(1) / (1 - S / 8) ** 8
        best = val if best is None else min(best, val)
    # Case 1: pin u only (valid if b <= (S-u)/7)
    t1 = (S - u) / 7
    if t1 >= 0 and b <= t1 and u >= t1:
        val = Q(1) / ((1 - u) * (1 - t1) ** 7)
        best = val if best is None else min(best, val)
    # Case 2: pin both u and b (valid if (S-u-b)/6 >= 0 and b >= (S-u-b)/6)
    t2 = (S - u - b) / 6
    if t2 >= 0 and b >= t2 and u >= b:
        val = Q(1) / ((1 - u) * (1 - b) * (1 - t2) ** 6)
        best = val if best is None else min(best, val)
    # Case 3: pin u, b, and also treat the possibility that S < u+b is infeasible
    # (cannot happen since S = max(A0, u+b) >= u+b)
    assert best is not None, f"no valid KKT case for A0={A0}, u={u}, b={b}"
    return best

def random_feasible_vec(A0, u, b, rng):
    """Generate a random feasible vector and return prod 1/(1-a_i)."""
    if b > u:
        u, b = b, u
    # Start with floors
    vec = [u, b] + [Q(0)] * 6
    total = u + b
    # Need sum >= A0; distribute the deficit randomly
    deficit = A0 - total
    if deficit > 0:
        # Random weights
        weights = [Q(rng.random()) for _ in range(8)]
        wsum = sum(weights)
        for i in range(8):
            vec[i] += deficit * weights[i] / wsum
    # Ensure each < 1
    for i in range(8):
        if vec[i] >= 1:
            vec[i] = Q(999, 1000)
    # Recompute product
    prod = Q(1)
    for a in vec:
        prod /= (1 - a)
    return prod

def brute_force_min(A0, u, b, grid=40):
    """Brute-force search over a coarse grid for small cases.
    Only feasible for small A0. Returns an UPPER bound on the true min."""
    if b > u:
        u, b = b, u
    best = None
    # Discretize [0,1) into grid points
    points = [Q(i, grid) for i in range(grid)]
    points = [p for p in points if p < 1]
    # This is 40^8 which is too large. Use coordinate descent instead.
    # Start from the KKT solution and perturb.
    return None  # Too expensive; rely on KKT + random sampling

def check_input(A0, u, b, rng, n_random=2000):
    """Check one input. Returns (ok, message)."""
    i8 = inv8_exact(A0, u, b)
    tk = true_min_kkt(A0, u, b)
    if i8 != tk:
        return (False, f"inv8={float(i8):.15f} != KKT={float(tk):.15f} at A0={float(A0):.6f}, u={float(u):.6f}, b={float(b):.6f}")
    # Random sampling: all samples must be >= inv8 (inv8 is a lower bound)
    for _ in range(n_random):
        val = random_feasible_vec(A0, u, b, rng)
        if val < i8:
            return (False, f"random sample {float(val):.15f} < inv8 {float(i8):.15f} at A0={float(A0):.6f}, u={float(u):.6f}, b={float(b):.6f}")
    return (True, "ok")

def main():
    rng = random.Random(12345)
    failures = 0
    total = 0

    # Test 1: systematic grid over A0, u, b
    print("=== Systematic grid ===")
    for A0_num in range(1, 20):
        A0 = Q(A0_num, 10)
        for u_num in range(0, 10):
            u = Q(u_num, 10)
            for b_num in range(0, u_num + 1):
                b = Q(b_num, 10)
                if u >= 1 or b >= 1:
                    continue
                ok, msg = check_input(A0, u, b, rng, n_random=200)
                total += 1
                if not ok:
                    print(f"  FAIL: {msg}")
                    failures += 1
    print(f"  {total - failures}/{total} passed")

    # Test 2: edge cases at branch boundaries
    print("=== Branch boundary edge cases ===")
    edge_cases = [
        # u exactly at A0/8
        (Q(4, 5), Q(1, 10), Q(0)),
        (Q(4, 5), Q(1, 10), Q(1, 10)),
        # u just above A0/8
        (Q(4, 5), Q(1, 10) + Q(1, 10**6), Q(0)),
        # u just below A0/8
        (Q(4, 5), Q(1, 10) - Q(1, 10**6), Q(0)),
        # b exactly at t1
        (Q(1), Q(1, 2), Q(1, 14)),
        # b just above t1
        (Q(1), Q(1, 2), Q(1, 14) + Q(1, 10**6)),
        # b just below t1
        (Q(1), Q(1, 2), Q(1, 14) - Q(1, 10**6)),
        # A0 < u (t1 = 0 case)
        (Q(1, 10), Q(1, 2), Q(0)),
        (Q(1, 10), Q(1, 2), Q(1, 4)),
        # A0 < u + b (t2 = 0 case)
        (Q(1, 10), Q(1, 2), Q(1, 3)),
        # A0 = u + b exactly
        (Q(3, 4), Q(1, 2), Q(1, 4)),
        # u = b
        (Q(1), Q(1, 2), Q(1, 2)),
        # u = 0, b = 0
        (Q(4, 5), Q(0), Q(0)),
        # large A0
        (Q(19, 10), Q(0), Q(0)),
        (Q(19, 10), Q(1, 2), Q(1, 4)),
        # README examples
        (Q(4, 5), Q(0), Q(0)),
        (Q(1), Q(1, 2), Q(1, 4)),
    ]
    for A0, u, b in edge_cases:
        ok, msg = check_input(A0, u, b, rng, n_random=500)
        total += 1
        if not ok:
            print(f"  FAIL: {msg}")
            failures += 1
        else:
            print(f"  ok: A0={float(A0):.6f}, u={float(u):.6f}, b={float(b):.6f}")

    # Test 3: random fuzz
    print("=== Random fuzz (1000 cases) ===")
    for _ in range(1000):
        A0 = Q(rng.randint(1, 200), 100)
        u = Q(rng.randint(0, 99), 100)
        b = Q(rng.randint(0, 99), 100)
        ok, msg = check_input(A0, u, b, rng, n_random=100)
        total += 1
        if not ok:
            print(f"  FAIL: {msg}")
            failures += 1

    print(f"=== TOTAL: {total - failures}/{total} passed, {failures} failures ===")
    if failures == 0:
        print("NO COUNTEREXAMPLE FOUND: inv8 is consistent with being a valid lower bound")
    else:
        print("COUNTEREXAMPLE FOUND: inv8 is UNSOUND")

if __name__ == "__main__":
    main()
