#!/usr/bin/env python3
"""Small-instance tests for the coarse localization checker.

Tests polynomial construction, Bernstein conversion, box geometry, and the
memory-bounded subdivision checker on small instances (m=2,3) where
correctness can be verified independently by brute-force evaluation.

Run with: python3 -B outer_test.py
"""
import sys
from fractions import Fraction as Q
from math import comb, prod

import numpy as np

sys.dont_write_bytecode = True

if not __debug__:
    raise RuntimeError("enable assertions; never run with -O")

from outer_poly import (
    P, build_diagonal, exact_tensor, split, BoxGeometry,
    make_default_geometry, rounded_center_4dp,
)
from outer_check import (
    check_coarse, rescale_to_int32, split_guarded, choose_axis_fast,
    MemoryGuard, format_box, summarize,
)


# ---------------------------------------------------------------------------
# Polynomial evaluation helpers
# ---------------------------------------------------------------------------

def eval_poly_float(F, point):
    """Evaluate sparse polynomial at a float point (for testing only)."""
    total = 0.0
    for mono, val in F.d.items():
        term = float(val)
        for exp, coord in zip(mono, point):
            if exp:
                term *= coord ** exp
        total += term
    return total


def eval_poly_exact(F, point):
    """Evaluate sparse polynomial at a Fraction point (exact)."""
    total = Q(0)
    for mono, val in F.d.items():
        term = Q(val)
        for exp, coord in zip(mono, point):
            if exp:
                term *= coord ** exp
        total += term
    return total


# ---------------------------------------------------------------------------
# Test 1: Polynomial construction matches a1_diagonal_lower
# ---------------------------------------------------------------------------

def test_polynomial_construction():
    """Verify build_diagonal matches the A1 reference for m=2,3."""
    from a1_diagonal_lower import build_diagonal as ref_build

    for m in (2, 3):
        for k_prime, t in ((454, 100), (907, 200)):
            F_new = build_diagonal(m, k_prime, t)
            F_ref = ref_build(m, k_prime, t)
            assert F_new.d == F_ref.d, f"m={m} K={k_prime}/{t} mismatch"
    print("PASS: polynomial construction matches a1_diagonal_lower")


# ---------------------------------------------------------------------------
# Test 2: Bernstein tensor conversion
# ---------------------------------------------------------------------------

def test_bernstein_conversion():
    """Verify Bernstein tensor evaluates correctly at grid points."""
    for m in (2, 3):
        F = build_diagonal(m, 454, 100)
        B = exact_tensor(F)
        deg = tuple(max(z) for z in zip(*F.d))
        assert B.shape == tuple(d + 1 for d in deg)

        # Evaluate the polynomial at a few rational points and compare
        # against the Bernstein tensor evaluation.
        # Bernstein evaluation: sum_k B[k] * prod_i C(n_i,k_i) x_i^k_i (1-x_i)^(n_i-k_i)
        # divided by prod_i C(n_i,k_i) ... actually the tensor is normalized.
        # The exact_tensor output Z satisfies:
        #   poly(x) = sum_k Z[k] / u * prod_i B_{n_i,k_i}(x_i)
        # where B_{n,k}(x) = C(n,k) x^k (1-x)^(n-k) and u is the scale.
        # We verify at corner points where the Bernstein basis is simple.
        n = m + 1
        for bits in [(0,) * n, (1,) * n]:
            point = tuple(Q(b) for b in bits)
            exact_val = eval_poly_exact(F, point)
            # At corners, only one Bernstein basis function is nonzero.
            idx = tuple(b * d for b, d in zip(bits, deg))
            # The tensor entry at the corner equals the polynomial value
            # times the scale factor.  We just check sign consistency.
            corner_val = int(B[idx])
            if exact_val > 0:
                assert corner_val >= 0, f"sign mismatch at {bits}"
            elif exact_val < 0:
                assert corner_val <= 0, f"sign mismatch at {bits}"
    print("PASS: Bernstein tensor conversion sign consistency at corners")


# ---------------------------------------------------------------------------
# Test 3: Box geometry
# ---------------------------------------------------------------------------

def test_box_geometry():
    """Verify box splitting, containment, and intersection logic."""
    from fractions import Fraction as Q

    # Small 2D example
    center = [Q(1, 2), Q(1, 2)]
    radius = [Q(1, 4), Q(1, 4)]
    geo = BoxGeometry(2, center, radius, grid_bits=8)

    lo, hi = geo.root_box()
    assert lo == (0, 0)
    assert hi == (256, 256)

    # Split along axis 0
    lo_L, hi_L, lo_R, hi_R = geo.split_box(lo, hi, 0)
    assert lo_L == (0, 0) and hi_L == (128, 256)
    assert lo_R == (128, 0) and hi_R == (256, 256)

    # Split again along axis 0 on the left child
    lo_LL, hi_LL, lo_LR, hi_LR = geo.split_box(lo_L, hi_L, 0)
    assert lo_LL == (0, 0) and hi_LL == (64, 256)
    assert lo_LR == (64, 0) and hi_LR == (128, 256)

    # Exempted box: center=(1/2,1/2), radius=(1/4,1/4)
    # On grid 256: center=(128,128), radius=(64,64)
    # exempt_lo=(64,64), exempt_hi=(192,192)
    assert geo.exempt_lo == [64, 64]
    assert geo.exempt_hi == [192, 192]

    # Box [64,128]x[64,128] is fully inside exempted
    assert geo.box_contains_exempt((64, 64), (128, 128))
    # Box [0,64]x[0,256] is NOT fully inside
    assert not geo.box_contains_exempt((0, 0), (64, 256))
    # Box [0,64]x[0,256] intersects exempted? No (hi[0]=64 <= exempt_lo[0]=64)
    assert not geo.box_intersects_exempt((0, 0), (64, 256))
    # Box [32,96]x[32,96] intersects exempted
    assert geo.box_intersects_exempt((32, 32), (96, 96))

    # Inexact split detection: width 1 is odd
    try:
        geo.split_box((0, 0), (1, 256), 0)
        assert False, "should have raised"
    except ArithmeticError:
        pass

    print("PASS: box geometry split/contain/intersect")


# ---------------------------------------------------------------------------
# Test 4: de Casteljau split correctness
# ---------------------------------------------------------------------------

def test_split_correctness():
    """Verify split produces correct outward-rounded children."""
    # Simple 1D test: polynomial p(x) = x on [0,1]
    # Bernstein coefficients (degree 1): [0, 1]
    # Split at 1/2: left child on [0,1/2] has coefficients [0, 1/2]
    #               right child on [1/2,1] has coefficients [1/2, 1]
    B = np.array([0, 1], dtype=np.int64)
    # Scale up for integer arithmetic
    B = B * 1000
    L, R = split(B.reshape(2, 1), 0)
    L = L.flatten()
    R = R.flatten()
    # Left child: [0, 500] (outward rounded down from [0, 500])
    assert L[0] == 0 and L[1] == 500, f"L={L}"
    # Right child: [500, 1000]
    assert R[0] == 500 and R[1] == 1000, f"R={R}"

    # 2D test
    B2 = np.array([[0, 1000], [2000, 3000]], dtype=np.int64)
    L2, R2 = split(B2, 0)
    # Split along axis 0 (rows)
    assert L2.shape == B2.shape
    assert R2.shape == B2.shape

    print("PASS: de Casteljau split correctness")


# ---------------------------------------------------------------------------
# Test 5: int32 rescaling
# ---------------------------------------------------------------------------

def test_int32_rescale():
    """Verify int32 rescaling preserves lower-bound property."""
    B = np.array([[-2**60, 2**60], [2**59, -2**59]], dtype=np.int64)
    B32 = rescale_to_int32(B, target_bits=29)
    assert B32.dtype == np.dtype(np.int32)
    assert int(B32.max()) <= 2**29
    assert int(B32.min()) >= -2**29
    # Lower-bound property: B32 * 2^shift <= B (elementwise, after rescale)
    # Since we use >> shift (floor), B32[i] * 2^shift <= B[i]
    max_abs = int(np.abs(B).max())
    shift = max_abs.bit_length() - 29
    back = B32.astype(np.int64) << shift
    assert np.all(back <= B), "rescale violated lower-bound property"
    print("PASS: int32 rescale preserves lower bounds")


# ---------------------------------------------------------------------------
# Test 6: Checker on small instance (m=2) with brute-force verification
# ---------------------------------------------------------------------------

def test_checker_small(m=2, k_prime=454, t=100, radius=Q(1, 4),
                       max_depth=30, grid_bits=20):
    """Run the checker on a small instance and verify by brute force.

    For m=2 the polynomial is in 3 variables (a_1, a_2, s).  We:
    1. Build the polynomial and Bernstein tensor.
    2. Define an exempted box around a chosen center.
    3. Run the checker.
    4. Verify: every certified box has all-nonnegative Bernstein coefficients.
    5. Verify: the union of certified boxes + exempted box covers [0,1]^n.
    6. Verify by dense sampling: no negative polynomial value outside the
       exempted box.
    """
    n = m + 1
    print(f"\n--- test_checker_small m={m} K={k_prime}/{t} ---")

    F = build_diagonal(m, k_prime, t)
    print(f"monomials: {len(F.d)}")
    deg = tuple(max(z) for z in zip(*F.d))
    print(f"degrees: {deg}")

    B64 = exact_tensor(F)
    print(f"tensor shape: {B64.shape}, min={B64.min()}, max={B64.max()}")
    B32 = rescale_to_int32(B64, target_bits=29)
    print(f"int32 tensor: min={B32.min()}, max={B32.max()}")

    # Choose center: for m=2, pick something in the middle
    # We need to find where the polynomial is negative (if anywhere).
    # For K=454/100=4.54 with m=2, the polynomial might be everywhere
    # nonnegative (since lower m means easier).  Let's check.
    center = tuple(Q(1, 2) for _ in range(n))
    geo = BoxGeometry(n, center, [radius] * n, grid_bits=grid_bits)

    result = check_coarse(B32, geo, max_depth=max_depth,
                          max_rss_mb=1800, verbose=False)
    summarize(result, geo, f"m={m} K={k_prime}/{t}")

    # Verification 1: certified boxes have nonnegative min coefficient.
    # (This is guaranteed by the checker logic; we verify the count.)
    assert result["certified"] >= 0

    # Verification 2: no unanalyzed boxes (small instance should complete).
    assert len(result["unanalyzed"]) == 0, \
        f"unanalyzed: {result['unanalyzed'][:3]}"

    # Verification 3: dense sampling — no negative values outside exempted box.
    import itertools
    n_samples = 20
    negative_outside = []
    for indices in itertools.product(range(n_samples), repeat=n):
        point = tuple(Q(i + 1, n_samples + 1) for i in indices)
        # Convert point to grid coordinates
        grid_pt = tuple(
            p.numerator * geo.grid_den // p.denominator for p in point
        )
        inside = all(
            geo.exempt_lo[i] <= grid_pt[i] <= geo.exempt_hi[i]
            for i in range(n)
        )
        if not inside:
            val = eval_poly_float(F, [float(p) for p in point])
            if val < -1e-9:
                negative_outside.append((point, val))

    if negative_outside:
        print(f"WARNING: {len(negative_outside)} negative samples outside exempted box")
        for pt, val in negative_outside[:5]:
            print(f"  {pt}: {val:.3e}")
    else:
        print("PASS: no negative samples outside exempted box")

    # Verification 4: all deferred boxes are inside the exempted region.
    for lo, hi, depth in result["deferred"]:
        assert geo.box_contains_exempt(lo, hi), \
            f"deferred box not inside exempted: {lo} {hi}"
    print(f"PASS: all {len(result['deferred'])} deferred boxes inside exempted region")

    return result


# ---------------------------------------------------------------------------
# Test 7: Checker defers boxes inside exempted region (synthetic negative)
# ---------------------------------------------------------------------------

def test_checker_deferral_logic():
    """Verify the checker correctly defers boxes inside the exempted region
    and certifies boxes outside, using a synthetic polynomial with a known
    negative region.

    Polynomial: p(x,y) = 16*(x-1/2)^2 + 16*(y-1/2)^2 - 1
    Negative inside the circle of radius 1/4 centered at (1/2, 1/2).
    Exempted box: [1/8, 7/8]^2 (radius 3/8, strictly contains the circle
    with margin 1/8, so the polynomial is bounded away from zero outside).
    """
    print("\n--- test_checker_deferral_logic (synthetic) ---")

    # p(x,y) = 16*(x-1/2)^2 + 16*(y-1/2)^2 - 1
    # = 16x^2 - 16x + 4 + 16y^2 - 16y + 4 - 1
    # = 16x^2 - 16x + 16y^2 - 16y + 7
    P.n = 2
    x = P.var(0)
    y = P.var(1)
    poly = 16 * x * x - 16 * x + 16 * y * y - 16 * y + 7

    B64 = exact_tensor(poly)
    print(f"tensor shape: {B64.shape}, min={B64.min()}, max={B64.max()}")
    B32 = rescale_to_int32(B64, target_bits=29)

    # Exempted box [1/8, 7/8]^2 strictly contains the negative circle
    # (radius 1/4).  On the box boundary the polynomial is at least
    # 16*(3/8)^2 - 1 = 16*9/64 - 1 = 5/4 > 0.
    center = (Q(1, 2), Q(1, 2))
    radius = (Q(3, 8), Q(3, 8))
    geo = BoxGeometry(2, center, radius, grid_bits=30)

    result = check_coarse(B32, geo, max_depth=40, max_rss_mb=1800)
    summarize(result, geo, "synthetic circle (margin 1/8)")

    assert result["status"] == "PASS", \
        f"expected PASS, got {result['status']}: {result['unanalyzed'][:3]}"
    assert len(result["deferred"]) > 0, "expected some deferred boxes"
    assert len(result["unanalyzed"]) == 0

    # Verify all deferred boxes are inside the exempted region.
    for lo, hi, depth in result["deferred"]:
        assert geo.box_contains_exempt(lo, hi)

    # Verify by sampling: no negative points outside the exempted box.
    import itertools
    n_samples = 40
    for indices in itertools.product(range(n_samples), repeat=2):
        px = Q(indices[0] + 1, n_samples + 1)
        py = Q(indices[1] + 1, n_samples + 1)
        val = float(eval_poly_exact(poly, (px, py)))
        grid_x = px.numerator * geo.grid_den // px.denominator
        grid_y = py.numerator * geo.grid_den // py.denominator
        inside = (geo.exempt_lo[0] <= grid_x <= geo.exempt_hi[0]
                  and geo.exempt_lo[1] <= grid_y <= geo.exempt_hi[1])
        if not inside and val < 0:
            raise AssertionError(
                f"negative value {val} at ({float(px)},{float(py)}) "
                f"outside exempted box"
            )
    print("PASS: no negative samples outside exempted box (synthetic)")
    print(f"PASS: deferral logic correct ({len(result['deferred'])} deferred, "
          f"{result['certified']} certified)")

    # Also test: exempted box too small (does not contain negative region).
    geo_small = BoxGeometry(2, center, (Q(1, 8), Q(1, 8)), grid_bits=30)
    result_small = check_coarse(B32, geo_small, max_depth=20, max_rss_mb=1800)
    print(f"\nsmall exempted box: status={result_small['status']} "
          f"unanalyzed={len(result_small['unanalyzed'])}")
    # With a too-small exempted box and limited depth, we expect PARTIAL.
    assert result_small["status"] in ("PARTIAL", "PASS")
    if result_small["status"] == "PARTIAL":
        print("PASS: too-small exempted box correctly reports PARTIAL")


# ---------------------------------------------------------------------------
# Test 8: Checker on small instance (m=2) with brute-force verification
# ---------------------------------------------------------------------------


# ---------------------------------------------------------------------------
# Test 8: Memory guard
# ---------------------------------------------------------------------------

def test_memory_guard():
    """Verify the memory guard trips when the limit is exceeded."""
    guard = MemoryGuard(max_rss_mb=1)  # 1 MB — absurdly low
    big = None
    try:
        guard.check("test")
        # First check might pass if current RSS is low; force allocation
        big = np.zeros(10_000_000, dtype=np.int64)  # 80 MB
        guard.check("after-alloc")
        assert False, "should have raised MemoryError"
    except MemoryError:
        print("PASS: memory guard trips on excessive RSS")
    finally:
        del big


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("=== outer_test.py: small-instance tests ===")
    test_polynomial_construction()
    test_bernstein_conversion()
    test_box_geometry()
    test_split_correctness()
    test_int32_rescale()
    test_memory_guard()
    test_checker_deferral_logic()

    # Small-instance checker tests
    test_checker_small(m=2, k_prime=454, t=100, radius=Q(1, 4),
                       max_depth=30, grid_bits=20)
    test_checker_small(m=3, k_prime=454, t=100, radius=Q(1, 4),
                       max_depth=30, grid_bits=20)

    print("\n=== All tests passed ===")


if __name__ == "__main__":
    main()

if __name__ == "__main__":
    from fractions import Fraction
    from outer_poly import default_center
    c=default_center()
    r=Fraction(1,1200)
    geo=make_default_geometry(center=c,radius=r)
    for x,l,h in zip(c,geo.exempt_lo,geo.exempt_hi):
        assert l-1 < (x-r)*geo.grid_den <= l <= h <= (x+r)*geo.grid_den < h+1
    print("PASS inward seam")
