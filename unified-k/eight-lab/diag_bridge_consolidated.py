#!/usr/bin/env python3
"""Consolidated reproducible pilot for DIAG_BRIDGE.

Produces diag_bridge_results.json with all key measurements:
- H_K negative-set boundaries at K=4.54 and K*=204903/45097
- Orthant method certified radius for direct residual R
- Improved residual (1-F+cut2) minimum over broad point set
- Interval AD certification limits for (1-F+cut2)
- Gap analysis: certified radius vs negative-set extent

Run: python3 -B diag_bridge_consolidated.py
Output: diag_bridge_results.json
"""
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

import json
import random
from fractions import Fraction as Q
from math import prod
from itertools import product
from a2_hessian import CENTER, AD, I, SCALE
from slack_check import Profile, Evaluation

N = 8
K_STAR = Q(204903, 45097)
K_454 = Q(227, 50)
K_A1 = Q(907, 200)

random.seed(42)


# ---------- exact evaluators ----------

def forced_residual(al, x, K):
    q = prod(1 - a for a in al)
    A, L, D = Q(0), 1/q - 1 - x*sum(al), 1 - x
    total = Q(0)
    for u in al:
        total += q * x * u * (K + A - L/D)
        D += x * u
        A += u * (K - L/D)
        L = (1 - u)*L + u * K * D
    return 1 - total


def direct_residual_exact(al, x):
    q = prod(1 - a for a in al)
    M = 1 - q * (1 + x * sum(al))
    SM = Q(0)
    SG = Q(0)

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = prod(1 - al[u] for u in range(i + 1, j)) * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(7, Q(1), Q(1))
    B = 1 + M * SM
    return 180388 * B - 819612 * SG


def margin_exact(al, x, K):
    return margin_ad(al, x, K)


# ---------- AD evaluators ----------

def direct_residual_ad(al, x):
    q = prod(1 - a for a in al)
    M = 1 - q * (1 + x * sum(al))
    SM = 0 * al[0]
    SG = 0 * al[0]

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = prod(1 - al[u] for u in range(i + 1, j)) * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(7, 1 + 0 * al[0], 1 + 0 * al[0])
    B = 1 + M * SM
    return 180388 * B - 819612 * SG


def margin_ad(a, x, K):
    q = prod(1 - u for u in a)
    L = [(1 - q * (1 + x * sum(a))) / q]
    D = [1 - x + x * sum(a[:i]) for i in range(8)]
    A = 0 * x
    out = 1 + 0 * x
    for i in range(7):
        h = K + A - L[i] / D[i]
        correction = 0 * x
        for j in range(i - 1):
            z = a[j] * (1 - prod(1 - u for u in a[j + 1:i]))
            B = x * z
            E = D[j + 1] - B
            child = 0 * x
            for l in range(j):
                C = a[l] * x * (1 - prod(1 - u for u in a[l + 1:j]) * (1 - a[j] + z))
                child += L[l] * C * C / (D[l + 1] * D[l + 1])
            correction += B * (L[j] * B / D[j + 1] + child) / E
        out -= q * x * a[i] * (h - correction / D[i])
        A += a[i] * (K - L[i] / D[i + 1])
        L.append((1 - a[i]) * L[i] + a[i] * K * D[i + 1])
    return out


def eval_box_ad(lo, hi, fn):
    v = [AD.var(i, I.bounds(lo[i], hi[i])) for i in range(N)]
    return fn(v[:7], v[7])


def eval_mid_ad(lo, hi, fn):
    mid = [(lo[i] + hi[i]) / 2 for i in range(N)]
    v = [AD.var(i, I.bounds(mid[i], mid[i])) for i in range(N)]
    return fn(v[:7], v[7])


def norm(v):
    return max(-v.lo, v.hi)


def positive(M):
    prev = 1
    for k in range(8):
        pivot = M[k][k]
        if pivot <= 0:
            return False
        for i in range(k + 1, 8):
            for j in range(i, 8):
                M[i][j], rem = divmod(pivot * M[i][j] - M[k][i] * M[k][j], prev)
                assert rem == 0
        prev = pivot
    return True


def symmetrize(H):
    S = [[None] * N for _ in range(N)]
    for i in range(N):
        for j in range(N):
            lo = min(H[i][j].lo, H[j][i].lo)
            hi = max(H[i][j].hi, H[j][i].hi)
            S[i][j] = I(lo, hi)
    return S


def orthant_bound(lo, hi):
    try:
        mid = eval_mid_ad(lo, hi, direct_residual_ad)
        box = eval_box_ad(lo, hi, direct_residual_ad)
    except ArithmeticError:
        return None, "denom_fail"

    r = max((hi[i] - lo[i]) / 2 for i in range(N))
    H = symmetrize(box.H)
    available = mid.v.lo - r * sum(norm(g) for g in mid.g)
    if available <= 0:
        return None, "available<=0"

    shift = int(available * 9 / (40 * r * r))
    if shift <= 0:
        return None, "shift<=0"

    for tail in product([-1, 1], repeat=7):
        sign = (1,) + tail
        M = [[(H[i][j].lo if sign[i] == sign[j] else H[i][j].hi)
              + (shift if i == j else 0) for j in range(N)] for i in range(N)]
        if not positive(M):
            return None, "not_PD"

    bound = Q(available - 4 * shift * r * r, SCALE)
    return float(bound), "ok" if bound > 0 else "bound<=0"


# ---------- boundary search ----------

def find_boundary(c_al, c_x, axis, direction, K, fn):
    """Binary search for sign-change boundary of fn along one axis."""
    lo_d, hi_d = Q(0), Q(1, 2)
    for _ in range(40):
        mid_d = (lo_d + hi_d) / 2
        al = list(c_al)
        x = c_x
        if axis < 7:
            al[axis] = al[axis] + direction * mid_d
            if not (0 < al[axis] < 1):
                hi_d = mid_d; continue
        else:
            x = x + direction * mid_d
            if not (0 < x < 1):
                hi_d = mid_d; continue
        if fn(al, x) < 0:
            lo_d = mid_d
        else:
            hi_d = mid_d
    return float((lo_d + hi_d) / 2)


def main():
    c = list(CENTER)
    c_al = list(c[:7])
    c_x = c[7]

    results = {
        "center": {
            "a": [str(v) for v in c_al],
            "x": str(c_x),
            "a_float": [float(v) for v in c_al],
            "x_float": float(c_x),
        },
        "odds": {
            "K_star": str(K_STAR),
            "K_star_float": float(K_STAR),
            "K_454": str(K_454),
            "K_A1": str(K_A1),
        },
    }

    # === 1. Values at CENTER ===
    print("=== 1. Values at CENTER ===")
    results["at_center"] = {}
    for K, name in [(K_A1, "K_A1_4.535"), (K_454, "K_4.54"), (K_STAR, "K_star")]:
        f = forced_residual(c_al, c_x, K)
        m = margin_exact(c_al, c_x, K)
        results["at_center"][name] = {
            "1-F": float(f),
            "1-F+cut2": float(m),
        }
        print(f"  K={name}: 1-F={float(f):+.6e}  1-F+cut2={float(m):+.6e}")

    R = direct_residual_exact(c_al, c_x)
    results["at_center"]["R_direct"] = float(R)
    results["at_center"]["welfare"] = float(
        (lambda B, SG: B / (B + SG))(*_direct_B_SG(c_al, c_x)))
    print(f"  R={float(R):+.6e}")

    # === 2. H_K negative-set boundaries ===
    print("\n=== 2. H_K negative-set boundaries (binary search, 40 iters) ===")
    results["negative_set_boundaries"] = {}
    for K, name in [(K_454, "K_4.54"), (K_STAR, "K_star")]:
        bounds = {}
        max_b = 0.0
        for axis in range(8):
            for direction in [1, -1]:
                b = find_boundary(c_al, c_x, axis, direction, K,
                                  lambda al, x, K=K: forced_residual(al, x, K))
                bounds[f"axis{axis}_{'pos' if direction>0 else 'neg'}"] = b
                max_b = max(max_b, b)
        results["negative_set_boundaries"][name] = {
            "per_axis": bounds,
            "max_boundary": max_b,
        }
        print(f"  K={name}: max boundary = {max_b:.8f}")

    # === 3. Orthant method certified radius for R ===
    print("\n=== 3. Orthant method on R at CENTER ===")
    results["orthant_R"] = {}
    for n in [500, 1000, 1100, 1200, 1500, 2000, 3000, 5000, 10000]:
        r = Q(1, n)
        lo = [max(Q(0), ci - r) for ci in c]
        hi = [min(Q(1), ci + r) for ci in c]
        bound, status = orthant_bound(lo, hi)
        results["orthant_R"][f"1/{n}"] = {
            "bound": bound,
            "status": status,
        }
        bstr = f"{bound:.3e}" if bound is not None else "FAIL"
        print(f"  r=1/{n:<6} bound={bstr:>12} status={status}")

    # Find max certified radius by bisection
    lo_n, hi_n = 1000, 500  # 1/1000 fails, 1/500 fails; search between
    # Actually 1/1200 works, 1/1000 fails. Search in (1000, 1200].
    lo_n, hi_n = 1000, 1200
    for _ in range(10):
        mid_n = (lo_n + hi_n) // 2
        if mid_n <= lo_n or mid_n >= hi_n:
            break
        r = Q(1, mid_n)
        lo = [max(Q(0), ci - r) for ci in c]
        hi = [min(Q(1), ci + r) for ci in c]
        bound, status = orthant_bound(lo, hi)
        if status == "ok":
            hi_n = mid_n
        else:
            lo_n = mid_n
    results["orthant_R"]["smallest_tested_passing_n"] = hi_n
    results["orthant_R"]["largest_tested_passing_r"] = float(Q(1, hi_n))
    print(f"  Largest tested passing r=1/{hi_n} = {float(Q(1,hi_n)):.8f}")

    # === 4. Broad search for negative (1-F+cut2) ===
    print("\n=== 4. Broad search for negative (1-F+cut2) at K* ===")
    min_margin = None
    min_label = None
    neg_count = 0
    total = 0

    test_points = [(c_al, c_x, "CENTER")]
    for _ in range(300):
        al = [Q(random.random()) for _ in range(7)]
        x = Q(random.random())
        test_points.append((al, x, "random"))
    for _ in range(300):
        scale = random.choice([0.001, 0.005, 0.01, 0.02, 0.05, 0.1])
        al = [c_al[i] + Q(random.uniform(-scale, scale)).limit_denominator(10**9) for i in range(7)]
        x = c_x + Q(random.uniform(-scale, scale)).limit_denominator(10**9)
        if all(0 < a < 1 for a in al) and 0 < x < 1:
            test_points.append((al, x, f"near(±{scale})"))
    for direction in range(256):
        for scale in [0.001, 0.005, 0.01, 0.02, 0.05]:
            signs = [(direction >> i) & 1 for i in range(8)]
            al = list(c_al)
            x = c_x
            ok = True
            for i in range(7):
                d = scale if signs[i] else -scale
                al[i] = al[i] + Q(d).limit_denominator(10**9)
                if not (0 < al[i] < 1):
                    ok = False; break
            if ok:
                d = scale if signs[7] else -scale
                x = x + Q(d).limit_denominator(10**9)
                if 0 < x < 1:
                    test_points.append((al, x, f"diag({scale})"))

    for al, x, label in test_points:
        total += 1
        margin = margin_exact(al, x, K_STAR)
        if total == 1 or total % 128 == 0:
            assert margin == Evaluation(Profile(al, x), K_STAR).margin
        if min_margin is None or margin < min_margin:
            min_margin = margin
            min_label = label
        if margin < 0:
            neg_count += 1

    results["margin_search"] = {
        "total_points": total,
        "negative_count": neg_count,
        "min_margin": float(min_margin),
        "min_margin_exact": str(min_margin),
        "min_at": min_label,
    }
    print(f"  Points tested: {total}, negative: {neg_count}")
    print(f"  Minimum margin: {float(min_margin):.6e} at {min_label}")

    # A joint-coordinate probe lies beyond the largest axis crossing.
    outside_probe = tuple(Q(n, 10**8) for n in (
        4628405, 5774758, 6655780, 7304271,
        7801693, 8212345, 11112145, 91693281,
    ))
    distance = max(abs(v - center) for v, center in zip(outside_probe, c))
    forced = forced_residual(outside_probe[:-1], outside_probe[-1], K_STAR)
    corrected = margin_exact(outside_probe[:-1], outside_probe[-1], K_STAR)
    assert distance > Q(1, 50) and forced < 0 < corrected
    assert corrected == Evaluation(Profile(outside_probe[:-1], outside_probe[-1]), K_STAR).margin

    # The corrected score is positive here but CENTER is not stationary for it.
    center_margin = margin_exact(c_al, c_x, K_STAR)
    neighbor_margin = margin_exact(c_al, c_x + Q(1, 10**6), K_STAR)
    assert 0 < neighbor_margin < center_margin
    results["diagnostic_probes"] = {
        "distance": float(distance),
        "forced_residual": float(forced),
        "corrected_residual": float(corrected),
        "neighbor_minus_center_margin": float(neighbor_margin - center_margin),
    }
    print(f"  Joint probe: distance={float(distance):.6f}, forced={float(forced):+.6e}")

    # === 5. Interval AD certification limit for (1-F+cut2) ===
    print("\n=== 5. Interval AD lower bound for (1-F+cut2) on boxes ===")
    results["margin_interval_ad"] = {}
    for n in [100, 500, 1000, 5000, 10000, 50000]:
        r = Q(1, n)
        try:
            v = [AD.var(i, I.bounds(c[i] - r, c[i] + r)) for i in range(N)]
            result = margin_ad(v[:7], v[7], AD(I.bounds(K_STAR, K_STAR)))
            lo = float(Q(result.v.lo, SCALE))
            hi = float(Q(result.v.hi, SCALE))
            results["margin_interval_ad"][f"1/{n}"] = {"lo": lo, "hi": hi}
            print(f"  r=1/{n:<6} lo={lo:>14.3e} hi={hi:>14.3e}")
        except ArithmeticError:
            results["margin_interval_ad"][f"1/{n}"] = {"error": "denom_fail"}
            print(f"  r=1/{n:<6} DENOM_FAIL")

    # === 6. Taylor bound for (1-F+cut2) at CENTER ===
    print("\n=== 6. Taylor bound parameters for (1-F+cut2) at CENTER ===")
    v = [AD.var(i, I.bounds(c[i], c[i])) for i in range(N)]
    result = margin_ad(v[:7], v[7], AD(I.bounds(K_STAR, K_STAR)))
    val = float(Q(result.v.lo, SCALE))
    grad_sum = float(Q(sum(norm(g) for g in result.g), SCALE))
    hess_sum = float(Q(sum(norm(result.H[i][j]) for i in range(N) for j in range(N)), SCALE))
    results["margin_taylor_params"] = {
        "value": val,
        "sum_abs_grad": grad_sum,
        "sum_abs_hessian": hess_sum,
    }
    print(f"  value={val:.6e}  sum|grad|={grad_sum:.6e}  sum|Hessian|={hess_sum:.6e}")

    # Max r for Taylor: val - r*grad - r^2*hess/2 > 0
    # Solve quadratic: (hess/2)*r^2 + grad*r - val < 0
    a = hess_sum / 2
    b = grad_sum
    cc = -val
    disc = b * b - 4 * a * cc
    if disc > 0:
        r_max = (-b + disc ** 0.5) / (2 * a)
        results["margin_taylor_params"]["point_hessian_radius_estimate"] = r_max
        print(f"  Radius estimate from point Hessian: {r_max:.6e}")

    # === 7. Gap analysis ===
    print("\n=== 7. Gap analysis ===")
    orthant_r = results["orthant_R"]["largest_tested_passing_r"]
    axis_radius = results["negative_set_boundaries"]["K_star"]["max_boundary"]
    gap_ratio = axis_radius / orthant_r
    results["gap_analysis"] = {
        "orthant_certified_r": orthant_r,
        "H_Kstar_max_axis_crossing": axis_radius,
        "gap_ratio_radius": gap_ratio,
        "equal_width_cube_volume_ratio": gap_ratio ** 8,
    }
    print(f"  Orthant certified radius: {orthant_r:.8f}")
    print(f"  H_K* largest axis crossing: {axis_radius:.8f}")
    print(f"  Gap ratio (radius):        {gap_ratio:.1f}x")
    print(f"  Gap ratio (volume, 8D):    {gap_ratio**8:.3e}")
    print(f"  Equal-width cube volume ratio:   {int(gap_ratio**8):,}")

    # === Save ===
    with open("diag_bridge_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nResults saved to diag_bridge_results.json")


def _direct_B_SG(al, x):
    q = prod(1 - a for a in al)
    M = 1 - q * (1 + x * sum(al))
    SM = Q(0)
    SG = Q(0)

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = prod(1 - al[u] for u in range(i + 1, j)) * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(7, Q(1), Q(1))
    B = 1 + M * SM
    return B, SG


if __name__ == "__main__":
    main()
