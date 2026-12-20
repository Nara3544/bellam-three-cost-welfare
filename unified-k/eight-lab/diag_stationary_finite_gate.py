"""Exact finite-hazard restrictions for a sub-milestone minimizing diagonal."""
from fractions import Fraction as Q

K = Q(204903, 45097)
MESH = 4096


def candidates(hazard_floor=None, radius_min=None, radius_max=None):
    """Yield hazard-sum slabs not excluded by the indicated constraints."""
    for k in range(MESH // 4, 7 * MESH // 4):
        alo, ahi = Q(k, MESH), Q(k + 1, MESH)
        reciprocal_survival = (1 - alo / 7)**-7
        gain_upper = ahi + Q(3, 14) * ahi**2
        if hazard_floor is not None:
            b = hazard_floor
            if ahi < b:
                continue
            assert b >= ahi / 7
            reciprocal_survival = max(
                reciprocal_survival,
                1 / ((1 - b) * (1 - (max(alo, b) - b) / 6)**6),
            )
            gain_upper = min(gain_upper, ahi + (ahi**2 - b**2 - (ahi - b)**2 / 6) / 4)

        P = reciprocal_survival
        if P >= K + 1:
            continue
        rlo = max(Q(0), (P - 1 - ahi) / (K + 1 - P))
        rhi = K * gain_upper / P - 1
        if radius_min is not None:
            rlo = max(radius_min, rlo)
        if radius_max is not None:
            rhi = min(radius_max, rhi)
        if rhi < rlo:
            continue

        # Lower bound after multiplying C + delta*H - K*G by 2r + alo.
        quadratic = 2 * P
        linear = 2 * (P - K * gain_upper) + alo * P + 2 * alo * (P - 1)
        constant = alo * (P - K * gain_upper) + 2 * alo * (P - 1 - ahi)
        vertex = min(rhi, max(rlo, -linear / (2 * quadratic)))
        if quadratic * vertex**2 + linear * vertex + constant < 0:
            yield alo, ahi


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    remaining = list(candidates())
    alo, ahi = remaining[0][0], remaining[-1][1]
    assert len(remaining) == 2542
    assert (alo, ahi) == (Q(647, 2048), Q(959, 1024))
    assert not list(candidates(hazard_floor=Q(37, 100)))
    assert not list(candidates(radius_max=Q(31, 2000)))
    assert not list(candidates(radius_min=Q(2, 5)))
    print("PASS finite hazard gate", len(remaining), "A bounds", alo, ahi)
    print("PASS a_i < 37/100, 31/2000 < r < 2/5")


if __name__ == "__main__":
    main()
