"""Sharper scalar restrictions from the normalized diagonal tree flow."""

from fractions import Fraction as Q

from diag_stationary_finite_gate import K

MESH = 512
A_MIN, A_MAX = Q(647, 2048), Q(959, 1024)
R_MIN, R_MAX = Q(31, 2000), Q(2, 5)


def slabs(lo, hi):
    """Closed mesh slabs covering a nondegenerate interval."""
    for cell in range(lo * MESH // 1, -(-hi * MESH // 1)):
        yield max(lo, Q(cell, MESH)), min(hi, Q(cell + 1, MESH))


def gain_upper(A, r):
    """Four-panel trapezoid upper bound on the integral gain estimate."""
    points = [A * Q(i, 4) for i in range(5)]
    values = [p*p/(r+p) for p in points]
    integral = A * (values[0] + 2*sum(values[1:4]) + values[4]) / 8
    return A + Q(5, 12)*integral


def root_weight_lower(alo, ahi, rhi, squares):
    """Four midpoint rectangles plus the finite left-rectangle debit."""
    integral = alo / 4 * sum(1/(rhi + alo*Q(2*i + 1, 8)) for i in range(4))
    return integral + squares / (2*(rhi + ahi)**2)


def candidate_boxes(hazard_floor=None):
    for alo, ahi in slabs(A_MIN, A_MAX):
        P = (1 - alo/7)**-7
        old_gain = ahi + Q(3, 14)*ahi**2
        squares = alo**2 / 7
        if hazard_floor is not None:
            b = hazard_floor
            if ahi < b:
                continue
            assert b >= ahi / 7
            P = max(P, 1/((1-b)*(1-(max(alo, b)-b)/6)**6))
            old_gain = min(old_gain, ahi + (ahi**2-b**2-(ahi-b)**2/6)/4)
            squares = max(squares, b**2+(max(alo, b)-b)**2/6)

        if P >= K + 1:
            continue
        rmin = max(R_MIN, (P-1-ahi)/(K+1-P))
        rmax = min(R_MAX, K*old_gain/P-1)
        if rmin >= rmax:
            continue
        for rlo, rhi in slabs(rmin, rmax):
            G = min(old_gain, gain_upper(ahi, rlo))
            C = (1+rlo)*P
            delta = max(Q(0), (1+rlo)*(P-1)-ahi)
            H = root_weight_lower(alo, ahi, rhi, squares)
            H += (G-ahi)/(rhi+ahi)
            if C + delta*H < K*G:
                yield alo, ahi, rlo, rhi


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    boxes = list(candidate_boxes())
    alo = min(box[0] for box in boxes)
    ahi = max(box[1] for box in boxes)
    assert (alo, ahi) == (Q(177, 512), Q(403, 512))
    assert min(box[2] for box in boxes) > Q(19, 1000)
    assert max(box[3] for box in boxes) == Q(15, 64)
    assert not list(candidate_boxes(hazard_floor=Q(3, 10)))
    print("PASS diagonal flow gate", len(boxes), "A", alo, ahi)
    print("PASS a_i < 3/10, 19/1000 < r <= 15/64")


if __name__ == "__main__":
    main()
