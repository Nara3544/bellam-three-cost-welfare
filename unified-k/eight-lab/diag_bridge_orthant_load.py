"""Check the direct residual using a separate diagonal shift on one orthant."""
from itertools import product

from curvature import positive
from direct_box import CENTER, Q, SCALE, evaluate, norm


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    radius = Q(1, 1160)
    assert all(radius < x < 1 - radius for x in CENTER)
    midpoint = evaluate(Q(0))
    hessian = evaluate(radius).H
    assert all((entry.lo, entry.hi) == (hessian[j][i].lo, hessian[j][i].hi)
               for i, row in enumerate(hessian) for j, entry in enumerate(row))
    available = Q(midpoint.v.lo - radius * sum(map(norm, midpoint.g)), SCALE)
    target = Q(1, 100)
    common_shift = (available - target) // (4 * radius**2)
    assert common_shift > 0
    special_signs = (1, 1, 1, 1, -1, -1, -1, -1)
    special_shifts = (388252, 387167, 169458, 2, 2, 14467, 2, 194569)
    floors = []
    for tail in product((-1, 1), repeat=7):
        signs = (1,) + tail
        shifts = special_shifts if signs == special_signs else (common_shift,) * 8
        matrix = [
            [(entry.lo if signs[i] == signs[j] else entry.hi)
             + (SCALE * shifts[i] if i == j else 0)
             for j, entry in enumerate(row)]
            for i, row in enumerate(hessian)
        ]
        assert positive(matrix), signs
        floor = available - radius**2 * sum(shifts) / 2
        assert floor >= target, (signs, floor)
        floors.append(floor)
    assert len(floors) == 128
    print("PASS orthant shifts", radius, len(floors), min(floors) * 10**12 // 1)


if __name__ == "__main__":
    main()
