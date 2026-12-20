"""Extend the two certified welfare boxes to arbitrary interior scales."""
from fractions import Fraction as Q

from diag_cut2_moments import MIXED_CENTER, MIXED_RADIUS
from diag_radial_bracket import box_flow_mean, mixed_probe, rounded_center
from diag_taylor_dag import rounded_center as taylor_center


def check(center, width, hazard_radius):
    lower = tuple(a - hazard_radius for a in center[:7])
    upper = tuple(a + hazard_radius for a in center[:7])
    assert 0 < hazard_radius <= width
    for sign in (1, -1):
        x = center[7] + sign * width
        assert 0 < x < 1
        bound = box_flow_mean(lower, upper, (1 - x) / x)["X"]
        assert (bound.hi < 0 if sign == 1 else bound.lo > 0), (sign, float(bound.lo), float(bound.hi))
    print("PASS all scales at hazard radius", hazard_radius)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    assert mixed_probe() == MIXED_CENTER
    assert MIXED_RADIUS == Q(1, 750)
    profile = taylor_center()
    assert rounded_center() == tuple(profile.a) + (1 - profile.s,)
    check(rounded_center(), Q(1, 550), Q(1, 2000))
    check(mixed_probe(), MIXED_RADIUS, Q(1, 10000))
