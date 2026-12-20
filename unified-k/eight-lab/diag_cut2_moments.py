"""Exact grouped tangent and weighted Cauchy lower bounds for cut2."""
from fractions import Fraction as Q
import json
from math import prod
from pathlib import Path

from diag_bridge_consolidated import (
    CENTER, SCALE, eval_box_ad, eval_mid_ad, norm,
)
from slack_check import Evaluation, Profile, full_center

K = Q(204903, 45097)


def edges(p, ev):
    """Yield (rank i, rank j, N, E) for the correction N/E."""
    for i in range(3, p.m + 1):
        for j in range(1, i - 1):
            gain = p.f[j] * (p.U[i - 1] - p.c[j])
            cutoff = p.cutoff(j, p.U[i - 1])
            denom = p.e(cutoff)
            child_slack = sum(
                ev.L[l - 1] * (p.f[l] * (cutoff - p.c[l]))**2 / p.Z[l - 1]**2
                for l in range(1, j)
            )
            numerator = (p.q * p.W[i - 1] / p.D[i - 1] * gain
                         * (ev.L[j - 1] * gain / p.Z[j - 1] + child_slack))
            assert numerator > 0
            assert denom == p.Z[j - 1] - gain > 0
            yield i, j, numerator, denom


def bounds(p, anchors, ev):
    first_moment, second_moment, exact_slack = Q(0), Q(0), Q(0)
    for i, j, numerator, denom in edges(p, ev):
        weight = anchors[i, j]
        first_moment += numerator * weight
        second_moment += numerator * denom * weight**2
        exact_slack += numerator / denom
    assert exact_slack == ev.slack
    forced = 1 - ev.forced
    beta = first_moment / second_moment
    fixed = forced + 2 * first_moment - second_moment
    adaptive = forced + beta * first_moment
    assert adaptive == forced + 2 * beta * first_moment - beta**2 * second_moment
    assert adaptive - fixed == (first_moment - second_moment)**2 / second_moment
    assert fixed <= adaptive <= ev.margin <= 1 - ev.raw
    return fixed, adaptive, ev.margin


def tangent_formula(a, x, anchors, beta):
    """R + 2 beta A - beta squared B, evaluated on rationals or interval AD."""
    q = prod(1 - hazard for hazard in a)
    weighted_hazards = [x * hazard for hazard in a]
    gains = [1 - x + sum(weighted_hazards[:i]) for i in range(8)]
    mean_terms = [(1 - q * (1 + sum(weighted_hazards))) / q]
    cumulative_score = 0 * x
    residual = 1 + 0 * x
    for i in range(7):
        correction = 0 * x
        for j in range(i - 1):
            normalized_edge = a[j] * (1 - prod(1 - v for v in a[j + 1:i]))
            edge = x * normalized_edge
            denom = gains[j + 1] - edge
            child_slack = 0 * x
            for rank in range(j):
                child_edge = a[rank] * x * (
                    1 - prod(1 - v for v in a[rank + 1:j])
                    * (1 - a[j] + normalized_edge)
                )
                child_slack += mean_terms[rank] * child_edge * child_edge / (gains[rank + 1] * gains[rank + 1])
            weight = beta * anchors[i + 1, j + 1]
            correction += (
                edge * (mean_terms[j] * edge / gains[j + 1] + child_slack)
                * weight * (2 - weight * denom)
            )
        residual -= q * weighted_hazards[i] * (
            K + cumulative_score - (mean_terms[i] + correction) / gains[i]
        )
        cumulative_score += a[i] * (K - mean_terms[i] / gains[i + 1])
        mean_terms.append((1 - a[i]) * mean_terms[i] + a[i] * K * gains[i + 1])
    return residual


MIXED_CENTER = tuple(Q(n, 10**8) for n in (
        4628405, 5774758, 6655780, 7304271, 7801693, 8212345, 11112145, 91693281,
    ))
MIXED_RADIUS = Q(1, 750)


def verify_exterior_box(anchors):
    """Certify a box around the joint-coordinate probe of DIAG_BRIDGE."""
    point = MIXED_CENTER
    radius = MIXED_RADIUS
    lower = [v - radius for v in point]
    upper = [v + radius for v in point]
    assert all(0 < lo < hi < 1 for lo, hi in zip(lower, upper))
    assert max(abs(a - b) for a, b in zip(point, CENTER)) - radius > Q(19, 1000)
    beta = Q(907221, 896638)

    def formula(a, x):
        return tangent_formula(a, x, anchors, beta)

    profile = Profile(point[:-1], point[-1])
    evaluation = Evaluation(profile, K)
    assert evaluation.forced > 1
    independent = 1 - evaluation.forced + sum(
        numerator * beta * anchors[i, j] * (2 - beta * anchors[i, j] * denom)
        for i, j, numerator, denom in edges(profile, evaluation)
    )
    assert formula(point[:-1], point[-1]) == independent
    midpoint = eval_mid_ad(lower, upper, formula)
    interval = eval_box_ad(lower, upper, formula)
    assert Q(midpoint.v.lo, SCALE) <= independent <= Q(midpoint.v.hi, SCALE)
    gradient_cost = radius * sum(map(norm, midpoint.g))
    curvature_cost = radius**2 * sum(norm(v) for row in interval.H for v in row) / 2
    floor = Q(midpoint.v.lo - gradient_cost - curvature_cost, SCALE)
    assert floor > Q(446, 10**6)
    print("PASS exterior tangent box", radius, "floor (trillionths)", floor*10**12//1)


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    center = full_center()
    center_eval = Evaluation(center, K)
    anchors = {(i, j): 1 / denom for i, j, _, denom in edges(center, center_eval)}
    fixed, adaptive, exact = bounds(center, anchors, center_eval)
    assert fixed == adaptive == exact > 0

    data_file = Path(__file__).resolve().with_name("diag_margin_search_results.json")
    data = json.loads(data_file.read_text())
    rows = data["exact_replays"]
    assert len(rows) == 115
    minima = None
    for row in rows:
        point = [Q(value) for value in row["point_exact"]]
        profile = Profile(point[:7], point[7])
        evaluation = Evaluation(profile, K)
        margins = bounds(profile, anchors, evaluation)
        assert all(v > 0 for v in margins), row["labels"]
        minima = margins if minima is None else tuple(map(min, zip(minima, margins)))
    assert minima[-1] == Q(data["smallest_exact"]["margin_exact"])
    print("PASS tangent moments", len(rows), *(float(v) for v in minima))
    verify_exterior_box(anchors)


if __name__ == "__main__":
    main()
