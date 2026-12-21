#!/usr/bin/env python3
"""Exact scalar constants for the finite cover of three convex superslices.

The Jensen/chord and activation-convexity arguments are in JOINT_FIRST_SPLIT.md.
This short script checks the arithmetic and exact bin coverage only.
"""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("enable assertions")

width = Q(1, 10)
ends = tuple(width * j for j in range(4))
assert ends == (0, Q(1, 10), Q(1, 5), Q(3, 10))
assert all(ends[j + 1] - ends[j] == width for j in range(3))
assert max(ends) == Q(3, 10)
max_abs_curvature = 2 / (1 - max(ends)) ** 2
assert max_abs_curvature == Q(200, 49)
chord_error = max_abs_curvature * width * width / 8
assert chord_error == Q(1, 196)
assert Q(403, 512) + chord_error < Q(4, 5)
assert chord_error < 2 * Q(177, 20480)

print("PASS three closed bins of width 1/10; maximum chord error 1/196")
