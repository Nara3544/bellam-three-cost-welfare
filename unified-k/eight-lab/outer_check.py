#!/usr/bin/env python3
"""Memory-bounded Bernstein subdivision checker for coarse localization.

Certifies the A1 forced-majorant polynomial H_K >= 0 on [0,1]^n OUTSIDE an
explicit exempted central box.  Boxes fully inside the exempted region are
deferred and recorded precisely as the uncovered set.  Boxes that hit the
depth or memory limit while only partially inside the exempted region are
recorded as unanalyzed.

Memory strategy: pending nodes are stored as int32 Bernstein tensors on an
explicit DFS stack.  The root tensor is scaled so max|coefficient| <= 2^29,
which keeps de Casteljau intermediate sums within int32 range.  Splits are
computed in int64 and downcast, so peak memory is
    (stack_depth + 1) * int32_tensor_bytes + transient_int64_split_bytes.
A resource guard aborts cleanly before the RSS limit is exceeded.

All certificate decisions use exact integer arithmetic.  Run with
assertions enabled (python3 -B).
"""
import sys
import resource
import time

import numpy as np

sys.dont_write_bytecode = True

if not __debug__:
    raise RuntimeError("enable assertions; never run with -O")

from outer_poly import split, BoxGeometry

INT32_MAX = (1 << 31) - 1
INT32_MIN = -(1 << 31)


class MemoryGuard:
    """RSS guard that aborts before the configured limit is exceeded."""

    def __init__(self, max_rss_mb):
        self.max_rss = int(max_rss_mb * 1024 * 1024)
        self.max_rss_seen = 0
        self.checks = 0

    def rss_bytes(self):
        value = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        # macOS reports bytes; Linux reports KiB.
        return value if sys.platform == "darwin" else value * 1024

    def check(self, where):
        self.checks += 1
        rss = self.rss_bytes()
        self.max_rss_seen = max(self.max_rss_seen, rss)
        if rss > self.max_rss:
            raise MemoryError(
                f"RSS guard at {where}: {rss} > {self.max_rss} bytes"
            )


class GuardTripped(Exception):
    """Raised when the memory or depth guard stops the certification."""

    def __init__(self, reason, lo, hi, depth):
        super().__init__(reason)
        self.reason = reason
        self.lo = lo
        self.hi = hi
        self.depth = depth


def rescale_to_int32(B, target_bits=29):
    """Rescale an int64 Bernstein tensor to int32 with outward rounding.

    The input B is the output of exact_tensor (already outward-rounded
    lower bounds scaled to ~2^60).  We apply an additional downward scaling
    so max|value| <= 2^target_bits, preserving the lower-bound property.
    Returns an int32 array.
    """
    max_abs = int(np.abs(B).max())
    if max_abs == 0:
        return np.zeros(B.shape, dtype=np.int32)
    target = 1 << target_bits
    if max_abs <= target:
        out = B.astype(np.int32)
        assert np.array_equal(out.astype(np.int64), B), "int32 cast overflow"
        return out
    # Downward scale: floor division preserves the lower-bound direction.
    shift = max_abs.bit_length() - target_bits
    out = (B >> shift).astype(np.int32)
    # Verify no overflow and that we did not round upward anywhere.
    back = out.astype(np.int64) << shift
    assert back.max() <= B.max(), "rescale rounded upward"
    assert out.max() <= target, "int32 overflow after rescale"
    assert out.min() >= -target, "int32 underflow after rescale"
    return out


def split_int32_fast(B32, axis):
    """Split an int32 Bernstein tensor along axis, computing in int32.

    Safe when max|value| <= 2^29: intermediate sums are at most 2^30,
    which fits in int32 (max 2^31-1).  The de Casteljau recurrence only
    produces convex combinations, so child values stay within the parent
    range.  All updates round downward (//2), preserving the lower-bound
    property.
    """
    lo = int(B32.min())
    hi = int(B32.max())
    if max(abs(lo), abs(hi)) > (1 << 29):
        raise ArithmeticError(
            f"int32 split unsafe: min={lo} max={hi} exceeds 2^29"
        )
    X = np.moveaxis(B32, axis, 0)
    L = X.copy()
    R = X.copy()
    for k in range(1, len(X)):
        # Sum of two int32 values each bounded by 2^29 is bounded by 2^30,
        # which fits in int32.  Numpy computes the sum in int32.
        X = (X[1:] + X[:-1]) // 2
        L[k] = X[0]
        R[-1 - k] = X[-1]
    return np.moveaxis(L, 0, axis), np.moveaxis(R, 0, axis)


def split_guarded(B32, axis, guards):
    """Split an int32 Bernstein tensor along axis with overflow guards.

    Uses the fast int32 path when values are bounded by 2^29; otherwise
    falls back to int64 computation with downcast verification.
    """
    if not isinstance(B32, np.ndarray) or B32.dtype != np.dtype(np.int32):
        raise ArithmeticError("split input is not int32")
    if axis < 0 or axis >= B32.ndim or B32.shape[axis] < 2:
        raise ArithmeticError("degenerate split axis")
    guards.check("split-input")
    lo = int(B32.min())
    hi = int(B32.max())
    if max(abs(lo), abs(hi)) <= (1 << 29):
        L32, R32 = split_int32_fast(B32, axis)
    else:
        # Fall back to int64 for safety.
        B64 = B32.astype(np.int64)
        L64, R64 = split(B64, axis)
        for name, arr in (("L", L64), ("R", R64)):
            a_lo = int(arr.min())
            a_hi = int(arr.max())
            if a_lo < INT32_MIN or a_hi > INT32_MAX:
                raise ArithmeticError(
                    f"int32 downcast overflow in {name}: [{a_lo}, {a_hi}]"
                )
        L32 = L64.astype(np.int32)
        R32 = R64.astype(np.int32)
        assert np.array_equal(L32.astype(np.int64), L64)
        assert np.array_equal(R32.astype(np.int64), R64)
        del B64, L64, R64
    guards.check("split-output")
    return L32, R32


def choose_axis_fast(B, geo, lo, hi, guards):
    """Choose split axis by the negative-mass heuristic with prompt freeing.

    Computes the full de Casteljau split for each candidate axis, scores by
    (sum of negative minimums, negative count), and keeps only the best
    split.  Non-best splits are freed immediately.  Returns
    (axis, L, R, lo_L, hi_L, lo_R, hi_R) for the best axis, or
    (None, None, None, ...) if no axis can be split, or
    (-1, None, None, ...) if some axis split certifies both children.

    Peak memory during selection: input B + 2 child tensors + 2 temporary
    split tensors = 5 tensor sizes.
    """
    best_axis = None
    best_L = None
    best_R = None
    best_score = None
    for axis in range(B.ndim):
        if B.shape[axis] < 2:
            continue
        s = lo[axis] + hi[axis]
        if s % 2 != 0:
            continue  # odd width on grid; cannot split this axis
        L, R = split_guarded(B, axis, guards)
        score = (
            min(0, int(L.min())) + min(0, int(R.min())),
            -int(np.count_nonzero(L < 0) + np.count_nonzero(R < 0)),
        )
        if score == (0, 0):
            # Both children certified: free and signal early acceptance.
            del L, R
            if best_L is not None:
                del best_L, best_R
            return -1, None, None, None, None, None, None
        if best_score is None or score > best_score:
            if best_L is not None:
                del best_L, best_R
            best_L, best_R = L, R
            best_axis = axis
            best_score = score
        else:
            del L, R
    if best_axis is None:
        return None, None, None, None, None, None, None
    lo_L, hi_L, lo_R, hi_R = geo.split_box(lo, hi, best_axis)
    return best_axis, best_L, best_R, lo_L, hi_L, lo_R, hi_R


def check_coarse(root_B32, geo, max_depth=80, max_rss_mb=1800,
                 max_nodes=50_000_000, verbose=False):
    """Certify H_K >= 0 outside the exempted box.

    Parameters
    ----------
    root_B32 : np.ndarray (int32)
        Root Bernstein tensor, scaled so max|value| <= 2^29.
    geo : BoxGeometry
        Box geometry with the exempted central box.
    max_depth : int
        Maximum subdivision depth.
    max_rss_mb : int
        RSS guard limit in MiB.
    max_nodes : int
        Maximum number of node visits (circuit breaker).

    Returns
    -------
    dict with keys:
        status        : "PASS" | "PARTIAL" | "ERROR"
        certified     : int, number of sign-certified leaves
        deferred      : list of (lo, hi, depth) fully inside exempted box
        unanalyzed    : list of (lo, hi, depth, reason)
        max_depth_seen: int
        nodes_visited : int
        max_rss_bytes : int
        elapsed       : float seconds

    PASS means every leaf is either certified or deferred (fully inside the
    exempted box).  The union of certified boxes and the exempted box covers
    [0,1]^n, so H_K >= 0 on [0,1]^n \ exempted_box.
    """
    guards = MemoryGuard(max_rss_mb)
    started = time.monotonic()

    certified = 0
    deferred = []
    unanalyzed = []
    nodes_visited = 0
    max_depth_seen = 0

    lo0, hi0 = geo.root_box()
    # Stack entries: (tensor, lo, hi, depth)
    stack = [(root_B32, lo0, hi0, 0)]

    status = "PASS"
    try:
        while stack:
            B, lo, hi, depth = stack.pop()
            nodes_visited += 1
            max_depth_seen = max(max_depth_seen, depth)
            if nodes_visited > max_nodes:
                raise GuardTripped("node limit", lo, hi, depth)
            guards.check("node")

            # Sign certificate: all Bernstein coefficients nonnegative.
            if int(B.min()) >= 0:
                certified += 1
                del B
                continue

            # Fully inside exempted box: defer precisely.
            if geo.box_contains_exempt(lo, hi):
                deferred.append((lo, hi, depth))
                del B
                continue

            # Depth limit on a box not fully exempted.
            if depth >= max_depth:
                unanalyzed.append((lo, hi, depth, "depth"))
                status = "PARTIAL"
                del B
                continue

            # Choose split axis (negative-mass heuristic with prompt freeing).
            axis, L, R, lo_L, hi_L, lo_R, hi_R = choose_axis_fast(
                B, geo, lo, hi, guards
            )
            del B
            if axis is None:
                unanalyzed.append((lo, hi, depth, "unsplittable"))
                status = "PARTIAL"
                continue
            if axis == -1:
                # Some axis split certified both children.
                certified += 2
                continue

            # Push right first so left is processed first (DFS).
            stack.append((R, lo_R, hi_R, depth + 1))
            stack.append((L, lo_L, hi_L, depth + 1))

            if verbose and nodes_visited % 500 == 0:
                print(f"  nodes={nodes_visited} stack={len(stack)} "
                      f"depth={depth} certified={certified} "
                      f"deferred={len(deferred)} "
                      f"rss={guards.rss_bytes()/1e6:.0f}MB", flush=True)

    except MemoryError as e:
        # Record the current node as unanalyzed and drain the stack.
        status = "ERROR"
        unanalyzed.append((lo, hi, depth, f"memory:{e}"))
        for B, lo2, hi2, d2 in stack:
            unanalyzed.append((lo2, hi2, d2, "memory:stack"))
            del B
        stack.clear()
    except GuardTripped as e:
        status = "PARTIAL"
        unanalyzed.append((e.lo, e.hi, e.depth, e.reason))
        for B, lo2, hi2, d2 in stack:
            unanalyzed.append((lo2, hi2, d2, "guard:stack"))
            del B
        stack.clear()

    elapsed = time.monotonic() - started
    return {
        "status": status,
        "certified": certified,
        "deferred": deferred,
        "unanalyzed": unanalyzed,
        "max_depth_seen": max_depth_seen,
        "nodes_visited": nodes_visited,
        "max_rss_bytes": guards.max_rss_seen,
        "elapsed": elapsed,
    }


def format_box(geo, lo, hi):
    """Format a grid box as physical coordinate intervals for display."""
    phys = geo.box_to_physical(lo, hi)
    parts = []
    for a, b in phys:
        parts.append(f"[{float(a):.6f},{float(b):.6f}]")
    return " x ".join(parts)


def summarize(result, geo, label=""):
    """Print a human-readable summary of a check_coarse result."""
    print(f"=== {label} ===")
    print(f"status: {result['status']}")
    print(f"certified leaves: {result['certified']}")
    print(f"deferred (uncovered) boxes: {len(result['deferred'])}")
    print(f"unanalyzed boxes: {len(result['unanalyzed'])}")
    print(f"max depth seen: {result['max_depth_seen']}")
    print(f"nodes visited: {result['nodes_visited']}")
    print(f"max RSS: {result['max_rss_bytes']/1e6:.1f} MB")
    print(f"elapsed: {result['elapsed']:.1f}s")
    if result["deferred"]:
        print("deferred boxes (physical coordinates):")
        for lo, hi, depth in result["deferred"][:20]:
            print(f"  depth={depth} {format_box(geo, lo, hi)}")
        if len(result["deferred"]) > 20:
            print(f"  ... and {len(result['deferred']) - 20} more")
    if result["unanalyzed"]:
        print("unanalyzed boxes:")
        for lo, hi, depth, reason in result["unanalyzed"][:20]:
            print(f"  depth={depth} reason={reason} {format_box(geo, lo, hi)}")
        if len(result["unanalyzed"]) > 20:
            print(f"  ... and {len(result['unanalyzed']) - 20} more")
