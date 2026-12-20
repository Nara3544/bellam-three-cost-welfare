#!/usr/bin/env python3
"""Run the coarse localization checker on the real eight-cost instance.

Usage:
    python3 -B outer_run.py [--radius R] [--max-depth D] [--max-rss-mb M]
                            [--grid-bits G] [--k-prime K] [--t T]
                            [--output FILE]

Default: K=454/100 (odds 4.54), radius=1/50 (0.02), max_depth=60,
max_rss_mb=1800, grid_bits=40.
"""
import sys
import json
import argparse
import time

sys.dont_write_bytecode = True

if not __debug__:
    raise RuntimeError("enable assertions; never run with -O")

import numpy as np
from fractions import Fraction as Q

from outer_poly import (
    build_diagonal, exact_tensor, make_default_geometry,
    rounded_center_4dp, default_center,
)
from outer_check import (
    check_coarse, rescale_to_int32, summarize, format_box,
)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--radius", type=str, default="1/50",
                        help="exempted box radius as a fraction (e.g. 1/50)")
    parser.add_argument("--max-depth", type=int, default=60)
    parser.add_argument("--max-rss-mb", type=int, default=1800)
    parser.add_argument("--grid-bits", type=int, default=40)
    parser.add_argument("--k-prime", type=int, default=454)
    parser.add_argument("--t", type=int, default=100)
    parser.add_argument("--max-nodes", type=int, default=50_000_000)
    parser.add_argument("--output", type=str, default=None)
    parser.add_argument("--full-center", action="store_true",
                        help="use full-precision A2 CENTER instead of 4-dp rounded")
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()

    radius = Q(args.radius)
    k_prime, t = args.k_prime, args.t
    m = 7
    n = m + 1

    print(f"=== outer_run.py: m={m} K={k_prime}/{t}={k_prime/t:.6f} ===")
    print(f"radius={float(radius):.6f} max_depth={args.max_depth} "
          f"grid_bits={args.grid_bits} max_rss={args.max_rss_mb}MB")

    # Build polynomial
    started = time.monotonic()
    print("Building polynomial...", flush=True)
    F = build_diagonal(m, k_prime, t)
    deg = tuple(max(z) for z in zip(*F.d))
    print(f"  monomials: {len(F.d)}", flush=True)
    print(f"  degrees: {deg}", flush=True)
    print(f"  build time: {time.monotonic()-started:.1f}s", flush=True)

    # Convert to Bernstein tensor
    print("Converting to Bernstein tensor...", flush=True)
    B64 = exact_tensor(F)
    print(f"  shape: {B64.shape}", flush=True)
    print(f"  min: {B64.min()}, max: {B64.max()}", flush=True)
    print(f"  negative entries: {np.count_nonzero(B64 < 0)} / {B64.size}",
          flush=True)

    # Rescale to int32
    B32 = rescale_to_int32(B64, target_bits=29)
    print(f"  int32 min: {B32.min()}, max: {B32.max()}", flush=True)
    del B64
    print(f"  conversion time: {time.monotonic()-started:.1f}s", flush=True)

    # Geometry
    if args.full_center:
        center = default_center()
    else:
        center = rounded_center_4dp()
    geo = make_default_geometry(m=m, radius=radius,
                                grid_bits=args.grid_bits, center=center)
    print(f"  center: {[float(c) for c in geo.center]}", flush=True)
    print(f"  exempt_lo: {geo.exempt_lo}", flush=True)
    print(f"  exempt_hi: {geo.exempt_hi}", flush=True)

    # Run checker
    print("Running checker...", flush=True)
    result = check_coarse(
        B32, geo,
        max_depth=args.max_depth,
        max_rss_mb=args.max_rss_mb,
        max_nodes=args.max_nodes,
        verbose=args.verbose,
    )
    summarize(result, geo, f"m={m} K={k_prime}/{t} radius={float(radius):.4f}")

    # Save results
    if args.output:
        out = {
            "k_prime": k_prime,
            "t": t,
            "m": m,
            "radius": str(radius),
            "max_depth": args.max_depth,
            "grid_bits": args.grid_bits,
            "center": [str(c) for c in geo.center],
            "exempt_lo": geo.exempt_lo,
            "exempt_hi": geo.exempt_hi,
            "status": result["status"],
            "certified": result["certified"],
            "deferred_count": len(result["deferred"]),
            "deferred": [
                {"lo": list(lo), "hi": list(hi), "depth": depth}
                for lo, hi, depth in result["deferred"]
            ],
            "unanalyzed_count": len(result["unanalyzed"]),
            "unanalyzed": [
                {"lo": list(lo), "hi": list(hi), "depth": depth,
                 "reason": reason}
                for lo, hi, depth, reason in result["unanalyzed"]
            ],
            "max_depth_seen": result["max_depth_seen"],
            "nodes_visited": result["nodes_visited"],
            "max_rss_bytes": result["max_rss_bytes"],
            "elapsed": result["elapsed"],
        }
        with open(args.output, "w") as f:
            json.dump(out, f, indent=2)
        print(f"Results written to {args.output}")

    return 0 if result["status"] == "PASS" else 2


if __name__ == "__main__":
    sys.exit(main())
