#!/usr/bin/env python3
"""C1: Eight-cost INACTIVE-MULTIPLE full-cube certificate (all profit ratios free).

Adapts seven-cost verify_inactive_multiple.py to k=8 constants:
  K_+ = 454362/100000  (ceiling of witness odds * 10^5)
  j = 7 - r            (7 positive costs at k=8)
  r = 5                (exactly two inactive: j=2)

Same exact-integer Bernstein + de Casteljau method. Zero floats.
"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "seven-cost"))
from math import comb, prod
import numpy as np
import verify_inactive_multiple as vm

P = vm.P


def build_k8(r, k=454362, t=100000, total_positive=7):
    """Full k=8 polynomial with all profit ratios as free variables."""
    P.n = 2 * r + 1
    a = [P.var(i) for i in range(r)]
    s = P.var(r)
    h = P.var(2 * r)
    Y, A, q, w = 1 - s, P(0), P(1), h * s
    Z = []
    for i in range(r):
        E = 1 - Y + A - w
        U = 1 - q * Y
        G = A - Y + q * Y
        Z.append((E, U, G, Y * a[i]))
        q *= 1 - a[i]
        A += a[i] * Y
        if i < r - 1:
            Y *= P.var(r + 1 + i)
    M = 1 - q * (1 + A - w)
    B = t - q * k * A
    j = total_positive - r
    num, den = j ** (j + 1), (j + 1) ** (j + 1)
    B = B * M * t * den
    D = B * prod(E for E, *_ in Z)
    for i, (E, U, G, W) in enumerate(Z):
        R = t * M - q * (k + t) * G
        R = R * M * t * den + num * q * w * k * (t * M - q * k * (1 - h) * U)
        D += W * R * prod(row[0] for j2, row in enumerate(Z) if j2 != i)
    return D


def check_full(r, cuts, k=454362, t=100000, total_positive=7):
    t0 = time.time()
    poly = build_k8(r, k, t, total_positive)
    t1 = time.time()
    deg = tuple(max(m[j] for m in poly.d) for j in range(P.n))
    print(f"r={r} k={k} j={total_positive-r}: monomials={len(poly.d)} deg={deg} build={t1-t0:.2f}s", flush=True)
    b = poly.bernstein_lower()
    t2 = time.time()
    print(f"  Bernstein shape={b.shape} min={b.min()} conv={t2-t1:.2f}s", flush=True)
    count = md = 0
    for axis in cuts + [None]:
        if axis is None:
            left = b
        else:
            left, b = vm.split(b, axis)
        for idx in np.ndindex(left.shape[r + 1:2 * r]):
            n, d = vm.proof(left[(slice(None),) * (r + 1) + idx])
            count += n
            md = max(md, d)
    t3 = time.time()
    print(f"  PASS r={r} leaves={count} maxdepth={md} proof={t3-t2:.2f}s total={t3-t0:.2f}s", flush=True)
    return count, md


if __name__ == "__main__":
    r = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    # Profit-ratio axes are r+1 .. 2r-1 (0-indexed). For r=5: axes 6,7,8,9.
    # Follow the seven-cost pattern: r=3 uses [4,5]*2, r=4 uses [5,6,7]*3.
    # For r=5, try [6,7,8,9]*3.
    if r == 5:
        cuts = [6, 7, 8, 9] * 3
    elif r == 4:
        cuts = [5, 6, 7] * 3
    elif r == 3:
        cuts = [4, 5] * 2
    else:
        cuts = []
    check_full(r, cuts)
