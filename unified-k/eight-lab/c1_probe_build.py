#!/usr/bin/env python3
"""Probe: build the k=8 INACTIVE-MULTIPLE polynomial for various r, report sizes.

Eight-cost constants: K_+ = 454362/100000 (ceiling of witness odds*10^5),
j = 7 - r (7 positive costs at k=8).
"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "seven-cost"))
from math import prod
import verify_inactive_multiple as vm


def build_k8(r, k=454362, t=100000, total_positive=7):
    """Same polynomial as seven-cost build(r) but with k=8 constants.

    total_positive = number of positive costs (6 for k=7, 7 for k=8).
    j = total_positive - r = number of inactive positive costs.
    """
    P = vm.P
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


if __name__ == "__main__":
    r = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    t0 = time.time()
    p = build_k8(r)
    t1 = time.time()
    deg = tuple(max(m[j] for m in p.d) for j in range(vm.P.n))
    scale = sum(abs(v) for v in p.d.values())
    print(f"r={r}: monomials={len(p.d)} deg={deg}")
    print(f"  build={t1-t0:.2f}s scale={scale}")
    print(f"  scale bits={scale.bit_length()}")
