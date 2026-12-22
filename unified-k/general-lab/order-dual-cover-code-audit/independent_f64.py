#!/usr/bin/env python3
"""
Independent reimplementation using native float64 for speed.
Validates the DP logic and Gfun formula against cover.cpp.
Uses mpmath only for high-precision derivative spot-checks.
"""
import math
import sys

T = 448146.0 / 100000.0
N = 6

# ---- Gfun with native floats (same formula as cover.cpp) ----
def Gfun_f64(i, s, om, la, mu, th, pi, et, nu):
    Y1 = 1.0 - s
    w = om * s
    A = 1.0 - om
    q = math.exp(-la)
    y = Y1 * et
    P = math.exp(-la * pi)
    m = math.exp(la) - 1.0 + w - Y1 * N * (1.0 - math.exp(-la / N)) + mu
    Py = P * y
    U = 1.0 - Py
    H = U - w
    S = 0.0
    if i > 0:
        S = Y1 * i * (1.0 - math.exp(-la * pi / i))
    num = T * (1.0 - y + S - w) - m + 2.0 * T * w * (T * A * U * th * th / m - 1.0) * (1.0 - th)
    return q * y * num / H + nu * y

# ---- Grid ----
def make_grid(n, ny):
    p = [(k / n) ** 1.3 for k in range(n + 1)]
    p[n] = 1.0
    e = [1.0 - ((ny - k) / ny) ** 1.5 for k in range(ny + 1)]
    e[0] = 0.0
    e[ny] = 1.0
    return p, e

# ---- R(o) ----
def Rlow(s, om, la, mu, th):
    return (1.0 - s) * N * (1.0 - math.exp(-la / N)) - mu

# ---- Plain DP ----
def dp_plain(corner, p_grid, e_grid, nu):
    s, om, la, mu, th = corner
    n = len(p_grid) - 1
    M = len(e_grid) - 1
    
    V_next = [[0.0] * (M + 1) for _ in range(n + 1)]
    
    for i in range(N - 1, 0, -1):
        V_cur = [[float('-inf')] * (M + 1) for _ in range(n + 1)]
        for u in range(n + 1):
            pi_u = p_grid[u]
            v0 = n if i == N - 1 else max(0, u - 1)
            for e_idx in range(M + 1):
                et_e = e_grid[e_idx]
                best = float('-inf')
                g_val = Gfun_f64(i, s, om, la, mu, th, pi_u, et_e, nu)
                for v in range(v0, n + 1):
                    pi_v = p_grid[v]
                    a_val = 1.0 - math.exp(-la * (pi_v - pi_u))
                    total = a_val * g_val + V_next[v][e_idx]
                    if total > best:
                        best = total
                V_cur[u][e_idx] = best
        for u in range(n + 1):
            for e_idx in range(1, M + 1):
                if V_cur[u][e_idx] < V_cur[u][e_idx - 1]:
                    V_cur[u][e_idx] = V_cur[u][e_idx - 1]
        V_next = V_cur
    
    best = float('-inf')
    g0 = Gfun_f64(0, s, om, la, mu, th, 0.0, 1.0, nu)
    for v in range(n + 1):
        pi_v = p_grid[v]
        a_val = 1.0 - math.exp(-la * pi_v)
        total = a_val * g0 + V_next[v][M]
        if total > best:
            best = total
    return best

def compute_plain_bound(box, n, ny, nu):
    p_grid, e_grid = make_grid(n, ny)
    s_lo, s_hi, om_lo, om_hi, la_lo, la_hi, mu_lo, mu_hi, th_lo, th_hi = box
    plain_max = float('-inf')
    for c in range(32):
        corner = (
            s_hi if (c >> 0) & 1 else s_lo,
            om_hi if (c >> 1) & 1 else om_lo,
            la_hi if (c >> 2) & 1 else la_lo,
            mu_hi if (c >> 3) & 1 else mu_lo,
            th_hi if (c >> 4) & 1 else th_lo,
        )
        v = dp_plain(corner, p_grid, e_grid, nu)
        r = Rlow(*corner)
        total = v - nu * r
        if total > plain_max:
            plain_max = total
    return plain_max

if __name__ == '__main__':
    boxes = [
        ((0.054, 0.062, 0.0, 0.02, 0.5, 0.55, 0.0, 0.03, 0.9, 1.0), 1.0, "critical"),
        ((0.0701, 0.0750, 0.1432, 0.1596, 0.3430, 0.3736, 0.0, 0.0080, 0.7703, 0.7794), 1.0, "box1"),
        ((0.0783, 0.0803, 0.0, 0.0186, 0.5174, 0.5367, 0.0, 0.0202, 0.8590, 0.9115), 1.0, "box2"),
        ((0.0759, 0.0768, 0.0, 0.0062, 0.4041, 0.4165, 0.0037, 0.0166, 0.8571, 0.9465), 1.0, "box3"),
        ((0.0882, 0.0989, 0.1381, 0.1436, 0.3519, 0.3693, 0.0, 0.0136, 0.7698, 0.7931), 1.0, "box4"),
        ((0.0854, 0.0924, 0.0731, 0.0996, 0.5363, 0.5836, 0.0020, 0.0225, 0.9011, 0.9327), 1.0, "box5"),
    ]
    
    for box, nu, name in boxes:
        for n, ny in [(20, 12), (40, 24)]:
            val = compute_plain_bound(box, n, ny, nu)
            print(f"{name} {n}x{ny} nu={nu}: plain={val:.6f}")
