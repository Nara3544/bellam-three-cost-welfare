#!/usr/bin/env python3
"""
Independent reimplementation of the order-dual-cover DP (README section 2).
Uses mpmath with 50-digit precision. Derivatives via forward-mode AD.

Part B: recompute the bound independently and compare with cover.cpp.
"""
import mpmath as mp
import sys, subprocess, math

mp.mp.dps = 50

T = mp.mpf(448146) / 100000
N = 6

# ---- Forward-mode AD dual number: (value, d/dx, d2/dx2) ----
class D:
    def __init__(self, v, d=None, e=None):
        self.v = v if isinstance(v, mp.mpf) else mp.mpf(v)
        self.d = d if d is not None else mp.mpf(0)
        self.e = e if e is not None else mp.mpf(0)
    def __add__(self, o):
        o = o if isinstance(o, D) else D(o)
        return D(self.v + o.v, self.d + o.d, self.e + o.e)
    __radd__ = __add__
    def __sub__(self, o):
        o = o if isinstance(o, D) else D(o)
        return D(self.v - o.v, self.d - o.d, self.e - o.e)
    def __rsub__(self, o):
        return D(o) - self
    def __neg__(self):
        return D(-self.v, -self.d, -self.e)
    def __mul__(self, o):
        o = o if isinstance(o, D) else D(o)
        return D(self.v * o.v,
                 self.d * o.v + self.v * o.d,
                 self.e * o.v + 2 * self.d * o.d + self.v * o.e)
    __rmul__ = __mul__
    def __truediv__(self, o):
        o = o if isinstance(o, D) else D(o)
        b2 = o.v * o.v
        b3 = b2 * o.v
        num_d = self.d * o.v - self.v * o.d
        num_e = self.e * o.v - self.v * o.e
        return D(self.v / o.v,
                 num_d / b2,
                 num_e / b2 - 2 * o.d * num_d / b3)
    def __rtruediv__(self, o):
        return D(o) / self

def dexp(x):
    ev = mp.exp(x.v)
    return D(ev, x.d * ev, (x.e + x.d * x.d) * ev)

def dsq(x):
    return D(x.v * x.v, 2 * x.v * x.d, 2 * (x.d * x.d + x.v * x.e))

# ---- Reward G_i (returns G_i + nu*y, same as Gfun in cover.cpp) ----
def Gfun(i, s, om, la, mu, th, pi, et, nu):
    one = D(1)
    Y1 = one - s
    w = om * s
    A = one - om
    q = dexp(D(0) - la)
    y = Y1 * et
    P = dexp(D(0) - la * pi)
    m = dexp(la) - one + w - Y1 * N * (one - dexp(D(0) - la / N)) + mu
    Py = P * y
    U = one - Py
    H = U - w
    S = D(0)
    if i > 0:
        S = Y1 * i * (one - dexp(D(0) - la * pi / i))
    num = T * (one - y + S - w) - m + D(2) * T * w * (T * A * U * dsq(th) / m - one) * (one - th)
    return q * y * num / H + D(nu) * y

# ---- Grid (same as C++) ----
def make_grid(n, ny):
    p = [mp.power(mp.mpf(k) / n, mp.mpf('1.3')) for k in range(n + 1)]
    p[n] = mp.mpf(1)
    e = [1 - mp.power(mp.mpf(ny - k) / ny, mp.mpf('1.5')) for k in range(ny + 1)]
    e[0] = mp.mpf(0)
    e[ny] = mp.mpf(1)
    return p, e

# ---- R(o) ----
def Rlow(s, om, la, mu, th):
    return (1 - s) * N * (1 - mp.exp(-la / N)) - mu

# ---- Plain DP at a corner point (no remainders) ----
def dp_plain(corner, p_grid, e_grid, nu):
    s, om, la, mu, th = corner
    n = len(p_grid) - 1
    M = len(e_grid) - 1
    
    # V_next[v][e] = V_{i+1}(pi_v, eta_e)
    V_next = [[mp.mpf(0) for _ in range(M + 1)] for _ in range(n + 1)]
    
    for i in range(N - 1, 0, -1):
        V_cur = [[mp.mpf('-inf') for _ in range(M + 1)] for _ in range(n + 1)]
        for u in range(n + 1):
            pi_u = p_grid[u]
            v0 = n if i == N - 1 else max(0, u - 1)
            for e_idx in range(M + 1):
                et_e = e_grid[e_idx]
                best = mp.mpf('-inf')
                for v in range(v0, n + 1):
                    pi_v = p_grid[v]
                    a_val = 1 - mp.exp(-la * (pi_v - pi_u))
                    g = Gfun(i, D(s), D(om), D(la), D(mu), D(th), D(pi_u), D(et_e), nu)
                    total = a_val * g.v + V_next[v][e_idx]
                    if total > best:
                        best = total
                V_cur[u][e_idx] = best
        # Monotone in eta
        for u in range(n + 1):
            for e_idx in range(1, M + 1):
                if V_cur[u][e_idx] < V_cur[u][e_idx - 1]:
                    V_cur[u][e_idx] = V_cur[u][e_idx - 1]
        V_next = V_cur
    
    # Stage 0: pi=0, eta=1
    best = mp.mpf('-inf')
    g0 = Gfun(0, D(s), D(om), D(la), D(mu), D(th), D(0), D(1), nu)
    for v in range(n + 1):
        pi_v = p_grid[v]
        a_val = 1 - mp.exp(-la * pi_v)
        total = a_val * g0.v + V_next[v][M]
        if total > best:
            best = total
    return best

# ---- Second derivative of reward w.r.t. each coordinate at a point ----
# Returns dict coord -> -d2(reward)/dcoord^2 (we want sup of this)
def neg_second_derivs(i, s, om, la, mu, th, pi, dpi, et, nu):
    """Compute -d2(a*G)/dx^2 for each coordinate x at the given point."""
    result = {}
    a_val = 1 - mp.exp(-la * (dpi - pi))
    
    # Coordinate: s (index 0)
    x = [D(s), D(om), D(la), D(mu), D(th), D(pi), D(et)]
    x[0] = D(s, mp.mpf(1), mp.mpf(0))
    g = Gfun(i, *x, nu)
    result['s'] = -(a_val * g.e)
    
    # om (index 1)
    x = [D(s), D(om), D(la), D(mu), D(th), D(pi), D(et)]
    x[1] = D(om, mp.mpf(1), mp.mpf(0))
    g = Gfun(i, *x, nu)
    result['om'] = -(a_val * g.e)
    
    # la (index 2): both a and G depend on la
    x = [D(s), D(om), D(la), D(mu), D(th), D(pi), D(et)]
    x[2] = D(la, mp.mpf(1), mp.mpf(0))
    g = Gfun(i, *x, nu)
    dl = dpi - pi
    da_dla = dl * mp.exp(-la * dl)
    d2a_dla2 = -dl * dl * mp.exp(-la * dl)
    d2_reward = d2a_dla2 * g.v + 2 * da_dla * g.d + a_val * g.e
    result['la'] = -d2_reward
    
    # mu (index 3)
    x = [D(s), D(om), D(la), D(mu), D(th), D(pi), D(et)]
    x[3] = D(mu, mp.mpf(1), mp.mpf(0))
    g = Gfun(i, *x, nu)
    result['mu'] = -(a_val * g.e)
    
    # th (index 4)
    x = [D(s), D(om), D(la), D(mu), D(th), D(pi), D(et)]
    x[4] = D(th, mp.mpf(1), mp.mpf(0))
    g = Gfun(i, *x, nu)
    result['th'] = -(a_val * g.e)
    
    # pi (index 5): both a and G depend on pi
    x = [D(s), D(om), D(la), D(mu), D(th), D(pi), D(et)]
    x[5] = D(pi, mp.mpf(1), mp.mpf(0))
    g = Gfun(i, *x, nu)
    da_dpi = -la * mp.exp(-la * (dpi - pi))
    d2a_dpi2 = -la * la * mp.exp(-la * (dpi - pi))
    d2_reward = d2a_dpi2 * g.v + 2 * da_dpi * g.d + a_val * g.e
    result['pi'] = -d2_reward
    
    # dpi: only a depends on dpi
    # d2a/d(dpi)^2 = -la^2 * exp(-la*(dpi-pi))
    d2a_ddpi2 = -la * la * mp.exp(-la * (dpi - pi))
    g_val = Gfun(i, D(s), D(om), D(la), D(mu), D(th), D(pi), D(et), nu)
    result['dpi'] = -(d2a_ddpi2 * g_val.v)
    
    # et (index 6): only G depends on et
    x = [D(s), D(om), D(la), D(mu), D(th), D(pi), D(et)]
    x[6] = D(et, mp.mpf(1), mp.mpf(0))
    g = Gfun(i, *x, nu)
    result['et'] = -(a_val * g.e)
    
    return result

# ---- Compute node remainders ----
# For each stage i and each node (u,v,e), compute the max remainder
# over all adjacent cells.
def compute_node_remainders(box, p_grid, e_grid, nu, n_samples=3):
    """
    Returns rn[i][u][v][e] = remainder at node (u,v,e) for stage i.
    For i=0: rn[0][v] (only v index, since pi=0, eta=1 fixed).
    """
    s_lo, s_hi, om_lo, om_hi, la_lo, la_hi, mu_lo, mu_hi, th_lo, th_hi = box
    n = len(p_grid) - 1
    M = len(e_grid) - 1
    
    rn = []
    for i in range(N):
        if i == 0:
            rn.append([mp.mpf(0) for _ in range(n + 1)])
            continue
        # rn[i][u][v][e]
        r = [[[mp.mpf(0) for _ in range(M + 1)] for _ in range(n + 1)] for _ in range(n + 1)]
        rn.append(r)
    
    # For each stage i, each cell (c,d,e), compute remainder and propagate to nodes
    for i in range(N):
        nc = 1 if i == 0 else n
        ne = 1 if i == 0 else M
        
        for c in range(nc):
            # pi interval for this cell
            if i == 0:
                p_lo, p_hi = mp.mpf(0), p_grid[1]
            else:
                p_lo, p_hi = p_grid[c], p_grid[c + 1]
            
            for e_cell in range(ne):
                # eta interval for this cell
                if i == 0:
                    et_lo, et_hi = mp.mpf(0), e_grid[1]
                else:
                    et_lo, et_hi = e_grid[e_cell], e_grid[e_cell + 1]
                
                d0 = n if i == N - 1 else c
                d1 = n if i == N - 1 else n - 1
                
                for d in range(d0, d1 + 1):
                    # pi' interval for this cell
                    if d < n:
                        dpi_lo, dpi_hi = p_grid[d], p_grid[d + 1]
                    else:
                        dpi_lo, dpi_hi = p_grid[n], mp.mpf(1)
                    
                    # Sample points in this cell to bound second derivatives
                    max_neg = {k: mp.mpf(0) for k in ['s','om','la','mu','th','pi','dpi','et']}
                    for a in range(n_samples):
                        for b in range(n_samples):
                            for cc in range(n_samples):
                                fs = mp.mpf(a) / (n_samples - 1) if n_samples > 1 else mp.mpf('0.5')
                                fp = mp.mpf(b) / (n_samples - 1) if n_samples > 1 else mp.mpf('0.5')
                                fe = mp.mpf(cc) / (n_samples - 1) if n_samples > 1 else mp.mpf('0.5')
                                
                                s_v = s_lo + (s_hi - s_lo) * fs
                                om_v = om_lo + (om_hi - om_lo) * fs
                                la_v = la_lo + (la_hi - la_lo) * fs
                                mu_v = mu_lo + (mu_hi - mu_lo) * fs
                                th_v = th_lo + (th_hi - th_lo) * fs
                                pi_v = p_lo + (p_hi - p_lo) * fp
                                dpi_v = dpi_lo + (dpi_hi - dpi_lo) * fp
                                et_v = et_lo + (et_hi - et_lo) * fe
                                
                                nd = neg_second_derivs(i, s_v, om_v, la_v, mu_v, th_v, pi_v, dpi_v, et_v, nu)
                                for k in max_neg:
                                    if nd[k] > max_neg[k]:
                                        max_neg[k] = nd[k]
                    
                    # Compute h^2/8 * max(0, sup(-d2f/dx2)) for each coordinate
                    h_s = s_hi - s_lo
                    h_om = om_hi - om_lo
                    h_la = la_hi - la_lo
                    h_mu = mu_hi - mu_lo
                    h_th = th_hi - th_lo
                    h_pi = p_hi - p_lo
                    h_dpi = dpi_hi - dpi_lo
                    h_et = et_hi - et_lo
                    
                    rem = (h_s**2/8) * max(mp.mpf(0), max_neg['s'])
                    rem += (h_om**2/8) * max(mp.mpf(0), max_neg['om'])
                    rem += (h_la**2/8) * max(mp.mpf(0), max_neg['la'])
                    rem += (h_mu**2/8) * max(mp.mpf(0), max_neg['mu'])
                    rem += (h_th**2/8) * max(mp.mpf(0), max_neg['th'])
                    rem += (h_pi**2/8) * max(mp.mpf(0), max_neg['pi'])
                    rem += (h_dpi**2/8) * max(mp.mpf(0), max_neg['dpi'])
                    rem += (h_et**2/8) * max(mp.mpf(0), max_neg['et'])
                    
                    # Propagate to adjacent nodes
                    if i == 0:
                        for v_node in [d, min(d + 1, n)]:
                            if rem > rn[0][v_node]:
                                rn[0][v_node] = rem
                    else:
                        for u_node in [c, c + 1]:
                            for v_node in [d, min(d + 1, n)]:
                                for e_node in [e_cell, e_cell + 1]:
                                    if rem > rn[i][u_node][v_node][e_node]:
                                        rn[i][u_node][v_node][e_node] = rem
    
    return rn

# ---- DP with remainders ----
def dp_with_remainders(corner, p_grid, e_grid, nu, rn):
    s, om, la, mu, th = corner
    n = len(p_grid) - 1
    M = len(e_grid) - 1
    
    V_next = [[mp.mpf(0) for _ in range(M + 1)] for _ in range(n + 1)]
    
    for i in range(N - 1, 0, -1):
        V_cur = [[mp.mpf('-inf') for _ in range(M + 1)] for _ in range(n + 1)]
        for u in range(n + 1):
            pi_u = p_grid[u]
            v0 = n if i == N - 1 else max(0, u - 1)
            for e_idx in range(M + 1):
                et_e = e_grid[e_idx]
                best = mp.mpf('-inf')
                for v in range(v0, n + 1):
                    pi_v = p_grid[v]
                    a_val = 1 - mp.exp(-la * (pi_v - pi_u))
                    g = Gfun(i, D(s), D(om), D(la), D(mu), D(th), D(pi_u), D(et_e), nu)
                    rem = rn[i][u][v][e_idx]
                    total = a_val * g.v + rem + V_next[v][e_idx]
                    if total > best:
                        best = total
                V_cur[u][e_idx] = best
        for u in range(n + 1):
            for e_idx in range(1, M + 1):
                if V_cur[u][e_idx] < V_cur[u][e_idx - 1]:
                    V_cur[u][e_idx] = V_cur[u][e_idx - 1]
        V_next = V_cur
    
    # Stage 0
    best = mp.mpf('-inf')
    g0 = Gfun(0, D(s), D(om), D(la), D(mu), D(th), D(0), D(1), nu)
    for v in range(n + 1):
        pi_v = p_grid[v]
        a_val = 1 - mp.exp(-la * pi_v)
        rem = rn[0][v]
        total = a_val * g0.v + rem + V_next[v][M]
        if total > best:
            best = total
    return best

# ---- Main bound computation ----
def compute_bound(box, n, ny, nu):
    p_grid, e_grid = make_grid(n, ny)
    s_lo, s_hi, om_lo, om_hi, la_lo, la_hi, mu_lo, mu_hi, th_lo, th_hi = box
    
    corners = []
    for c in range(32):
        corner = (
            mp.mpf(s_hi if (c >> 0) & 1 else s_lo),
            mp.mpf(om_hi if (c >> 1) & 1 else om_lo),
            mp.mpf(la_hi if (c >> 2) & 1 else la_lo),
            mp.mpf(mu_hi if (c >> 3) & 1 else mu_lo),
            mp.mpf(th_hi if (c >> 4) & 1 else th_lo),
        )
        corners.append(corner)
    
    # Compute node remainders (same for all corners since they depend on the box)
    print("  Computing node remainders...", file=sys.stderr)
    rn = compute_node_remainders(box, p_grid, e_grid, nu)
    
    plain_max = mp.mpf('-inf')
    bound_max = mp.mpf('-inf')
    
    for idx, corner in enumerate(corners):
        v_plain = dp_plain(corner, p_grid, e_grid, nu)
        r_val = Rlow(*corner)
        total_plain = v_plain - nu * r_val
        if total_plain > plain_max:
            plain_max = total_plain
        
        v_bound = dp_with_remainders(corner, p_grid, e_grid, nu, rn)
        total_bound = v_bound - nu * r_val
        if total_bound > bound_max:
            bound_max = total_bound
    
    return plain_max, bound_max

if __name__ == '__main__':
    boxes = [
        ((0.054, 0.062, 0.0, 0.02, 0.5, 0.55, 0.0, 0.03, 0.9, 1.0), 1.9531, "critical"),
        ((0.0701, 0.0750, 0.1432, 0.1596, 0.3430, 0.3736, 0.0, 0.0080, 0.7703, 0.7794), 1.3125, "box1"),
        ((0.0783, 0.0803, 0.0, 0.0186, 0.5174, 0.5367, 0.0, 0.0202, 0.8590, 0.9115), 1.3779, "box2"),
    ]
    
    n, ny = 10, 6
    for box, nu, name in boxes:
        print(f"\n=== {name}: grid {n}x{ny}, nu={nu} ===")
        plain, bound = compute_bound(box, n, ny, nu)
        print(f"  plain: {float(plain):.6f}")
        print(f"  bound: {float(bound):.6f}")
