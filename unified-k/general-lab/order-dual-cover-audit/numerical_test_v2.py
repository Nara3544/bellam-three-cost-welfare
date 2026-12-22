#!/usr/bin/env python3
"""
Independent numerical test of order-dual-cover claims.
Own implementation, no imports from the repo.

Key test: verify the interpolation Lemma bound on the actual reward function.
For a product cell, check:
  f(x) <= multilinear_interpolant(f at vertices) + sum_k (h_k^2/8) * sup_cell(-d_k^2 f)_+

Also test: with e_i set to the cell remainder at each node, g <= 0.
"""
import math
import random
import sys

T = 4.48146
N = 6

BOX1 = {'s': (0.055, 0.060), 'om': (0.0, 0.01), 'la': (0.52, 0.54), 'mu': (0.03, 0.05), 'th': (0.95, 1.0)}
BOX2 = {'s': (0.084, 0.089), 'om': (0.025, 0.035), 'la': (0.51, 0.53), 'mu': (0.0, 0.005), 'th': (0.77, 0.80)}
BOX3 = {'s': (0.07, 0.08), 'om': (0.0, 0.02), 'la': (0.50, 0.55), 'mu': (0.0, 0.02), 'th': (0.85, 0.95)}
BOX4 = {'s': (0.06, 0.07), 'om': (0.01, 0.03), 'la': (0.52, 0.56), 'mu': (0.01, 0.03), 'th': (0.88, 0.95)}
BOX5 = {'s': (0.08, 0.09), 'om': (0.0, 0.04), 'la': (0.50, 0.54), 'mu': (0.0, 0.01), 'th': (0.75, 0.85)}


def m_low(s, om, la):
    q = math.exp(-la)
    w = om * s
    return 1.0/q - 1.0 + w - (1.0-s)*N*(1.0 - q**(1.0/N))


def reward(i, s, om, la, mu, th, pi, pi_next, eta, nu):
    """Stage reward rho_i = a * G_i + nu * a * y."""
    q = math.exp(-la)
    w = om * s
    A = 1.0 - om
    Y1 = 1.0 - s
    y = Y1 * eta
    P = math.exp(-la * pi)
    
    m = m_low(s, om, la) + mu
    U = 1.0 - P * y
    H = U - w
    if H <= 1e-15:
        return None  # inadmissible
    
    if i > 0:
        S = Y1 * i * (1.0 - math.exp(-la * pi / i))
    else:
        S = 0.0
    
    z = T * A * U / m
    phi_term = 2.0 * T * w * (z * th * th - 1.0) * (1.0 - th)
    num = T * (1.0 - y + S - w) - m + phi_term
    
    a = 1.0 - math.exp(-la * (pi_next - pi))
    G = q * y * num / H
    return a * G + nu * a * y


def cell_remainder(i, box, pi_lo, pi_hi, pn_lo, pn_hi, eta_lo, eta_hi, nu, n_samples=500):
    """
    Estimate sum_k (h_k^2/8) * sup_cell(-d_k^2 rho_i)_+ via finite differences.
    Cell is in (s, om, la, mu, th, pi, pi_next, eta) - 8 dimensions.
    """
    dims = [
        ('s', box['s']), ('om', box['om']), ('la', box['la']),
        ('mu', box['mu']), ('th', box['th']),
        ('pi', (pi_lo, pi_hi)), ('pn', (pn_lo, pn_hi)), ('eta', (eta_lo, eta_hi)),
    ]
    
    rng = random.Random(12345 + i)
    total = 0.0
    eps = 1e-5
    
    for _ in range(n_samples):
        vals = {}
        for name, (lo, hi) in dims:
            vals[name] = rng.uniform(lo, hi)
        
        def f(**kwargs):
            v = dict(vals)
            v.update(kwargs)
            r = reward(i, v['s'], v['om'], v['la'], v['mu'], v['th'],
                      v['pi'], v['pn'], v['eta'], nu)
            return r if r is not None else 0.0
        
        f0 = f()
        cell_total = 0.0
        
        for name, (lo, hi) in dims:
            h = hi - lo
            if h <= 0:
                continue
            fp = f(**{name: vals[name] + eps})
            fm = f(**{name: vals[name] - eps})
            d2 = (fp - 2*f0 + fm) / (eps*eps)
            cell_total += (h*h/8.0) * max(0.0, -d2)
        
        total = max(total, cell_total)
    
    return total


def multilinear_interp_2d(f00, f01, f10, f11, tx, ty):
    """Bilinear interpolation."""
    return (1-tx)*(1-ty)*f00 + (1-tx)*ty*f01 + tx*(1-ty)*f10 + tx*ty*f11


def test_lemma_on_reward(box, name, n_cells=20, n_points_per_cell=500):
    """
    Test the interpolation Lemma on the reward function rho_i.
    For each random cell, check:
      rho_i(x) <= multilinear_interpolant(rho_i at vertices) + remainder
    """
    print(f"\n=== Lemma test on reward: {name} ===")
    rng = random.Random(777)
    nu = 1.0
    total_violations = 0
    worst_slack = float('inf')
    
    for cell_idx in range(n_cells):
        i = rng.randint(1, N)
        
        # Random cell in path coordinates
        pi_lo = rng.uniform(0, 0.8)
        pi_hi = min(1.0, pi_lo + rng.uniform(0.05, 0.2))
        pn_lo = rng.uniform(pi_lo, 0.9)
        pn_hi = min(1.0, pn_lo + rng.uniform(0.05, 0.1))
        eta_lo = rng.uniform(0, 0.8)
        eta_hi = min(1.0, eta_lo + rng.uniform(0.05, 0.2))
        
        # Compute remainder for this cell
        rem = cell_remainder(i, box, pi_lo, pi_hi, pn_lo, pn_hi, eta_lo, eta_hi, nu, n_samples=200)
        
        # Vertex values of rho_i (8 dimensions => 256 vertices, but we only vary
        # the outer box corners and path cell corners)
        # For simplicity, fix outer at center and vary only path coords
        s_c = (box['s'][0] + box['s'][1]) / 2
        om_c = (box['om'][0] + box['om'][1]) / 2
        la_c = (box['la'][0] + box['la'][1]) / 2
        mu_c = (box['mu'][0] + box['mu'][1]) / 2
        th_c = (box['th'][0] + box['th'][1]) / 2
        
        # 8 vertices from (pi, pn, eta) corners
        vertices = {}
        for pi_v in [pi_lo, pi_hi]:
            for pn_v in [pn_lo, pn_hi]:
                for eta_v in [eta_lo, eta_hi]:
                    r = reward(i, s_c, om_c, la_c, mu_c, th_c, pi_v, pn_v, eta_v, nu)
                    vertices[(pi_v, pn_v, eta_v)] = r if r is not None else 0.0
        
        # Test random points in the cell
        for _ in range(n_points_per_cell):
            pi = rng.uniform(pi_lo, pi_hi)
            pn = rng.uniform(pn_lo, pn_hi)
            eta = rng.uniform(eta_lo, eta_hi)
            
            r = reward(i, s_c, om_c, la_c, mu_c, th_c, pi, pn, eta, nu)
            if r is None:
                continue
            
            # Multilinear interpolant in (pi, pn, eta)
            tx = (pi - pi_lo) / (pi_hi - pi_lo) if pi_hi > pi_lo else 0
            ty = (pn - pn_lo) / (pn_hi - pn_lo) if pn_hi > pn_lo else 0
            tz = (eta - eta_lo) / (eta_hi - eta_lo) if eta_hi > eta_lo else 0
            
            # Trilinear interpolation
            interp = 0.0
            for dpi in [0, 1]:
                for dpn in [0, 1]:
                    for deta in [0, 1]:
                        pi_v = pi_lo if dpi == 0 else pi_hi
                        pn_v = pn_lo if dpn == 0 else pn_hi
                        eta_v = eta_lo if deta == 0 else eta_hi
                        w = (tx if dpi else 1-tx) * (ty if dpn else 1-ty) * (tz if deta else 1-tz)
                        interp += w * vertices[(pi_v, pn_v, eta_v)]
            
            bound = interp + rem
            slack = bound - r
            if slack < worst_slack:
                worst_slack = slack
            if slack < -1e-9:
                total_violations += 1
    
    print(f"  Cells: {n_cells}, points: {n_cells * n_points_per_cell}")
    print(f"  Violations: {total_violations}, worst slack: {worst_slack:.6e}")
    return total_violations


def test_dp_with_proper_padding(box, name, n_tests=5000):
    """
    Build DP with e_i = cell remainder, then check g <= 0 at random points.
    """
    print(f"\n=== DP test with remainder padding: {name} ===")
    rng = random.Random(888)
    nu = 1.0
    n_pi, n_eta = 4, 3  # very coarse grid
    
    pi_grid = [i/n_pi for i in range(n_pi+1)]
    eta_grid = [i/n_eta for i in range(n_eta+1)]
    
    # Use center of box for outer coordinates (simplification)
    s_c = (box['s'][0] + box['s'][1]) / 2
    om_c = (box['om'][0] + box['om'][1]) / 2
    la_c = (box['la'][0] + box['la'][1]) / 2
    mu_c = (box['mu'][0] + box['mu'][1]) / 2
    th_c = (box['th'][0] + box['th'][1]) / 2
    
    # Compute e_i for each stage: max remainder over all cells adjacent to each node
    # Simplification: use a global estimate per stage
    e_i = [0.0] * (N + 2)
    for i in range(1, N+1):
        max_rem = 0.0
        for pi_idx in range(n_pi):
            for pn_idx in range(pi_idx, n_pi+1):
                for eta_idx in range(n_eta):
                    rem = cell_remainder(i, box, 
                        pi_grid[pi_idx], pi_grid[pi_idx+1],
                        pi_grid[pn_idx], pi_grid[min(pn_idx+1, n_pi)],
                        eta_grid[eta_idx], eta_grid[eta_idx+1],
                        nu, n_samples=100)
                    max_rem = max(max_rem, rem)
        e_i[i] = max_rem * 1.5  # safety factor
    
    print(f"  e_i padding: {[f'{x:.2e}' for x in e_i[1:]]}")
    
    # Build V on grid nodes (single outer point, not 32 corners)
    V = [[[0.0]*(n_eta+1) for _ in range(n_pi+1)] for _ in range(N+2)]
    
    for i in range(N, 0, -1):
        for pi_idx in range(n_pi+1):
            pi = pi_grid[pi_idx]
            for C_idx in range(n_eta+1):
                C = eta_grid[C_idx]
                best = float('-inf')
                
                start = max(0, pi_idx - 1) if i < N else n_pi
                if i == N:
                    start = n_pi
                
                for pn_idx in range(start, n_pi+1):
                    pi_next = pi_grid[pn_idx]
                    for e_idx in range(n_eta+1):
                        eta = eta_grid[e_idx]
                        if eta > C + 1e-12:
                            continue
                        r = reward(i, s_c, om_c, la_c, mu_c, th_c, pi, pi_next, eta, nu)
                        if r is None:
                            continue
                        val = r + e_i[i] + V[i+1][pn_idx][e_idx]
                        if val > best:
                            best = val
                V[i][pi_idx][C_idx] = best if best > float('-inf') else 0.0
    
    # Test g <= 0 at random points
    violations = 0
    max_g = float('-inf')
    
    for _ in range(n_tests):
        i = rng.randint(1, N)
        pi = rng.uniform(0, 1)
        pi_next = rng.uniform(pi, 1) if i < N else 1.0
        eta = rng.uniform(0, 1)
        C = rng.uniform(eta, 1)
        
        r = reward(i, s_c, om_c, la_c, mu_c, th_c, pi, pi_next, eta, nu)
        if r is None:
            continue
        
        # Interpolate V_i at (pi, C)
        pi_idx = min(int(pi * n_pi), n_pi - 1)
        t_pi = (pi - pi_grid[pi_idx]) / (pi_grid[pi_idx+1] - pi_grid[pi_idx])
        C_idx = min(int(C * n_eta), n_eta - 1)
        t_C = (C - eta_grid[C_idx]) / (eta_grid[C_idx+1] - eta_grid[C_idx])
        
        V_i_val = multilinear_interp_2d(
            V[i][pi_idx][C_idx], V[i][pi_idx][C_idx+1],
            V[i][pi_idx+1][C_idx], V[i][pi_idx+1][C_idx+1],
            t_pi, t_C)
        
        # Interpolate V_{i+1} at (pi_next, eta)
        pn_idx = min(int(pi_next * n_pi), n_pi - 1)
        t_pn = (pi_next - pi_grid[pn_idx]) / (pi_grid[pn_idx+1] - pi_grid[pn_idx])
        e_idx = min(int(eta * n_eta), n_eta - 1)
        t_e = (eta - eta_grid[e_idx]) / (eta_grid[e_idx+1] - eta_grid[e_idx])
        
        V_next_val = multilinear_interp_2d(
            V[i+1][pn_idx][e_idx], V[i+1][pn_idx][e_idx+1],
            V[i+1][pn_idx+1][e_idx], V[i+1][pn_idx+1][e_idx+1],
            t_pn, t_e)
        
        g = r + V_next_val - V_i_val
        if g > max_g:
            max_g = g
        if g > 1e-9:
            violations += 1
    
    print(f"  Tests: {n_tests}, violations: {violations}, max g: {max_g:.6e}")
    return violations


def main():
    print("Order-dual-cover audit: Lemma and DP verification")
    print(f"T={T}, N={N}")
    
    boxes = [
        (BOX1, "BOX1 (s=.0578, w=0)"),
        (BOX2, "BOX2 (s=.0864, om=.0308)"),
        (BOX3, "BOX3"),
        (BOX4, "BOX4"),
        (BOX5, "BOX5"),
    ]
    
    total_lemma_violations = 0
    total_dp_violations = 0
    
    for box, name in boxes:
        total_lemma_violations += test_lemma_on_reward(box, name, n_cells=10, n_points_per_cell=200)
        total_dp_violations += test_dp_with_proper_padding(box, name, n_tests=2000)
    
    print(f"\n=== Summary ===")
    print(f"Lemma violations: {total_lemma_violations}")
    print(f"DP violations (with padding): {total_dp_violations}")
    
    return 0 if (total_lemma_violations == 0 and total_dp_violations == 0) else 1


if __name__ == '__main__':
    sys.exit(main())
