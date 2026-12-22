#!/usr/bin/env python3
"""Pure-stdlib (Python 3.12) numerical & certificate audit script for EFFECTIVE_K1_ANALYSIS.md.

NOTE: This script computes floating-point approximations of the continuous Bellam limiting
constants, BRIDGE/PROJECTED/S_data margins, and effective-k1 order-of-magnitude estimates.
It is NOT a computer-assisted proof or a zero-float CAP verifier (Phase D2 verify_wave3.py
will be strictly zero-float Fractions).
"""

from __future__ import annotations

import gzip
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
assert (ROOT / "continuous" / "global" / "verify_projected.py").exists(), ROOT

# Continuous Bellam parameters from continuous/global/FAMILY.md (top seller cost T = 1)
H = 2.1198357386761998238305
A_SW = 0.1347338390319592870305
GAM = 0.8015037351341863262444
LAM = 1.0 - GAM
C_ER_CERT = 0.140646795491086665
A_ODDS = GAM / LAM
A0_CERT = 501.0 / 124.0
A_PLUS = 4.05

# Hessian M = nabla^2 g_{theta_*} from continuous/rate/DISPLACEMENT.md
M_HH = 0.0814037331832852705
M_HA = 0.1736593375924725455
M_AA = 1.2963565740748474325
Z_STAR_H = 0.4337533860245837
Z_STAR_A = 0.2970909214896300
D_FIX = -0.00679682025686729
G_STAR = 0.08724637128292693


def rk4_back(rhs, y_end: float, t_end: float, t_start: float, n: int):
    dt = (t_start - t_end) / n
    ts = [t_end]
    ys = [y_end]
    t, y = t_end, y_end
    for _ in range(n):
        k1 = rhs(t, y)
        k2 = rhs(t + 0.5 * dt, y + 0.5 * dt * k1)
        k3 = rhs(t + 0.5 * dt, y + 0.5 * dt * k2)
        k4 = rhs(t + dt, y + dt * k3)
        y = y + dt * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
        t = t + dt
        ts.append(t)
        ys.append(y)
    return ts[::-1], ys[::-1]


def solve_continuous_bellam(n_steps: int = 20000):
    L = H - 1.0
    p = L / (H - A_SW)
    x = (H - A_SW) / L
    b = A_SW / (H - A_SW)
    h = b + math.log(x)
    s_dim = 1.0 + h
    m_dim = (1.0 + b) * x - s_dim
    m = L * m_dim
    ell = LAM * m / (GAM * p)
    R0 = 10.0 * H / 11.0

    ts, Ws = rk4_back(lambda t, W: W - s_dim / t, 1.0, h, b, n_steps)
    dt = (h - b) / n_steps
    Wb = Ws[0]
    b_mass = Wb - 1.0
    B = L * (s_dim + m_dim * Wb) / GAM

    # Linear interpolation helper on uniform grid ts
    def W_at(t: float) -> float:
        idx = min(n_steps - 1, max(0, int((t - b) / dt)))
        frac = (t - ts[idx]) / dt
        return Ws[idx] + frac * (Ws[idx + 1] - Ws[idx])

    _, Vs = rk4_back(lambda t, V: 2.0 * (V - (s_dim - t * W_at(t))), 1.0, h, b, n_steps)
    Uh = ((1.0 - GAM) * m_dim + GAM * (1.0 - b)) / x
    Kf = lambda t: GAM / t + (Uh * math.exp(h - t) - GAM) / (t * t)
    Ph = 1.0 - h * Kf(h) / s_dim + LAM * b_mass
    _, Ps = rk4_back(
        lambda t, P: W_at(t) * Kf(t) - GAM * (s_dim - t * W_at(t)) / t, Ph, h, b, n_steps
    )

    rs = [H - L * math.exp(h - t) for t in ts]
    ds = [H - r for r in rs]
    Fs = [L / d for d in ds]
    fs = [L / (d * d) for d in ds]
    Es = [L * t for t in ts]
    Ns = [GAM - LAM * m_dim / b]
    for i in range(n_steps):
        Ns.append(Ns[-1] + 0.5 * (Kf(ts[i]) + Kf(ts[i + 1])) * dt)
    Nps = [Kf(ts[i]) / ds[i] for i in range(n_steps + 1)]
    Npps = [(GAM * fs[i] - 2.0 * Fs[i] * Nps[i]) / Es[i] for i in range(n_steps + 1)]
    Zs = [s_dim - ts[i] * Ws[i] for i in range(n_steps + 1)]
    ws = [Zs[i] * ds[i] for i in range(n_steps + 1)]
    qQ = [ws[i] * fs[i] / Es[i] for i in range(n_steps + 1)]
    Js = [Ps[i] - Zs[i] * Kf(ts[i]) for i in range(n_steps + 1)]
    Ds = [Ps[i] - Ws[i] * Ns[i] for i in range(n_steps + 1)]
    dNp = [Kf(ts[i]) for i in range(n_steps + 1)]
    J2dNp = [Js[i] + 2.0 * dNp[i] for i in range(n_steps + 1)]
    Cs = [Js[i] / 2.0 + dNp[i] * Vs[i] for i in range(n_steps + 1)]
    As = [fs[i] * (Js[i] + 2.0 * Vs[i] * dNp[i]) for i in range(n_steps + 1)]
    qs = [math.sqrt(a_v) for a_v in As]
    Jps = [2.0 * Ws[i] * Nps[i] - GAM * qQ[i] - ws[i] * Npps[i] for i in range(n_steps + 1)]
    E2Jps = [
        2.0
        * Es[i]
        * (
            GAM * (Ws[i] * Fs[i] - ws[i] * fs[i])
            + Ws[i] * (Es[i] * Nps[i] - (GAM - Ns[i]) * Fs[i])
            + Fs[i] * Ds[i]
        )
        for i in range(n_steps + 1)
    ]

    # Potential K(r) = int_0^r F(u) J(u) du on [a, 1] (K(a) = 0)
    Ks = [0.0] * (n_steps + 1)
    I_tot = 0.0
    for i in range(n_steps):
        Ks[i + 1] = Ks[i] + 0.5 * (Js[i] + Js[i + 1]) * L * dt
        I_tot += 0.5 * (qs[i] * ds[i] + qs[i + 1] * ds[i + 1]) * dt
    C_ER = I_tot * I_tot / (2.0 * B)
    assert abs(C_ER - C_ER_CERT) < 1e-8, (C_ER, C_ER_CERT)
    assert abs(Ns[-1] - (1.0 - h * Kf(h) / s_dim)) < 1e-6
    assert abs(Ks[-1]) < 1e-5, Ks[-1]

    # Segment [1, R0]
    m2 = 4000
    dr2 = (R0 - 1.0) / m2
    E1 = L * h
    E12N1 = E1 * E1 * Nps[-1]
    r_hi = [1.0 + i * dr2 for i in range(m2 + 1)]
    d_hi = [H - r for r in r_hi]
    E_hi = [E1 + (r - 1.0) for r in r_hi]
    Np_hi = [E12N1 / (e * e) for e in E_hi]
    N_hi = [1.0 - E12N1 * (1.0 / e - 1.0 / (L * s_dim)) for e in E_hi]
    dNp_hi = [d_hi[i] * Np_hi[i] for i in range(m2 + 1)]
    J_hi = [N_hi[i] + LAM * b_mass - dNp_hi[i] for i in range(m2 + 1)]
    J2dNp_hi = [J_hi[i] + 2.0 * dNp_hi[i] for i in range(m2 + 1)]
    C_hi = [J_hi[i] / 2.0 + dNp_hi[i] for i in range(m2 + 1)]
    E2Jp_hi = [2.0 * E_hi[i] * (N_hi[i] + LAM * b_mass + E_hi[i] * Np_hi[i]) for i in range(m2 + 1)]

    # Segment [ell, a]
    Da = Ds[0]
    wa = ws[0]
    m0 = 4000
    dr0 = (A_SW - ell) / m0
    r_lo = [ell + i * dr0 for i in range(m0 + 1)]
    N_lo = [GAM - LAM * m / (p * r) for r in r_lo]
    Np_lo = [LAM * m / (p * r * r) for r in r_lo]
    Npp_lo = [-2.0 * LAM * m / (p * r * r * r) for r in r_lo]
    w_lo = [wa + Wb * (A_SW - r) for r in r_lo]
    J_lo = [Wb * N_lo[i] + Da - w_lo[i] * Np_lo[i] for i in range(m0 + 1)]
    K_lo = [p * Da * ell]
    for i in range(m0):
        K_lo.append(K_lo[-1] + 0.5 * p * (J_lo[i] + J_lo[i + 1]) * dr0)
    assert abs(K_lo[-1]) < 1e-4, K_lo[-1]
    E2Jp_lo = [
        2.0 * (p * r_lo[i]) * (GAM * Wb * p + Wb * (p * r_lo[i] * Np_lo[i] - (GAM - N_lo[i]) * p) + p * Da)
        for i in range(m0 + 1)
    ]

    # Unique zero y_* of J on [a, R0]
    iy = next(i for i in range(1, n_steps + 1) if Js[i - 1] <= 0.0 < Js[i])
    frac = -Js[iy - 1] / (Js[iy] - Js[iy - 1])
    y_star = rs[iy - 1] + frac * (rs[iy] - rs[iy - 1])
    K_ystar = Ks[iy - 1] + frac * (Ks[iy] - Ks[iy - 1])
    Jp_ystar = Jps[iy - 1] + frac * (Jps[iy] - Jps[iy - 1])
    F_ystar = Fs[iy - 1] + frac * (Fs[iy] - Fs[iy - 1])
    f_ystar = fs[iy - 1] + frac * (fs[iy] - fs[iy - 1])
    d_ystar = ds[iy - 1] + frac * (ds[iy] - ds[iy - 1])
    E_ystar = Es[iy - 1] + frac * (Es[iy] - Es[iy - 1])
    Np_ystar = Nps[iy - 1] + frac * (Nps[iy] - Nps[iy - 1])
    V_ystar = Vs[iy - 1] + frac * (Vs[iy] - Vs[iy - 1])
    q_ystar = qs[iy - 1] + frac * (qs[iy] - qs[iy - 1])

    print("=== 1. CONTINUOUS BELLAM CONSTANTS (T = 1 units, H = 1 noted) ===")
    print(f"H={H:.10f}, a={A_SW:.10f}, ell={ell:.10f}, a-ell={A_SW-ell:.10f}, R0={R0:.10f}")
    print(f"p=F(0)={p:.10f}, m={m:.10f}, b=Q([a,1])={b_mass:.10f}, B={B:.10f}, I={I_tot:.10f}, C_ER={C_ER:.12f}")
    print(f"E(ell)={p*ell:.10f}, E(a)={Es[0]:.10f}, E(1)={Es[-1]:.10f}, E(H)={L*s_dim:.10f}")
    print(f"N(a)={Ns[0]:.10f}, N(1)={Ns[-1]:.10f}, 1-N(1)={1-Ns[-1]:.10f}, N(R0)={N_hi[-1]:.10f}")
    print(f"N'(ell+)={Np_lo[0]:.6f} (H=1: {H*Np_lo[0]:.6f}), N'(a+)={Nps[0]:.6f} (H=1: {H*Nps[0]:.6f}), N'(1-)={Nps[-1]:.6f}, N'(R0)={Np_hi[-1]:.6f}")
    print(f"max |N''| [ell,a]={max(abs(v) for v in Npp_lo):.4f}, [a,1]={max(abs(v) for v in Npps):.4f}, [1,R0]={max(abs(2*Np_hi[i]/E_hi[i]) for i in range(m2+1)):.4f}")
    print(f"max w/d={max(Zs):.8f} (1/p={1/p:.8f}), max q_Q={max(qQ):.6f}, min q_Q={min(qQ):.6f}")
    print(f"f(a)={fs[0]:.6f}, f(1)={fs[-1]:.6f}, D(a)={Da:.6f}, D(1)={Ds[-1]:.6f}, min D={min(Ds):.6f}")
    print(f"Z_L(a)/d^2={Vs[0]-1:.6f}, Z_2(a)={Vs[0]*ds[0]**2:.6f}, w(a)={ws[0]:.6f}")
    print(f"min d*N' [a,1]={min(dNp):.6f}, [a,R0]={min(dNp_hi):.6f} (at R0)")
    print(f"min (J+2dN') [a,1]={min(J2dNp):.6f}, [a,R0]={min(J2dNp_hi):.6f} (at R0)")
    print(f"min C(s) [a,1]={min(Cs):.6f}, [a,R0]={min(C_hi):.6f} (at R0)")
    print(f"min A(s)={min(As):.6f}, max A(s)={max(As):.6f}, q(a)={qs[0]:.6f}, q(1)={qs[-1]:.6f}")
    print(f"J(ell-)={Da:.6f}, J(ell+)={J_lo[0]:.6f}, J(a)={Js[0]:.6f}, max J [a,1]={max(Js):.6f}, J(1)={Js[-1]:.6f}, J(R0)={J_hi[-1]:.6f}")
    print(f"max |J'| [a,1]={max(abs(v) for v in Jps):.4f} (at a+)")
    print(f"min (E^2 J)' [ell,a]={min(E2Jp_lo):.6f}, [a,1]={min(E2Jps):.6f}, [1,R0]={min(E2Jp_hi):.6f}")
    print(f"K(ell)={K_lo[0]:.6f} (H=1: {K_lo[0]/H:.6f}), K(0.130)={K_lo[min(range(m0+1), key=lambda i: abs(r_lo[i]-0.130))]:.6f}, K'(a)={p*Js[0]:.6f}")
    print(f"y_*={y_star:.8f} (H=1: {y_star/H:.8f}), K(y_*)={K_ystar:.8f} (H=1: {K_ystar/H:.8f}), J'(y_*)={Jp_ystar:.6f}")
    print(f"  At y_*: F={F_ystar:.6f}, f={f_ystar:.6f}, d={d_ystar:.6f}, E={E_ystar:.6f}, N'={Np_ystar:.6f}, Z2={V_ystar*d_ystar**2:.6f}, q={q_ystar:.6f}")
    print(f"  K''(y_*)={F_ystar*Jp_ystar:.6f}")

    # j=2 limit of |RHS_r/LHS| at equal-load staircase
    ratio_j2_lim = Vs[0] * Kf(b) / abs(Js[0])
    ratio_j2_root = Kf(b) / abs(Js[0])
    print(f"\n=== 2. j=2 ASYMPTOTIC RATIO (Candidate A eq. (15) at a+) ===")
    print(f"2*f(a)*Z_2(a)*N'(a+) = {2*fs[0]*Vs[0]*ds[0]*Kf(b):.6f}, |F(a)*J(a)| = {p*abs(Js[0]):.6f}")
    print(f"lim |RHS_r/LHS| (Delta_1=Delta_2, ignoring K_Pk(a_k) shift) = {ratio_j2_lim:.6f} (root-only: {ratio_j2_root:.6f})")

    # Staircase mesh coefficients (equal load)
    alpha_coef = [I_tot / (ds[i] * qs[i]) for i in range(n_steps + 1)]
    u_coef = [fs[i] * I_tot / qs[i] for i in range(n_steps + 1)]
    sum_ub_y = sum((fs[i] / Fs[i]) * (I_tot / qs[i]) * fs[i] * ds[i] * dt for i in range(iy))
    LipP = Np_lo[0]
    Z2y = V_ystar * d_ystar * d_ystar
    print(f"\n=== 3. MOTION 3 AT y_* (CONDITIONAL ON c_j -> y_*, alpha = O(1/n)) ===")
    print(f"max n*alpha_i={max(alpha_coef):.6f}, max n*u_i={max(u_coef):.6f}")
    print(f"n * sum_(i<j*) u_i*beta_i = {sum_ub_y:.6f}")
    exact_m3_y = 2.0 * f_ystar * Z2y * Np_ystar * (I_tot / q_ystar)
    lit_m3_y = LipP * (Vs[0] * ds[0] ** 2 * sum_ub_y + Z2y * (F_ystar * I_tot / (d_ystar * q_ystar) + f_ystar * I_tot / q_ystar))
    rate_m3_y = LipP * (121.0 * H * H) * (sum_ub_y + F_ystar * I_tot / (d_ystar * q_ystar) + f_ystar * I_tot / q_ystar)
    print(f"Tight eq(15) at y_*: {exact_m3_y:.4f}/n < |K(y_*)|={abs(K_ystar):.4f} => n > {exact_m3_y/abs(K_ystar):.2f}")
    print(f"Literal THEOREM §3 (b~2.654): {lit_m3_y:.4f}/n < {abs(K_ystar):.4f} => n > {lit_m3_y/abs(K_ystar):.2f}")
    print(f"With RATE §1 (b_k<=120): {rate_m3_y:.2f}/n < {abs(K_ystar):.4f} => n > {rate_m3_y/abs(K_ystar):.1f}")

    # 4. FAMILY / DISPLACEMENT Hessian & POSTING stability
    tr = M_HH + M_AA
    det = M_HH * M_AA - M_HA * M_HA
    disc = math.sqrt(tr * tr - 4.0 * det)
    lmin, lmax = 0.5 * (tr - disc), 0.5 * (tr + disc)
    Minv_HH, Minv_AA = M_AA / det, M_HH / det
    print(f"\n=== 4. HESSIAN & STABILITY CONSTANTS ===")
    print(f"lambda_min(M)={lmin:.8f}, lambda_max(M)={lmax:.8f}, cond={lmax/lmin:.4f}")
    print(f"g(theta)-Gamma <= C_ER/k => |dH| <= {math.sqrt(2*C_ER_CERT*Minv_HH):.4f}/sqrt(k), |da| <= {math.sqrt(2*C_ER_CERT*Minv_AA):.4f}/sqrt(k)")
    print(f"POSTING §3 switch-a bang-bang c_a = p*|J(a)|/(2*(H-a)*B) = {p*abs(Js[0])/(2*(H-A_SW)*B):.6f}")
    print(f"  => h_a <= {math.sqrt(C_ER_CERT/(p*abs(Js[0])/(2*(H-A_SW)*B))):.4f}/sqrt(k) (h_a < a-ell needs k > {C_ER_CERT/((p*abs(Js[0])/(2*(H-A_SW)*B))*(A_SW-ell)**2):.0f})")
    print(f"S54 check for A0=4.05: 18 * 4.05^3 = {18 * A_PLUS**3:.4f} < 1200")


def audit_global_certificates():
    sys.path.insert(0, str(ROOT / "continuous" / "global"))
    import verify_projected as vp
    import verify_S as vs

    Q = 10**12
    pd = json.loads(gzip.decompress((ROOT / "continuous" / "global" / "projected.json.gz").read_bytes()))
    L = 20 * Q
    i = 0
    prev = 20
    print("\n=== 5. GLOBAL CERTIFICATE PER-BAND MARGINS ===")
    for cap, mu0, eps in vp.BANDS:
        min_m = 10**30
        min_U = 0.0
        while L < cap * Q:
            U, margin, _ = vp.check(L, pd[i], cap, mu0, eps)
            if margin < min_m:
                min_m = margin
                min_U = U / Q
            L = U
            i += 1
        print(f"  PROJECTED [{prev},{cap}] mu0={mu0/100:.2f} eps={eps/100:.2f}: min margin={min_m/Q:.9f} at U={min_U:.4f}")
        prev = cap

    sd = json.loads(gzip.decompress((ROOT / "continuous" / "global" / "S_data.json.gz").read_bytes()))
    L = 54 * Q
    min_s_m = 10**30
    min_s_band = None
    for rec in sd:
        U, margin, _ = vs.check(L, rec)
        if margin < min_s_m:
            min_s_m = margin
            min_s_band = (L / Q, U / Q)
        L = U
    print(f"  S_data [54,1200]: min scaled margin={min_s_m/Q:.9f} at [{min_s_band[0]:.2f},{min_s_band[1]:.2f}]")


def audit_bridge_coercivity():
    L = H - 1.0
    p_T = L / (H - A_SW)
    m_T = 1.0 - p_T * A_SW - L * math.log((H - A_SW) / L)
    sc = A_ODDS / m_T
    Hb, Tb, ab = H * sc, sc, A_SW * sc
    S = Hb - A_ODDS
    z_a = p_T * ab
    z_t = Tb - A_ODDS
    p = Hb * p_T - 1.0
    G1 = S - 1.0 - p
    kb = G1 / p
    ek = math.exp(kb)
    mu_star = (1.0 + G1 / (1.0 + p)) / A_ODDS
    beta = G1 / (1.0 + p)

    # Exact A_k crossing thresholds for delta = C_ER / k
    dA_per_delta = 1.0 / (LAM * LAM)
    k_A0 = (dA_per_delta * C_ER_CERT) / (A0_CERT - A_ODDS)
    k_Aplus = (dA_per_delta * C_ER_CERT) / (A_PLUS - A_ODDS)
    gam_A0 = A0_CERT / (1.0 + A0_CERT)
    gam_Aplus = A_PLUS / (1.0 + A_PLUS)
    k_A0_exact = C_ER_CERT / (gam_A0 - GAM)
    k_Aplus_exact = C_ER_CERT / (gam_Aplus - GAM)
    eps_case_lo = (Hb / (GAM * GAM) + (G1 / (A_ODDS * (1.0 + p))) * dA_per_delta) * C_ER_CERT
    eps_case_hi = (Hb / (GAM * GAM) + (G1 / A_ODDS) * dA_per_delta) * C_ER_CERT
    eps_proj_slack = (S / (A0_CERT * A_ODDS) + 0.70) * dA_per_delta * C_ER_CERT

    print("\n=== 6. BRIDGE.MD FINITE-k COERCIVITY AT CONTINUOUS BELLAM ===")
    print(f"scale={sc:.6f}, H={Hb:.6f}, S={S:.6f} (in [24,29]), z_a={z_a:.6f}, z_t={z_t:.6f}")
    print(f"p=P(1)={p:.6f}, G(1)={G1:.6f}, k={kb:.6f}, e^k={ek:.6f}, beta={beta:.6f}, mu_*={mu_star:.6f}")
    print(f"A_0 - A = {A0_CERT - A_ODDS:.8f} => A_k <= A_0 (501/124) needs k >= {k_A0_exact:.1f} exact (lin: {k_A0:.1f})")
    print(f"A_+ - A = {A_PLUS - A_ODDS:.8f} => A_k <= 4.05 needs k >= {k_Aplus_exact:.1f} exact (lin: {k_Aplus:.1f})")
    print(f"Finite-k BRIDGE slack (linearized in C_ER/k):")
    print(f"  Case c<=1 (Delta >= A_k-A): eps_k ~ {eps_case_lo:.4f} / k")
    print(f"  Case c>1  (Delta <  A_k-A): eps_k ~ {eps_case_hi:.4f} / k")
    print(f"  PROJECTED [24,29] (min margin 0.006416): slack ~ {eps_proj_slack:.4f} / k => < margin at k >= {eps_proj_slack/0.0064155:.0f}")

    # Small-L quadratic coefficient at r=0
    n_pts = 1000
    for label, mu in [("mu_*", mu_star), ("mu=0.70", 0.70)]:
        tot = 0.0
        for i in range(n_pts):
            y = (i + 0.5) / n_pts
            best = -1e9
            for j in range(501):
                u = y * j / 500.0
                du = (1.0 + p) * (1.0 - y)
                val = beta * (du * u / (du + u)) - (1.0 - y) - mu * ek * (1.0 + 1.0 / p) * u / p
                if val > best:
                    best = val
            tot += best / n_pts
        c_L = -tot
        print(f"  Startup hole r=0 ({label}): eq(12) ~ eps_k - {c_L:.4f}*L^2 => L <= {math.sqrt(eps_case_lo/c_L):.3f}/sqrt(k) (L < z_a-1 needs k > {eps_case_lo/(c_L*(z_a-1)**2):.0f})")

    # Ordinary hole coercivity at z_a and z_t
    for name, za, xv in [("z_a (switch)", z_a, 1.0 / p_T), ("z_t-0.1 (top)", z_t - 0.1, 1.0)]:
        Ga = z_t - za
        ba = Ga / (za + (Hb - Tb))
        c_h = (1.0 - ba) / (2.0 * za * za)
        dr_bound = (xv / sc) * math.sqrt(eps_case_lo / c_h)
        print(f"  Ordinary hole at {name}: c_hole={c_h:.5f}, dr_h <= {dr_bound:.4f}/sqrt(k) (dr_h < 0.005 needs k > {(dr_bound/0.005)**2:.0f})")


def main():
    solve_continuous_bellam()
    audit_global_certificates()
    audit_bridge_coercivity()


if __name__ == "__main__":
    main()
