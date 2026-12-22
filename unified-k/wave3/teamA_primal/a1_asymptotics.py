#!/usr/bin/env python3
"""Numerical asymptotic analysis of Motion 3 eq. (15) along the staircase family (Team A, A1).

Computes:
  1. Continuous Bellam optimizer constants (H*, a*, g*, lam*, p*, m*, b*, N(a*), N'(a*), D(a*), w(a*),
     J(a*), Z_L(a*), Z_2(a*), A(s), C_ER, B, y*, K(y*), J(1), N'(1)) and verifies:
       - partial_a rho(H, a) = -K(a) / (B (H - a))
       - partial_T rho(H, a, T)|_{T=1} = +K(1) / (B (H - 1))
       - kappa_shift(a) = B (H* - a*) * partial_a C_ER(H*, a*) == D K_a * sigma
       - kappa_shift(T) = -B (H* - 1) * partial_T C_ER(H*, a*, 1)
       - kappa_mesh (via linearized Volterra dN_k and adjoint ODE dQ_k)
  2. Exact optimal staircases for k = 3..14 (exact threshold tree, exact discrete buyer Q1)
  3. Optimal shifted ER-mesh staircases for k = 3..25 (plus k = 50, 100, 200) and fixed-(H*, a*) ER-mesh
  4. Ratios |RHS_r / KP| and |RHS_l / KP| at j = 2, 3, 4, 5, j/k ~ xi, and j = k - 1.

Results are [NUMERICAL EVIDENCE — NOT PROOF].
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy import optimize

HERE = Path(__file__).resolve().parent

H_STAR = 2.1198357386761998238305
A_STAR = 0.1347338390319592870305


def bellam_cont(H: float, a: float, Mgrid: int = 1500) -> Dict:
    p = (H - 1.0) / (H - a)
    b0 = a / (H - a)
    h0 = b0 + np.log((H - a) / (H - 1.0))
    s0 = 1.0 + h0
    x0 = np.exp(h0 - b0)
    m = (1.0 + b0) * x0 - s0
    m_money = 1.0 - p * a - (H - 1.0) * np.log(1.0 / p)
    us = np.linspace(b0, h0, Mgrid + 1)
    du = us[1] - us[0]
    ig = np.exp(-us) / us
    tail = np.zeros_like(us)
    tail[:-1] = np.cumsum((0.5 * du * (ig[:-1] + ig[1:]))[::-1])[::-1]
    Ws = np.exp(us - h0) + s0 * np.exp(us) * tail
    Zs = s0 - us * Ws
    W0 = float(Ws[0])
    U = s0 * np.log(h0 / b0) + 1.0 - h0 + (b0 - 1.0) * W0
    Nnum = s0 + m * W0
    g = float(Nnum / (Nnum + U))
    lam = 1.0 - g

    rs = np.linspace(a, 1.0, Mgrid + 1)
    dr = rs[1] - rs[0]
    ts = b0 + np.log((H - a) / (H - rs))
    Ws_u = np.interp(ts, us, Ws)
    Zs_u = s0 - ts * Ws_u
    Fs = (H - 1.0) / (H - rs)
    fs = (H - 1.0) / (H - rs) ** 2
    Es = p * a + (H - 1.0) * (ts - b0)
    ws = (H - rs) * Zs_u
    Ys = Ws_u - 1.0
    qs = ws * fs / Es

    Ns = np.zeros(Mgrid + 1)
    As = np.zeros(Mgrid + 1)
    Ns[0] = g - lam * m_money / (p * a)
    for i in range(Mgrid):
        N, A = Ns[i], As[i]
        k1N, k1A = ((g - N) * Fs[i] + A) / Es[i], N * fs[i]
        rm = 0.5 * (rs[i] + rs[i + 1])
        Fm = (H - 1.0) / (H - rm)
        fm = (H - 1.0) / (H - rm) ** 2
        Em = p * a + (H - 1.0) * np.log((H - a) / (H - rm))
        Nm, Am = N + 0.5 * dr * k1N, A + 0.5 * dr * k1A
        k2N, k2A = ((g - Nm) * Fm + Am) / Em, Nm * fm
        Nm, Am = N + 0.5 * dr * k2N, A + 0.5 * dr * k2A
        k3N, k3A = ((g - Nm) * Fm + Am) / Em, Nm * fm
        Ne, Ae = N + dr * k3N, A + dr * k3A
        k4N, k4A = ((g - Ne) * Fs[i + 1] + Ae) / Es[i + 1], Ne * fs[i + 1]
        Ns[i + 1] = N + (dr / 6.0) * (k1N + 2.0 * k2N + 2.0 * k3N + k4N)
        As[i + 1] = A + (dr / 6.0) * (k1A + 2.0 * k2A + 2.0 * k3A + k4A)

    Nps = ((g - Ns) * Fs + As) / Es
    b_mass = W0 - 1.0
    Ds = np.zeros(Mgrid + 1)
    Ds[-1] = lam * b_mass
    for i in range(Mgrid - 1, -1, -1):
        Ds[i] = Ds[i + 1] + 0.5 * dr * ((g - Ns[i]) * qs[i] + (g - Ns[i + 1]) * qs[i + 1])
    Js = (1.0 + Ys) * Ns + Ds - ws * Nps
    Ka = float(p * (a * Ds[0] - ws[0] * Ns[0]))
    Ks = np.zeros(Mgrid + 1)
    Ks[0] = Ka
    for i in range(Mgrid):
        Ks[i + 1] = Ks[i] + 0.5 * dr * (Fs[i] * Js[i] + Fs[i + 1] * Js[i + 1])
    ZLs = np.array([np.trapezoid((rs[i:] - rs[i]) ** 2 * qs[i:], rs[i:]) for i in range(Mgrid + 1)])
    Z2s = (H - rs) ** 2 + ZLs
    A_mesh = fs * (Js + 2.0 * Nps * Z2s / (H - rs))
    B_val = float(m_money + (1.0 - m_money + H - 1.0) + np.trapezoid((m_money + Es) * qs, rs))
    sqrtA = np.sqrt(A_mesh)
    I_sA = float(np.trapezoid(sqrtA, rs))
    C_ER = float(I_sA ** 2 / (2.0 * B_val))
    ell = lam * m_money / (g * p)
    return dict(
        H=H, a=a, p=p, g=g, lam=lam, K=g / lam, m=m_money, ell=ell, b_mass=b_mass,
        rs=rs, Fs=Fs, fs=fs, Es=Es, Ns=Ns, Nps=Nps, ws=ws, Ys=Ys, qs=qs, Ds=Ds, Js=Js,
        Ka=Ka, Ks=Ks, K1=float(Ks[-1]), ZLs=ZLs, Z2s=Z2s, A_mesh=A_mesh, sqrtA=sqrtA,
        I_sA=I_sA, B=B_val, C_ER=C_ER,
    )


def dQ_mesh_functional(d: Dict, g_vec: np.ndarray) -> float:
    """Solve z'' = (f/E)(z + g), z(a)=z'(a)=0, h = z + g, and return lim n * int g d(Q_n - Q)."""
    rs, fs, Es, qs = d["rs"], d["fs"], d["Es"], d["qs"]
    H = d["H"]
    dr = rs[1] - rs[0]
    n_pts = len(rs)
    z = np.zeros(n_pts)
    zp = np.zeros(n_pts)
    for i in range(n_pts - 1):
        k1z, k1zp = zp[i], (fs[i] / Es[i]) * (z[i] + g_vec[i])
        k2z, k2zp = zp[i] + dr * k1zp, (fs[i + 1] / Es[i + 1]) * (z[i] + dr * k1z + g_vec[i + 1])
        z[i + 1] = z[i] + 0.5 * dr * (k1z + k2z)
        zp[i + 1] = zp[i] + 0.5 * dr * (k1zp + k2zp)
    h = z + g_vec
    Delta_k = d["I_sA"] / d["sqrtA"]
    dEk = np.array([-0.5 * np.trapezoid(fs[: i + 1] * Delta_k[: i + 1], rs[: i + 1]) for i in range(n_pts)])
    phi = h / Es
    phip = np.gradient(phi, dr)

    def dT(v: float, mi: int) -> float:
        s = rs[: mi + 1]
        c1 = 0.5 * fs[: mi + 1] * Delta_k[: mi + 1] * ((v - s) * phip[: mi + 1] - phi[: mi + 1])
        c2 = -((v - s) ** 2 / (H - s)) * fs[: mi + 1] * phip[: mi + 1] * Delta_k[: mi + 1]
        c3 = -(v - s) * fs[: mi + 1] * h[: mi + 1] * dEk[: mi + 1] / (Es[: mi + 1] ** 2)
        return float(np.trapezoid(c1 + c2 + c3, s))

    return dT(H, n_pts - 1) + float(np.trapezoid(np.array([dT(rs[i], i) for i in range(n_pts)]) * qs, rs))


def compute_continuum_limits(Mgrid: int = 2000) -> Dict:
    d = bellam_cont(H_STAR, A_STAR, Mgrid)
    e = 1e-4
    g00 = d["g"]
    g_fn = lambda H, a: bellam_cont(H, a, Mgrid)["g"]
    c_fn = lambda H, a: bellam_cont(H, a, Mgrid)["C_ER"]
    H_gg = np.array([
        [
            (g_fn(H_STAR + e, A_STAR) - 2.0 * g00 + g_fn(H_STAR - e, A_STAR)) / e ** 2,
            (g_fn(H_STAR + e, A_STAR + e) - g_fn(H_STAR + e, A_STAR - e)
             - g_fn(H_STAR - e, A_STAR + e) + g_fn(H_STAR - e, A_STAR - e)) / (4.0 * e * e),
        ],
        [
            0.0,
            (g_fn(H_STAR, A_STAR + e) - 2.0 * g00 + g_fn(H_STAR, A_STAR - e)) / e ** 2,
        ],
    ])
    H_gg[1, 0] = H_gg[0, 1]
    dC_dH = (c_fn(H_STAR + e, A_STAR) - c_fn(H_STAR - e, A_STAR)) / (2.0 * e)
    dC_da = (c_fn(H_STAR, A_STAR + e) - c_fn(H_STAR, A_STAR - e)) / (2.0 * e)
    dC_dT = -(H_STAR * dC_dH + A_STAR * dC_da)
    grad_C = np.array([dC_dH, dC_da])
    sigma = -np.linalg.solve(H_gg, grad_C)

    # Check off-opt derivative identities at (H=2.2, a=0.20)
    d_off = bellam_cont(2.2, 0.20, Mgrid)
    dg_da_off = (bellam_cont(2.2, 0.20 + e, Mgrid)["g"] - bellam_cont(2.2, 0.20 - e, Mgrid)["g"]) / (2.0 * e)
    dg_dH_off = (bellam_cont(2.2 + e, 0.20, Mgrid)["g"] - bellam_cont(2.2 - e, 0.20, Mgrid)["g"]) / (2.0 * e)
    dg_dT_off = -(2.2 * dg_dH_off + 0.20 * dg_da_off)

    # Direct kappa_shift via D K_a * sigma vs exact B*(H-a)*dC_ER/da
    Ka_fn = lambda H, a: bellam_cont(H, a, Mgrid)["Ka"]
    kappa_shift_dir = (Ka_fn(H_STAR + e * sigma[0], A_STAR + e * sigma[1])
                       - Ka_fn(H_STAR - e * sigma[0], A_STAR - e * sigma[1])) / (2.0 * e)
    kappa_shift_exact = d["B"] * (H_STAR - A_STAR) * dC_da
    kappa_shift_T = -d["B"] * (H_STAR - 1.0) * dC_dT

    # Mesh term kappa_mesh (Volterra dN_k + adjoint dQ_k)
    rs, fs, Es, Ns, Nps, qs, ws = d["rs"], d["fs"], d["Es"], d["Ns"], d["Nps"], d["qs"], d["ws"]
    Delta_k = d["I_sA"] / d["sqrtA"]
    dm_k = float(0.5 * np.trapezoid(fs * Delta_k, rs))
    dg_k = d["C_ER"]
    dEk = np.array([-0.5 * np.trapezoid(fs[: i + 1] * Delta_k[: i + 1], rs[: i + 1]) for i in range(len(rs))])
    dNk = np.zeros_like(rs)
    for i in range(len(rs)):
        v = rs[i]
        tc = np.trapezoid(0.5 * fs[: i + 1] * Delta_k[: i + 1] * ((v - rs[: i + 1]) * Nps[: i + 1] - Ns[: i + 1]), rs[: i + 1])
        tu = -np.trapezoid((v - rs[: i + 1]) ** 2 / (H_STAR - rs[: i + 1]) * fs[: i + 1] * Nps[: i + 1] * Delta_k[: i + 1], rs[: i + 1])
        Rv = dg_k * (Es[i] + d["m"]) - d["lam"] * dm_k + (d["g"] - Ns[i]) * dEk[i] + tc + tu
        hist = np.trapezoid((v - rs[: i + 1]) * fs[: i + 1] * dNk[: i + 1], rs[: i + 1]) if i > 0 else 0.0
        dNk[i] = (Rv + hist) / Es[i]

    ndb = dQ_mesh_functional(d, np.ones_like(rs))
    ndw = dQ_mesh_functional(d, rs - A_STAR)
    ndN = dQ_mesh_functional(d, Ns)
    kappa_mesh_contQ = float(d["p"] * (A_STAR * (-np.trapezoid(dNk * qs, rs)) - ws[0] * dNk[0]))
    kappa_mesh_trueQ = float(d["p"] * (A_STAR * (ndb - ndN - np.trapezoid(dNk * qs, rs)) - ndw * Ns[0] - ws[0] * dNk[0]))

    Delta_a = float(Delta_k[0])
    step_KP = float(d["p"] * d["Js"][0] * Delta_a)
    num_RHS = float(-2.0 * d["p"] * Nps[0] * d["Z2s"][0] / (H_STAR - A_STAR) * Delta_a)
    num_RHS_root_only = float(-2.0 * d["p"] * Nps[0] * (H_STAR - A_STAR) * Delta_a)

    # Zero-crossing y* of J
    idx0 = int(np.searchsorted(d["Js"], 0.0))
    sqrtA = d["sqrtA"]
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (rs[1] - rs[0]) * (sqrtA[:-1] + sqrtA[1:]))])
    cum /= cum[-1]

    # Top-end j = k - 1 limit
    Delta_1 = float(Delta_k[-1])
    num_top = float(-2.0 * Nps[-1] * d["Z2s"][-1] / (H_STAR - 1.0) * Delta_1)

    return {
        "H_star": H_STAR, "a_star": A_STAR, "g_star": d["g"], "lam_star": d["lam"],
        "K_star": d["K"], "p_star": d["p"], "m_star": d["m"], "ell_star": d["ell"],
        "b_star": d["b_mass"], "N_a": float(Ns[0]), "Np_a": float(Nps[0]),
        "D_a": float(d["Ds"][0]), "w_a": float(ws[0]), "J_a": float(d["Js"][0]),
        "J_1": float(d["Js"][-1]), "Np_1": float(Nps[-1]),
        "ZL_a": float(d["ZLs"][0]), "Z2_a": float(d["Z2s"][0]),
        "B_star": d["B"], "I_sqrtA": d["I_sA"], "C_ER": d["C_ER"],
        "K_a_check": d["Ka"], "K_1_check": d["K1"],
        "y_star": float(rs[idx0]), "y_star_over_H": float(rs[idx0] / H_STAR),
        "j_star_frac": float(cum[idx0]), "K_y_star": float(d["Ks"][idx0]),
        "off_opt_check": {
            "dg_da": float(dg_da_off),
            "minus_Ka_over_B_Hma": float(-d_off["Ka"] / (d_off["B"] * (2.2 - 0.20))),
            "dg_dT": float(dg_dT_off),
            "plus_K1_over_B_Hm1": float(d_off["K1"] / (d_off["B"] * (2.2 - 1.0))),
        },
        "dC_dH": float(dC_dH), "dC_da": float(dC_da), "dC_dT": float(dC_dT),
        "sigma_H_a": [float(sigma[0]), float(sigma[1])],
        "sigma_aH_H1": float((sigma[1] - (A_STAR / H_STAR) * sigma[0]) / H_STAR),
        "sigma_TH_H1": float(-sigma[0] / H_STAR ** 2),
        "Delta_a_T1": Delta_a, "Delta_a_H1": float(Delta_a / H_STAR),
        "step_KP_T1": step_KP, "num_RHS_T1": num_RHS,
        "kappa_shift_exact_T1": float(kappa_shift_exact),
        "kappa_shift_dir_T1": float(kappa_shift_dir),
        "kappa_shift_T_T1": float(kappa_shift_T),
        "kappa_mesh_contQ_T1": kappa_mesh_contQ,
        "kappa_mesh_trueQ_T1": kappa_mesh_trueQ,
        "ndb": float(ndb), "ndw_T1": float(ndw), "ndN": float(ndN),
        "limits_j2": {
            "root_only_no_ZL_no_kap": float(abs(num_RHS_root_only / (2.0 * step_KP))),
            "naive_with_Z2_no_kap": float(abs(num_RHS / (2.0 * step_KP))),
            "fixed_aT_contQ": float(abs(num_RHS / (kappa_mesh_contQ + 2.0 * step_KP))),
            "fixed_aT_trueQ": float(abs(num_RHS / (kappa_mesh_trueQ + 2.0 * step_KP))),
            "optimal_aT_contQ": float(abs(num_RHS / (kappa_shift_exact + kappa_mesh_contQ + 2.0 * step_KP))),
            "optimal_aT_trueQ": float(abs(num_RHS / (kappa_shift_exact + kappa_mesh_trueQ + 2.0 * step_KP))),
        },
        "limits_optimal_trueQ_by_j": {
            str(j): float(abs(num_RHS / (kappa_shift_exact + kappa_mesh_trueQ + j * step_KP)))
            for j in [2, 3, 4, 5, 10]
        },
        "top_end_limit_contQ": float(abs(num_top / kappa_shift_T)),
    }


def optimize_exact_staircase(k: int) -> Dict:
    m = k - 1
    p_g = 0.56412
    a_g = A_STAR / H_STAR
    T_g = 1.0 / H_STAR
    cs_g = np.linspace(a_g, T_g, m + 1)[1:]
    Fs_g = (1.0 - T_g) / (1.0 - cs_g)
    a0 = np.array([(Fs_g[0] - p_g) / Fs_g[0]] + [(Fs_g[i] - Fs_g[i - 1]) / Fs_g[i] for i in range(1, m)])
    init = np.append(a0, a_g)

    def obj(th: np.ndarray) -> float:
        av, sv = th[:-1], float(th[-1])
        if np.any(av <= 1e-6) or np.any(av >= 0.99) or sv <= 1e-6 or sv >= 0.99:
            return 1e9
        x = 1.0 - sv
        P = np.empty(m + 1)
        P[0] = 1.0
        for i in range(m):
            P[i + 1] = P[i] * (1.0 - av[i])
        q = P[m]
        d_val = 1.0 / q - 1.0 - float(np.sum(av)) * x
        if d_val <= 0:
            return 1e9
        c = np.empty(m + 1)
        f = np.empty(m + 1)
        F = np.empty(m + 1)
        fc = np.empty(m + 2)
        c[0], f[0], F[0], fc[0], fc[1] = 0.0, q, q, 0.0, 0.0
        for i in range(1, m + 1):
            c[i] = 1.0 - P[i] * x
            f[i] = q * av[i - 1] / P[i]
            F[i] = F[i - 1] + f[i]
            fc[i + 1] = fc[i] + f[i] * c[i]
        rho = av / (1.0 - av)
        L_sum = 0.0
        W_sum = 0.0
        vs, ws, lmax = [1.0], [1.0], [m]
        is_root = True
        while vs:
            nvs, nws, nl = [], [], []
            for vu, wu, mr in zip(vs, ws, lmax):
                for l in range(1, mr + 1):
                    tl = c[l] - rho[l - 1] * (vu - c[l])
                    El = tl * F[l - 1] - fc[l]
                    wl = wu * f[l] * (vu - c[l]) / El
                    L_sum += wl * El
                    W_sum += wl
                    cm = l - 2 if is_root else l - 1
                    if cm >= 1:
                        nvs.append(tl)
                        nws.append(wl)
                        nl.append(cm)
            vs, ws, lmax = nvs, nws, nl
            is_root = False
        return (1.0 + q * d_val * W_sum) / L_sum

    res = optimize.minimize(obj, init, method="BFGS", options={"gtol": 1e-9, "maxiter": 150})
    av, sv, K = res.x[:-1], float(res.x[-1]), float(res.fun)
    x = 1.0 - sv
    P = np.ones(m + 1)
    for i in range(m):
        P[i + 1] = P[i] * (1.0 - av[i])
    q = float(P[m])
    c = np.array([0.0] + [1.0 - P[i] * x for i in range(1, m + 1)])
    f = np.array([q] + [q * av[i - 1] / P[i] for i in range(1, m + 1)])
    F = np.cumsum(f)
    M = float(np.sum(f * c))
    lam = 1.0 / (1.0 + K)
    tau = K * lam
    ell = M / (f[0] * K)
    rho = av / (1.0 - av)
    Q1: List[Tuple[float, float]] = []

    def build_b(vu: float, wu: float, mr: int, ir: bool) -> None:
        for l in range(1, mr + 1):
            tl = float(c[l] - rho[l - 1] * (vu - c[l]))
            El = float(sum(f[r] * (tl - c[r]) for r in range(l)))
            wl = float(wu * f[l] * (vu - c[l]) / El)
            Q1.append((tl, wl))
            cm = l - 2 if ir else l - 1
            if cm >= 1:
                build_b(tl, wl, cm, False)

    build_b(1.0, 1.0, m, True)
    M1 = [(1.0, 1.0)] + Q1
    b1 = sum(ww for _, ww in Q1)
    ns = 12
    sx = [np.linspace(sv, c[1], ns + 1)] + [np.linspace(c[i], c[i + 1], ns + 1) for i in range(1, m)]
    sp = [lam * (K - M / (f[0] * sx[0]))]
    for i in range(1, m):
        xs = sx[i]
        ps = np.empty_like(xs)
        for idx, v in enumerate(xs):
            Ev = float(np.sum(f[: i + 1] * (v - c[: i + 1])))
            sh = sum(
                f[l] * (v - c[l]) * float(np.interp(c[l] - rho[l - 1] * (v - c[l]), sx[l - 1], sp[l - 1]))
                for l in range(1, i + 1) if v > c[l]
            )
            ps[idx] = lam * (K + (sh - M) / Ev)
        sp.append(ps)

    def P_r2(v: float, side: str = "right") -> Tuple[float, float]:
        if v <= ell:
            return 0.0, 0.0
        if v < c[1] or (v == c[1] and side == "left"):
            return lam * (K - M / (f[0] * v)), lam * M / (f[0] * v * v)
        t1 = c[1] - rho[0] * (v - c[1])
        nt1, npt1 = K - M / (f[0] * t1), M / (f[0] * t1 * t1)
        Ev = f[0] * v + f[1] * (v - c[1])
        nv = K + (f[1] * (v - c[1]) * nt1 - M) / Ev
        npv = ((K - nv) * F[1] + f[1] * nt1 - f[1] * (v - c[1]) * rho[0] * npt1) / Ev
        return lam * nv, lam * npv

    def P_any(v: float) -> float:
        if v <= ell:
            return 0.0
        if v <= c[2]:
            return P_r2(v)[0]
        for i in range(2, m):
            if v <= c[i + 1]:
                return float(np.interp(v, sx[i], sp[i]))
        return tau

    w_fn = lambda v0: sum(ww * (vv - v0) for vv, ww in M1 if vv > v0)
    int_DP = lambda a_p, b_p: lam * b1 * (b_p - a_p) + sum(
        ww * (tau - P_any(vv)) * (min(vv, b_p) - a_p) for vv, ww in Q1 if vv > a_p
    )
    Pc1, dPc1_l = P_r2(c[1], "left")
    _, dPc1_r = P_r2(c[1], "right")
    Pc2, _ = P_r2(c[2], "left")
    Ps, _ = P_r2(sv, "left")
    KPs = F[0] * (int_DP(0.0, sv) - w_fn(sv) * Ps)
    KP2 = F[0] * int_DP(0.0, c[1]) + F[1] * int_DP(c[1], c[2]) - F[1] * w_fn(c[2]) * Pc2 + f[1] * w_fn(c[1]) * Pc1
    t1 = f[1] * sum(ww * (vv - c[1]) * (Pc1 - P_r2(c[1] - rho[0] * (vv - c[1]))[0]) for vv, ww in M1 if vv > c[1])
    t2 = -F[1] * sum(ww * (vv - c[2]) * (Pc2 - P_r2(c[2] - rho[1] * (vv - c[2]))[0]) for vv, ww in M1 if vv > c[2])
    t3r = -f[2] * (1.0 + rho[1]) * sum(
        ww * (vv - c[2]) ** 2 * (dPc1_r if vv == 1.0 else P_r2(c[2] - rho[1] * (vv - c[2]), "left")[1])
        for vv, ww in M1 if vv > c[2]
    )
    t3l = -f[2] * (1.0 + rho[1]) * sum(
        ww * (vv - c[2]) ** 2 * (dPc1_l if vv == 1.0 else P_r2(c[2] - rho[1] * (vv - c[2]), "left")[1])
        for vv, ww in M1 if vv > c[2]
    )
    return {
        "k": k, "K": K, "tau": tau, "s": sv, "c1": float(c[1]), "c2": float(c[2]), "T": float(c[m]),
        "dP_c1_r": float(dPc1_r), "dP_c1_l": float(dPc1_l), "jump_dP": float(dPc1_r - dPc1_l),
        "KP_s": float(KPs), "KP_c2": float(KP2), "t1": float(t1), "t2": float(t2),
        "t3_r": float(t3r), "t3_l": float(t3l),
        "ratio_r": float(abs((t1 + t2 + t3r) / KP2)),
        "ratio_l": float(abs((t1 + t2 + t3l) / KP2)),
    }


def eval_er_mesh_j2(H: float, a: float, n: int, n_pts: int = 8, fixed_opt_g: bool = False) -> Dict:
    dd = bellam_cont(H, a, 500)
    rs_c, sA = dd["rs"], dd["sqrtA"]
    dr_c = rs_c[1] - rs_c[0]
    cum = np.concatenate([[0.0], np.cumsum(0.5 * dr_c * (sA[:-1] + sA[1:]))])
    cum /= cum[-1]
    cs_T1 = np.interp(np.linspace(0.0, 1.0, n + 1), cum, rs_c)
    cs = cs_T1[1:] / H
    p = dd["p"]
    sv = a / H
    Fs_d = (1.0 - 1.0 / H) / (1.0 - cs)
    av = np.array([(Fs_d[0] - p) / Fs_d[0]] + [(Fs_d[i] - Fs_d[i - 1]) / Fs_d[i] for i in range(1, n)])
    x = 1.0 - sv
    P = np.ones(n + 1)
    for i in range(n):
        P[i + 1] = P[i] * (1.0 - av[i])
    q = float(P[n])
    M = float(q * (1.0 / q - 1.0 - np.sum(av) * x))
    c = np.array([0.0] + [1.0 - P[i] * x for i in range(1, n + 1)])
    f = np.array([q] + [q * av[i - 1] / P[i] for i in range(1, n + 1)])
    F = np.cumsum(f)
    rho = av / (1.0 - av)
    sx = [np.linspace(sv, c[1], n_pts + 1)] + [np.linspace(c[i], c[i + 1], n_pts + 1) for i in range(1, n)]
    sal = [np.ones(n_pts + 1)]
    sbe = [1.0 / (f[0] * sx[0])]
    for i in range(1, n):
        xs = sx[i]
        al = np.empty(n_pts + 1)
        be = np.empty(n_pts + 1)
        for idx, v in enumerate(xs):
            Ev = float(np.sum(f[: i + 1] * (v - c[: i + 1])))
            sa = sb = 0.0
            for l in range(1, i + 1):
                if v > c[l]:
                    tl = c[l] - rho[l - 1] * (v - c[l])
                    sa += f[l] * (v - c[l]) * float(np.interp(tl, sx[l - 1], sal[l - 1]))
                    sb += f[l] * (v - c[l]) * float(np.interp(tl, sx[l - 1], sbe[l - 1]))
            al[idx] = 1.0 + sa / Ev
            be[idx] = (1.0 + sb) / Ev
        sal.append(al)
        sbe.append(be)
    Sa = sum(f[i] * (1.0 - c[i]) * sal[i - 1][0] for i in range(1, n + 1))
    Sb = sum(f[i] * (1.0 - c[i]) * sbe[i - 1][0] for i in range(1, n + 1))
    K = float((1.0 + M * Sb) / Sa)
    lam = 1.0 / (1.0 + K)
    tau = K * lam
    ell = M / (f[0] * K)
    if fixed_opt_g:
        return {"g_n": tau, "K": K}

    def P_any(v: float) -> float:
        if v <= ell:
            return 0.0
        for i in range(n):
            if v <= c[i + 1]:
                return lam * (K * float(np.interp(v, sx[i], sal[i])) - M * float(np.interp(v, sx[i], sbe[i])))
        return tau

    def P_r2(v: float, side: str = "right") -> Tuple[float, float]:
        if v <= ell:
            return 0.0, 0.0
        if v < c[1] or (v == c[1] and side == "left"):
            return lam * (K - M / (f[0] * v)), lam * M / (f[0] * v * v)
        t1 = c[1] - rho[0] * (v - c[1])
        nt1, npt1 = K - M / (f[0] * t1), M / (f[0] * t1 * t1)
        Ev = f[0] * v + f[1] * (v - c[1])
        nv = K + (f[1] * (v - c[1]) * nt1 - M) / Ev
        npv = ((K - nv) * F[1] + f[1] * nt1 - f[1] * (v - c[1]) * rho[0] * npt1) / Ev
        return lam * nv, lam * npv

    rs_H = dd["rs"] / H
    q_H = dd["qs"] * H
    b_m = dd["b_mass"]
    P_rs = np.array([P_any(v) for v in rs_H])
    DP_c = lambda s0: lam * b_m + float(np.trapezoid((tau - P_rs[rs_H >= s0]) * q_H[rs_H >= s0], rs_H[rs_H >= s0]))
    w_c = lambda s0: (1.0 - s0) + float(np.trapezoid((rs_H[rs_H >= s0] - s0) * q_H[rs_H >= s0], rs_H[rs_H >= s0]))
    Pc1, dPc1_l = P_r2(c[1], "left")
    _, dPc1_r = P_r2(c[1], "right")
    Pc2, _ = P_r2(c[2], "left")
    sg1, sg2 = np.linspace(0.0, c[1], 100), np.linspace(c[1], c[2], 100)
    KP2 = (
        F[0] * (np.trapezoid([DP_c(float(xx)) for xx in sg1], sg1) - w_c(float(c[1])) * Pc1)
        + F[1] * (np.trapezoid([DP_c(float(xx)) for xx in sg2], sg2) - (w_c(float(c[2])) * Pc2 - w_c(float(c[1])) * Pc1))
    )
    t1 = f[1] * (1.0 - c[1]) * (Pc1 - P_r2(c[1] - rho[0] * (1.0 - c[1]))[0])
    t2 = -F[1] * (1.0 - c[2]) * (Pc2 - P_r2(c[2] - rho[1] * (1.0 - c[2]))[0])
    t3r = -f[2] * (1.0 + rho[1]) * (1.0 - c[2]) ** 2 * dPc1_r
    t3l = -f[2] * (1.0 + rho[1]) * (1.0 - c[2]) ** 2 * dPc1_l
    m2 = rs_H > c[2]
    r2 = rs_H[m2]
    t2 += -F[1] * float(np.trapezoid(q_H[m2] * (r2 - c[2]) * (Pc2 - np.array([P_r2(float(c[2] - rho[1] * (v - c[2])))[0] for v in r2])), r2))
    t3_q = -f[2] * (1.0 + rho[1]) * float(np.trapezoid(q_H[m2] * (r2 - c[2]) ** 2 * np.array([P_r2(float(c[2] - rho[1] * (v - c[2])), "left")[1] for v in r2]), r2))
    t3r += t3_q
    t3l += t3_q
    return {
        "k": n + 1, "H": H, "a": a, "g_n": tau, "K": K,
        "dP_c1_r": float(dPc1_r), "dP_c1_l": float(dPc1_l),
        "KP_c2": float(KP2), "t1": float(t1), "t2": float(t2),
        "t3_r": float(t3r), "t3_l": float(t3l),
        "ratio_r": float(abs((t1 + t2 + t3r) / KP2)),
        "ratio_l": float(abs((t1 + t2 + t3l) / KP2)),
    }


def main() -> None:
    cont = compute_continuum_limits(Mgrid=1600)
    print("=== CONTINUUM LIMITS (Mgrid=1600) ===")
    print(json.dumps({k: cont[k] for k in ["H_star", "a_star", "g_star", "p_star", "m_star", "b_star",
                                            "N_a", "Np_a", "D_a", "w_a", "J_a", "J_1", "Np_1",
                                            "ZL_a", "Z2_a", "B_star", "C_ER", "y_star", "K_y_star",
                                            "sigma_H_a", "kappa_shift_exact_T1", "kappa_shift_dir_T1",
                                            "kappa_mesh_contQ_T1", "kappa_mesh_trueQ_T1", "limits_j2",
                                            "limits_optimal_trueQ_by_j", "top_end_limit_contQ"]}, indent=2))

    exact_rows = []
    print("\n=== EXACT OPTIMAL STAIRCASES (k=3..14, exact tree Q1) ===")
    for k in range(3, 15):
        row = optimize_exact_staircase(k)
        exact_rows.append(row)
        print(f"  k={k:2d}: K={row['K']:.5f} dP+={row['dP_c1_r']:.3f} dP-={row['dP_c1_l']:.3f} "
              f"KP2={row['KP_c2']:+.5f} t1={row['t1']:+.5f} t2={row['t2']:+.5f} t3r={row['t3_r']:+.5f} "
              f"|RHSr/KP|={row['ratio_r']:.5f} |RHSl/KP|={row['ratio_l']:.5f}")

    er_opt_rows = []
    print("\n=== SHIFTED ER-MESH STAIRCASES (k=15..25, 50, 100, 200; contQ proxy) ===")
    sH, sA = cont["sigma_H_a"]
    for k in list(range(15, 26)) + [50, 100, 200]:
        n = k - 1
        H0, a0 = H_STAR + sH / n, A_STAR + sA / n
        if k <= 25:
            res = optimize.minimize(
                lambda x: eval_er_mesh_j2(float(x[0]), float(x[1]), n, n_pts=6, fixed_opt_g=True)["g_n"],
                [H0, a0], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-10, "maxiter": 60},
            )
            H_o, a_o = float(res.x[0]), float(res.x[1])
        else:
            H_o, a_o = H0, a0
        row = eval_er_mesh_j2(H_o, a_o, n, n_pts=8)
        er_opt_rows.append(row)
        print(f"  k={k:3d}: K={row['K']:.5f} n(g-G)={n*(row['g_n']-cont['g_star']):.5f} "
              f"dP+={row['dP_c1_r']:.3f} n*KP2={n*row['KP_c2']:+.4f} "
              f"|RHSr/KP|={row['ratio_r']:.5f} |RHSl/KP|={row['ratio_l']:.5f}")

    er_fix_rows = []
    print("\n=== FIXED-(H*, a*) ER-MESH STAIRCASES (k=10, 20, 50, 100, 200; contQ proxy) ===")
    for k in [10, 20, 50, 100, 200]:
        n = k - 1
        row = eval_er_mesh_j2(H_STAR, A_STAR, n, n_pts=8)
        er_fix_rows.append(row)
        print(f"  k={k:3d}: K={row['K']:.5f} dP+={row['dP_c1_r']:.3f} n*KP2={n*row['KP_c2']:+.4f} "
              f"|RHSr/KP|={row['ratio_r']:.5f} |RHSl/KP|={row['ratio_l']:.5f}")

    out = {"continuum": cont, "exact_k3_14": exact_rows, "er_opt_k15_200": er_opt_rows, "er_fixed_k10_200": er_fix_rows}
    out_path = HERE / "a1_asymptotics.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
