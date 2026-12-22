#!/usr/bin/env python3
"""Primal worst-buyer LP solver (HiGHS) + exact eq. (10)/(11)/(12)/(13)/(15) evaluators.

Provides both float (numpy/scipy) routines for fast adversarial attacks and exact
stdlib fractions.Fraction routines (zero floats) for independent verification.
"""

from __future__ import annotations

import math
import sys
from bisect import bisect_right
from fractions import Fraction as Q
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
BREAKER_DIR = HERE.parent.parent / "breaker"
sys.path.insert(0, str(BREAKER_DIR))
import canonical_k as ck  # noqa: E402


# ---------------------------------------------------------------------------
# Seller utility: exact welfare & loss under adverse ties (float)
# ---------------------------------------------------------------------------

def float_seller_from_cf(c: Sequence[float], f: Sequence[float]):
    """Build canonical_k float seller tuple directly from (c, f)."""
    k = len(c)
    if k < 2 or len(f) != k:
        return None
    if abs(c[0]) > 1e-15 or not (0.0 < c[-1] < 1.0):
        return None
    for i in range(k - 1):
        if not (c[i] < c[i + 1]):
            return None
    if any(fi <= 0.0 for fi in f):
        return None
    sf = sum(f)
    f = [fi / sf for fi in f]
    F = []
    acc = 0.0
    for fi in f:
        acc += fi
        F.append(acc)
    F[-1] = 1.0
    a = [f[i] / F[i] for i in range(1, k)]
    P = [1.0]
    for ai in a:
        if not (0.0 < ai < 1.0):
            return None
        P.append(P[-1] * (1.0 - ai))
    Y = [(1.0 - c[i]) / P[i] for i in range(1, k)]
    return ck.float_seller_from_aY(a, Y)


def float_Wstar(seller_tuple, v: float) -> float:
    """First-best welfare W*(F, v) = M + E(v)."""
    k, a, Y, P, q, c, F, f, fc_pref, M, d, w, Fbar = seller_tuple
    if v <= 0.0:
        return M
    j = bisect_right(c, v)
    return M + v * F[j - 1] - fc_pref[j]


def float_E(seller_tuple, v: float) -> float:
    if v <= 0.0:
        return 0.0
    k, a, Y, P, q, c, F, f, fc_pref, M, d, w, Fbar = seller_tuple
    j = bisect_right(c, v)
    return v * F[j - 1] - fc_pref[j]


def float_welfare_at_R(seller_tuple, R: float, v: float) -> float:
    """True welfare W_R(F, v) under adverse ties (smallest optimal price wins)."""
    k, a, Y, P, q, c, F, f, fc_pref, M, d, w, Fbar = seller_tuple
    if v <= 0.0 or R >= v or R < 0.0:
        return M
    l = bisect_right(c, R) - 1
    if l < 0:
        return M
    best_prof = (v - R) * F[l]
    best_wel = M + v * F[l] - fc_pref[l + 1]
    tie_tol = 1e-13 * max(1.0, abs(best_prof))
    for m in range(l + 1, k):
        cm = c[m]
        if cm >= v:
            break
        prof = (v - cm) * F[m]
        if prof > best_prof + tie_tol:
            best_prof = prof
            best_wel = M + v * F[m] - fc_pref[m + 1]
            tie_tol = 1e-13 * max(1.0, abs(best_prof))
    return best_wel


def float_reserve_cuts(seller_tuple, buyers: Sequence[float]) -> List[float]:
    """Build complete adverse-tie reserve probe grid (cuts + midpoints + tail)."""
    k, a, Y, P, q, c, F, f, fc_pref, M, d, w, Fbar = seller_tuple
    cuts = set(c)
    for v in buyers:
        if v >= 0.0:
            cuts.add(float(v))
        if v <= 0.0:
            continue
        for j in range(k - 1):
            if c[j] >= v:
                break
            Fj = F[j]
            cj = c[j]
            cj1 = c[j + 1]
            for i in range(j + 1, k):
                if c[i] >= v:
                    break
                t = v - (v - c[i]) * F[i] / Fj
                if cj - 1e-15 <= t <= cj1 + 1e-15:
                    cuts.add(min(cj1, max(cj, t)))
    sc = sorted(cuts)
    dedup = [sc[0]]
    for x in sc[1:]:
        if x - dedup[-1] > 1e-13:
            dedup.append(x)
    probes = list(dedup)
    for l, r in zip(dedup, dedup[1:]):
        probes.append(0.5 * (l + r))
    probes.append(dedup[-1] + 0.5)
    return probes


# ---------------------------------------------------------------------------
# Canonical K* solver and argmax buyer-tree extractor
# ---------------------------------------------------------------------------

def solve_K_star(seller_tuple, n_grid: int = 160, tol: float = 1e-13) -> Dict:
    """Solve for unique K* > 0 where max(S(F; K), N_K(c_{k-1})) = 1."""
    c_top = seller_tuple[5][-1]

    def gap(K: float) -> Tuple[float, float, float, ck.FloatCanonicalEnv]:
        env = ck.FloatCanonicalEnv(seller_tuple, K, n_grid=n_grid)
        S = env.score()[0]
        NK_top = env.n(c_top) / (1.0 + K)
        return max(S, NK_top) - 1.0, S, NK_top, env

    lo = 0.2
    while gap(lo)[0] >= 0.0:
        lo *= 0.5
        if lo < 1e-8:
            break
    hi = 8.0
    while gap(hi)[0] <= 0.0:
        hi *= 2.0
        if hi > 1e6:
            break
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if gap(mid)[0] > 0.0:
            hi = mid
        else:
            lo = mid
        if hi - lo <= tol * max(1.0, mid):
            break
    K = 0.5 * (lo + hi)
    _, S, NK_top, env = gap(K)
    return {
        "K": K,
        "gamma": K / (1.0 + K),
        "lam": 1.0 / (1.0 + K),
        "S": S,
        "NK_top": NK_top,
        "env": env,
        "all_mono": env._all_mono,
        "binding": "high" if S >= NK_top - 1e-10 else "low_top",
    }


def _argmax_psi_up_to(env: ck.FloatCanonicalEnv, t: float, n_sub: int = 128) -> float:
    """Find u* in (0, t] attaining n_K(t) = psi(u*) (largest? no, smallest near global max)."""
    if t <= env.c[1]:
        return t
    c = env.c
    j_max = bisect_right(c, t)
    if j_max >= env.k:
        j_max = env.k - 1
    while j_max >= 2 and c[j_max - 1] >= t:
        j_max -= 1
    best_u = env.v_act
    best_val = 0.0
    # Check c_1
    if env.c[1] > env.v_act:
        v1 = env.K - env.d / env.c[1]
        if v1 > best_val:
            best_val = v1
            best_u = env.c[1]
    base_knots = [env.v_act] + list(c[1:-1])
    for j in range(2, j_max + 1):
        for (uL, uR, mr) in env.subs[j]:
            if uL >= t:
                break
            hi = min(uR, t)
            if env.seg_mono[j]:
                val = env._psi_on_mr_fn(j, hi, mr, env.n)
                if val > best_val + 1e-13:
                    best_val = val
                    best_u = hi
                continue
            pts = [uL + (hi - uL) * q / n_sub for q in range(n_sub + 1)]
            for (m_i, r_i) in mr:
                if r_i < 0:
                    continue
                ratio = env.Fbar[m_i] / env.Fbar[r_i]
                denom = 1.0 - ratio
                for knot in base_knots:
                    if 0.0 < knot < c[j - 1]:
                        up = (knot - c[m_i] * ratio) / denom
                        if uL < up < hi:
                            pts.append(up)
            pts.sort()
            vals = [env._psi_on_mr_fn(j, u, mr, env.n) for u in pts]
            for ip, (u, vp) in enumerate(zip(pts, vals)):
                if vp > best_val + 1e-13:
                    best_val = vp
                    best_u = u
                if 0 < ip < len(pts) - 1 and vp >= vals[ip - 1] and vp >= vals[ip + 1] and vp > best_val - 1e-10:
                    # Golden section
                    ga, gb = pts[ip - 1], pts[ip + 1]
                    phi = 0.6180339887498949
                    x1 = gb - phi * (gb - ga)
                    x2 = ga + phi * (gb - ga)
                    f1 = env._psi_on_mr_fn(j, x1, mr, env.n)
                    f2 = env._psi_on_mr_fn(j, x2, mr, env.n)
                    for _ in range(30):
                        if f1 < f2:
                            ga = x1
                            x1, f1 = x2, f2
                            x2 = ga + phi * (gb - ga)
                            f2 = env._psi_on_mr_fn(j, x2, mr, env.n)
                        else:
                            gb = x2
                            x2, f2 = x1, f1
                            x1 = gb - phi * (gb - ga)
                            f1 = env._psi_on_mr_fn(j, x1, mr, env.n)
                    for ux, fx in ((x1, f1), (x2, f2)):
                        if fx > best_val + 1e-13:
                            best_val = fx
                            best_u = ux
    return best_u


def extract_canonical_buyers(seller_tuple, env: ck.FloatCanonicalEnv, include_top: bool = False) -> Dict[float, float]:
    """Extract canonical tree buyer measure (unnormalized, root mass 1 at v=1)."""
    c, F, f = seller_tuple[5], seller_tuple[6], seller_tuple[7]
    buyers: Dict[float, float] = {}

    def add_mass(v: float, m: float) -> None:
        # Merge nearly identical buyer values (within 1e-12)
        for kv in list(buyers.keys()):
            if abs(kv - v) <= 1e-12:
                buyers[kv] += m
                return
        buyers[v] = m

    stack: List[Tuple[float, float]] = [(1.0, 1.0)]
    add_mass(1.0, 1.0)
    visited = 0
    while stack and visited < 4000:
        v, w = stack.pop()
        visited += 1
        th = ck.float_theta_at(c, F, v)
        for idx, (ti, _mi, ri) in enumerate(th):
            if ri < 0 or ti <= env.v_act + 1e-14:
                continue
            i = idx + 1
            u = _argmax_psi_up_to(env, ti)
            if u <= env.v_act + 1e-14:
                continue
            eu = float_E(seller_tuple, u)
            if eu <= 1e-15:
                continue
            wu = w * f[i] * (v - c[i]) / eu
            add_mass(u, wu)
            if u > c[1] + 1e-14:
                stack.append((u, wu))
    return buyers


def solve_worst_buyer_lp(
    seller_tuple,
    extra_buyers: Optional[Sequence[float]] = None,
    max_cg_iters: int = 8,
    n_grid: int = 160,
    restrict_below_top_cost: bool = True,
) -> Dict:
    """Solve primal worst-buyer LP (HiGHS) with column generation over v in (0, R_0] U {1}.

    Returns gamma, K, lam, M1 (dict v->mass with M1[1.0]==1 if one-high), primal/dual checks.
    """
    k, a, Y, P, q, c, F, f, fc_pref, M, d, w, Fbar = seller_tuple
    kinfo = solve_K_star(seller_tuple, n_grid=n_grid)
    env = kinfo["env"]
    can_buyers = extract_canonical_buyers(seller_tuple, env)

    # Seed candidate buyer values (always put 1.0 at index 0)
    V_set = {1.0}
    for v in can_buyers:
        if 0.0 < v < 1.0:
            V_set.add(v)
    if extra_buyers:
        for v in extra_buyers:
            if 0.0 < v < 1.0 and (not restrict_below_top_cost or v <= c[-1] + 1e-15):
                V_set.add(float(v))
    # Add costs as potential atoms (avoid exact duplicates)
    for ci in c[1:]:
        V_set.add(float(ci))

    def dedup_V(s_in) -> List[float]:
        vals = sorted(x for x in s_in if 0.0 < x < 1.0)
        out = [1.0]
        for x in vals:
            if all(abs(x - y) > 1e-11 for y in out):
                out.append(x)
        return out

    V = dedup_V(V_set)
    # Candidate scan grid for column generation
    hi_scan = c[-1] if restrict_below_top_cost else 1.0 - 1e-9
    scan_grid = list(np.linspace(max(1e-5, env.v_act * 0.9), hi_scan, 320))
    for ci in c[1:]:
        if ci < hi_scan:
            scan_grid.extend([max(1e-6, ci - 1e-7), ci, min(hi_scan, ci + 1e-7)])

    gamma_lp = float("nan")
    V_sol: List[float] = list(V)
    m_vec = np.zeros(len(V))
    M1: Dict[float, float] = {}
    dual_R: List[Tuple[float, float]] = []
    worst_cg_viol = 0.0
    m1_mass = 0.0

    for cg_it in range(max_cg_iters):
        R_grid = float_reserve_cuts(seller_tuple, V)
        nV = len(V)
        nR = len(R_grid)
        # Vars: [gamma, m_0, ..., m_{nV-1}]
        c_obj = np.zeros(1 + nV)
        c_obj[0] = 1.0
        Wstar_vec = np.array([float_Wstar(seller_tuple, v) for v in V])
        A_eq = np.zeros((1, 1 + nV))
        A_eq[0, 1:] = Wstar_vec
        b_eq = np.array([1.0])

        A_ub = np.zeros((nR, 1 + nV))
        A_ub[:, 0] = -1.0
        for ri, R in enumerate(R_grid):
            for vi, v in enumerate(V):
                A_ub[ri, 1 + vi] = float_welfare_at_R(seller_tuple, R, v)
        b_ub = np.zeros(nR)
        bounds = [(0.0, 1.0)] + [(0.0, None)] * nV

        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        if not res.success:
            raise RuntimeError(f"LP failed: {res.message}")
        gamma_lp = float(res.fun)
        V_sol = list(V)
        m_vec = np.maximum(0.0, res.x[1:])
        m1_mass = float(m_vec[0])

        # Extract dual reserve law: res.ineqlin.marginals <= 0, sum == -1
        marg = res.ineqlin.marginals
        dual_R = [(R_grid[i], float(-marg[i])) for i in range(nR) if marg[i] < -1e-12]
        dtot = sum(w_r for _, w_r in dual_R)
        if dtot > 0:
            dual_R = [(r, w_r / dtot) for r, w_r in dual_R]

        # Column generation check against dual reserve law
        best_viol = 0.0
        best_v = None
        for v in scan_grid:
            ws = float_Wstar(seller_tuple, v)
            ew = sum(w_r * float_welfare_at_R(seller_tuple, r, v) for r, w_r in dual_R)
            viol = gamma_lp - ew / ws
            if viol > best_viol:
                best_viol = viol
                best_v = float(v)
        worst_cg_viol = best_viol
        if best_v is not None and best_viol > 1e-8 and cg_it < max_cg_iters - 1 and all(abs(best_v - y) > 1e-10 for y in V):
            V.append(best_v)
            V = dedup_V(V)
        else:
            break

    # Build M_1 (rescale so M_1(1.0) = 1.0 if m_vec[0] > 0)
    if m1_mass > 1e-12:
        M1 = {V_sol[i]: float(m_vec[i] / m1_mass) for i in range(len(V_sol)) if m_vec[i] / m1_mass > 1e-12}
    else:
        # Fallback: unnormalized m_vec
        M1 = {V_sol[i]: float(m_vec[i]) for i in range(len(V_sol)) if m_vec[i] > 1e-12}

    # Independent check of max_R W_R(F, M1) / W*(F, M1)
    R_chk = float_reserve_cuts(seller_tuple, list(M1.keys()))
    FB = sum(mass * float_Wstar(seller_tuple, v) for v, mass in M1.items())
    W_vals = [sum(mass * float_welfare_at_R(seller_tuple, r, v) for v, mass in M1.items()) for r in R_chk]
    max_W = max(W_vals)
    ratio_chk = max_W / FB
    best_R = R_chk[W_vals.index(max_W)]

    return {
        "gamma_lp": gamma_lp,
        "gamma_can": kinfo["gamma"],
        "K_can": kinfo["K"],
        "lam_can": kinfo["lam"],
        "S_can": kinfo["S"],
        "NK_top_can": kinfo["NK_top"],
        "binding": kinfo["binding"],
        "all_mono": kinfo["all_mono"],
        "M1": M1,
        "m1_mass_norm": m1_mass,
        "supp_Q1_max": max([v for v in M1 if v < 1.0 - 1e-12], default=0.0),
        "n_buyers_M1": len(M1),
        "ratio_chk": ratio_chk,
        "best_R": best_R,
        "worst_cg_viol": worst_cg_viol,
        "dual_R": dual_R,
        "can_buyers": can_buyers,
        "env": env,
    }


# ---------------------------------------------------------------------------
# Theorem 3 eq. (10), (11), (15) exact evaluators (float)
# ---------------------------------------------------------------------------

def float_P_and_Pp(env_X: ck.FloatCanonicalEnv, lam: float, s: float, side: str = "right") -> Tuple[float, float]:
    """Compute P(s) = lam * n_X(s) and one-sided derivative P'(s+/-) accurately via FD on n_X."""
    if s <= env_X.v_act:
        if s < env_X.v_act or side == "left":
            return 0.0, 0.0
        # right derivative at activation
        return 0.0, lam * env_X.d / (env_X.v_act * env_X.v_act)
    val = lam * env_X.n(s)
    h = 1e-7 * max(1.0, s)
    if side == "right":
        s2 = min(env_X.c[-1] - 1e-12, s + h)
        if s2 <= s:
            s2 = s - h
            return val, (val - lam * env_X.n(s2)) / (s - s2)
        return val, (lam * env_X.n(s2) - val) / (s2 - s)
    else:
        s2 = max(0.0, s - h)
        if s2 >= s:
            return val, 0.0
        return val, (val - lam * env_X.n(s2)) / (s - s2)


def _gauss_legendre_16():
    # Precompute once via numpy
    return np.polynomial.legendre.leggauss(16)


_GL_X, _GL_W = _gauss_legendre_16()


def _integral_on_interval(fn: Callable[[float], float], a: float, b: float) -> float:
    if b <= a:
        return 0.0
    mid = 0.5 * (a + b)
    half = 0.5 * (b - a)
    return float(half * sum(float(w) * fn(float(mid + half * x)) for x, w in zip(_GL_X, _GL_W)))


def evaluate_eq10(
    F_old,
    X_new,
    M1: Dict[float, float],
    lam: float,
    n_grid: int = 160,
    also_decompose: bool = True,
) -> Dict:
    """Evaluate Theorem 3 eq. (10) for comparison of competitor X_new against F_old on M1 at lam.

    Note:
      - Direct exact identity: RHS(10) = new_excess - old_excess, where
        excess(Y) = E_{nu_P, M1}[L_Y(R, v) - lam * W_Y(v)],
        nu_P = dP|_{[0, R_0]} + (1 - P(R_0)) delta_{R_0}.
      - Decomposed formula: int_0^{R_0} (X(s) - F_old(s)) J_P(s) ds + R_{F_old}(P) - R_X(P).
    """
    K = (1.0 - lam) / lam
    env_X = ck.FloatCanonicalEnv(X_new, K, n_grid=n_grid)
    c_old, F_old_cdf, f_old = F_old[5], F_old[6], F_old[7]
    c_X, F_X_cdf, f_X = X_new[5], X_new[6], X_new[7]
    R0 = max(c_old[-1], c_X[-1], max((v for v in M1 if v < 1.0 - 1e-12), default=0.0))
    assert R0 < 1.0
    # Wait: if R0 > c_X[-1], FloatCanonicalEnv.n(s) works up to c_X[-1]? Check!
    # In canonical_k.py, FloatCanonicalEnv.n(v) only extends to c_X[-1] unless we extend psi!
    # For our motions/hole-flattening, max(supp(Q1)) <= c_old[-1] and c_X[-1] <= c_old[-1], so R0 = c_old[-1].
    # If c_X[-1] < R0 (e.g. collapsed top hole), evaluate raw P on (c_X[-1], R0] using c_X[-1]'s row!
    def n_X_ext(v: float) -> float:
        if v <= 0.0:
            return 0.0
        if v <= c_X[-1]:
            return env_X.n(v)
        # Compute psi_X(v) directly using costs c_X (all < v) and running max with env_X.n(c_X[-1])
        cur = env_X.n(c_X[-1])
        # Simple max check over (c_X[-1], v] using 40 points
        best = cur
        for u in np.linspace(c_X[-1], v, 40):
            th = ck.float_theta_at(c_X, F_X_cdf, float(u))
            num = -X_new[10]  # -d
            for idx, (ti, _mi, ri) in enumerate(th):
                if ri < 0 or ti <= 0.0:
                    continue
                i = idx + 1
                num += X_new[11][i] * (float(u) - c_X[i]) * env_X.n(ti)
            eu = float_E(X_new, float(u)) / X_new[4]
            val = K + num / eu
            if val > best:
                best = val
        return best

    def P_val(v: float) -> float:
        return lam * n_X_ext(v)

    # Check (H2) for X_new at K: S_X and P(R0)
    S_X, _, _ = env_X.score()
    P_R0 = P_val(R0)
    H2_holds = (P_R0 <= 1.0 + 1e-11) and (S_X <= 1.0 + 1e-11)

    # Compute R_Y(P) for any seller Y
    def shading_R(Y_tup) -> float:
        cy, Fy, fy = Y_tup[5], Y_tup[6], Y_tup[7]
        tot = 0.0
        for i in range(1, len(cy)):
            ci = cy[i]
            Pci = P_val(ci)
            for v, mass in M1.items():
                if v <= ci + 1e-15:
                    continue
                th = ck.float_theta_at(cy, Fy, v)
                ti, _mi, ri = th[i - 1]
                Pti = P_val(ti) if (ri >= 0 and ti > 0.0) else 0.0
                tot += fy[i] * mass * (v - ci) * (Pci - Pti)
        return tot

    # Compute exact integral using formula (B) from PROJECTION_AND_VARIATION.md line 282:
    # E_{nu_P}[L_Y(R, v)] = (1 - P(v)) E_Y(v) 1_{v<=R0} + sum_{0<c<v} f_Y(c)(v-c)P(c) - R_Y(P, v)
    # and E_{nu_P}[W_Y(v)] = M_Y + E_Y(v) - E_{nu_P}[L_Y(R, v)]
    # So E[L_Y - lam W_Y] directly!
    def excess_of(Y_tup) -> Tuple[float, float, float]:
        # Returns (excess, R_Y, posting_part)
        cy, Fy, fy = Y_tup[5], Y_tup[6], Y_tup[7]
        MY = Y_tup[9]
        R_Y = shading_R(Y_tup)
        post = 0.0
        other = 0.0
        for v, mass in M1.items():
            Ev = float_E(Y_tup, v)
            WY = MY + Ev
            if v <= R0 + 1e-14:
                # Pad at R0 shuts out v <= R0
                Pv = P_val(v)
                other += mass * ((1.0 - Pv) * Ev - lam * WY)
            else:
                # v = 1 > R0: pad at R0 trades efficiently with v = 1!
                # Loss = sum_{0<c<1} f_Y(c)(1-c)P(c) - R_Y(1)
                other += mass * (-lam * WY)
            for i in range(1, len(cy)):
                ci = cy[i]
                if ci < v - 1e-15:
                    post += mass * fy[i] * (v - ci) * P_val(ci)
        return post + other - R_Y, R_Y, post

    new_exc, R_new, _ = excess_of(X_new)
    old_exc, R_old, _ = excess_of(F_old)
    rhs_direct = new_exc - old_exc

    integral_term = float("nan")
    if also_decompose:
        # Compute int_0^{R0} (X(s) - F_old(s)) J_P(s) ds piecewise
        knots = set([0.0, R0, env_X.v_act]) | set(c_old) | set(c_X)
        for v in M1:
            if 0.0 < v < R0:
                knots.add(v)
        # Add crossing points and cost preimages inside c_X segments
        for j in range(2, env_X.k):
            for (uL, uR, mr) in env_X.subs[j]:
                knots.add(uL)
                knots.add(uR)
        ks = sorted(x for x in knots if 0.0 <= x <= R0)
        ded = [ks[0]]
        for x in ks[1:]:
            if x - ded[-1] > 1e-12:
                ded.append(x)

        b_Q1 = sum(mass for v, mass in M1.items() if v < 1.0 - 1e-12)
        M1_items = list(M1.items())
        Q1_items = [(v, m) for v, m in M1_items if v < 1.0 - 1e-12]
        tau = 1.0 - lam

        def cdf_at(Y_tup, s: float) -> float:
            cy, Fy = Y_tup[5], Y_tup[6]
            idx = bisect_right(cy, s) - 1
            return Fy[idx] if idx >= 0 else 0.0

        def J_P_at(s: float) -> float:
            # Evaluate P(s) and P'(s)
            if s <= env_X.v_act:
                Ps, Pps = 0.0, 0.0
            else:
                Ps = P_val(s)
                h = 1e-7 * max(1.0, s)
                Pps = (P_val(s + h) - P_val(max(env_X.v_act, s - h))) / ((s + h) - max(env_X.v_act, s - h))
            Ys = sum(m for v, m in Q1_items if v > s)
            ws = sum(m * (v - s) for v, m in M1_items if v > s)
            Ds = lam * b_Q1 + sum(m * (tau - P_val(v)) for v, m in Q1_items if v > s)
            return (1.0 + Ys) * Ps + Ds - ws * Pps

        integral_term = 0.0
        for a_i, b_i in zip(ded, ded[1:]):
            mid = 0.5 * (a_i + b_i)
            phi_mid = cdf_at(X_new, mid) - cdf_at(F_old, mid)
            if abs(phi_mid) < 1e-15:
                continue
            # Subdivide long intervals for smooth quadrature even if P has a kink from recursive preimage
            n_sp = max(2, int(math.ceil((b_i - a_i) / 0.02)))
            for t_i in range(n_sp):
                sa = a_i + (b_i - a_i) * t_i / n_sp
                sb = a_i + (b_i - a_i) * (t_i + 1) / n_sp
                integral_term += phi_mid * _integral_on_interval(J_P_at, sa, sb)

    return {
        "rhs_direct": rhs_direct,
        "rhs_decomp": integral_term + R_old - R_new if also_decompose else float("nan"),
        "integral_term": integral_term,
        "R_old": R_old,
        "R_new": R_new,
        "new_exc": new_exc,
        "old_exc": old_exc,
        "S_X_at_K": S_X,
        "P_R0": P_R0,
        "H2_holds": H2_holds,
        "eq10_holds": rhs_direct <= 1e-10,
        "R0": R0,
    }


def evaluate_hatJ_and_KP(
    F_old,
    M1: Dict[float, float],
    lam: float,
    j: int,
    n_grid: int = 160,
) -> Dict:
    """Evaluate eq. (11) hat_J(c_{j-1}+; beta_{j-1}), hat_J(c_j-; beta_j) and eq. (15) K_P(c_j) vs RHS."""
    K = (1.0 - lam) / lam
    tau = 1.0 - lam
    env = ck.FloatCanonicalEnv(F_old, K, n_grid=n_grid)
    c, F_cdf, f = F_old[5], F_old[6], F_old[7]
    betas = [0.0] + [f[i] / F_cdf[i - 1] for i in range(1, len(c))]
    M1_items = list(M1.items())
    Q1_items = [(v, m) for v, m in M1_items if v < 1.0 - 1e-12]
    b_Q1 = sum(m for _, m in Q1_items)

    def P_val(s: float) -> float:
        return 0.0 if s <= env.v_act else lam * env.n(s)

    def D_P(s: float, closed: bool) -> float:
        if closed:
            return lam * b_Q1 + sum(m * (tau - P_val(v)) for v, m in Q1_items if v >= s - 1e-13)
        return lam * b_Q1 + sum(m * (tau - P_val(v)) for v, m in Q1_items if v > s + 1e-13)

    def hat_J(x: float, beta: float, side: str) -> float:
        # side='right': v > x; side='left': v >= x (atom at x contributes tau via D_P)
        closed = (side == "left")
        tot = D_P(x, closed=closed)
        for v, m in M1_items:
            if v <= x + 1e-13:
                continue
            t = x - (v - x) * beta
            if t <= env.v_act:
                continue
            # As x moves right (+), t moves right (+), so side stays same!
            Pt, Ppt = float_P_and_Pp(env, lam, t, side=side)
            tot += m * (Pt - (1.0 + beta) * (v - x) * Ppt)
        return tot

    hj_prev_plus = hat_J(c[j - 1], betas[j - 1], side="right")
    hj_curr_minus = hat_J(c[j], betas[j], side="left")

    # K_P(c_j) = int_0^{c_j} F_old(s) J_P(s) ds
    def J_P_at(s: float) -> float:
        if s <= env.v_act:
            Ps, Pps = 0.0, 0.0
        else:
            Ps = P_val(s)
            h = 1e-7 * max(1.0, s)
            Pps = (P_val(s + h) - P_val(max(env.v_act, s - h))) / ((s + h) - max(env.v_act, s - h))
        Ys = sum(m for v, m in Q1_items if v > s)
        ws = sum(m * (v - s) for v, m in M1_items if v > s)
        Ds = lam * b_Q1 + sum(m * (tau - P_val(v)) for v, m in Q1_items if v > s)
        return (1.0 + Ys) * Ps + Ds - ws * Pps

    pts = sorted(set([0.0, env.v_act] + [ci for ci in c if ci <= c[j]] + [v for v, _ in Q1_items if v <= c[j]]))
    ded = [pts[0]]
    for x in pts[1:]:
        if x - ded[-1] > 1e-12:
            ded.append(x)
    KP = 0.0
    for a_i, b_i in zip(ded, ded[1:]):
        mid = 0.5 * (a_i + b_i)
        Fmid = F_cdf[bisect_right(c, mid) - 1]
        n_sp = max(4, int(math.ceil((b_i - a_i) / 0.015)))
        for t_i in range(n_sp):
            sa = a_i + (b_i - a_i) * t_i / n_sp
            sb = a_i + (b_i - a_i) * (t_i + 1) / n_sp
            KP += Fmid * _integral_on_interval(J_P_at, sa, sb)

    # Eq. (15) t -> 0 RHS terms (both right and left derivative at kink if any)
    def T_P(x: float, v: float, beta: float) -> float:
        if v <= x:
            return 0.0
        t = x - (v - x) * beta
        return (v - x) * (P_val(x) - P_val(max(0.0, t)))

    term1 = sum(f[i] * sum(m * T_P(c[i], v, betas[i]) for v, m in M1_items) for i in range(1, j))
    term2 = -F_cdf[j - 1] * sum(m * T_P(c[j], v, betas[j]) for v, m in M1_items)

    def term3(side: str) -> float:
        tot = 0.0
        for v, m in M1_items:
            if v <= c[j] + 1e-13:
                continue
            tj = c[j] - (v - c[j]) * betas[j]
            if tj <= env.v_act:
                continue
            _, Ppt = float_P_and_Pp(env, lam, tj, side=side)
            tot += m * (v - c[j]) ** 2 * Ppt
        return -f[j] * (1.0 + betas[j]) * tot

    t3_r = term3("right")
    t3_l = term3("left")
    return {
        "hatJ_prev_plus": hj_prev_plus,
        "hatJ_curr_minus": hj_curr_minus,
        "KP": KP,
        "RHS15_r": term1 + term2 + t3_r,
        "RHS15_l": term1 + term2 + t3_l,
        "eq12_holds": hj_prev_plus >= -1e-9,
        "eq13_holds": hj_curr_minus <= 1e-9,
        "eq15_r_holds": KP >= (term1 + term2 + t3_r) - 1e-9,
        "eq15_l_holds": KP >= (term1 + term2 + t3_l) - 1e-9,
    }


# ---------------------------------------------------------------------------
# Hole geometry (CONTACT.md §§1, 3)
# ---------------------------------------------------------------------------

def find_holes(seller_tuple) -> List[Dict]:
    """Return list of cells (l, r, B, atoms, is_hole) covering all positive costs.

    Each atom c_i belongs to a unique cell ending at contact r = c_m where
    B = max_{t >= c_i} (1 - t) F(t) = (1 - c_m) F_m, p = max{s < i_start : (1 - c_s) F_s >= B},
    and l = 1 - B / F_p (or None if B > F_0, i.e., p = -1).
    """
    k, c, F, f = seller_tuple[0], seller_tuple[5], seller_tuple[6], seller_tuple[7]
    profs = [(1.0 - c[i]) * F[i] for i in range(k)]
    # Suffix max
    suf_max = [0.0] * k
    suf_arg = [0] * k
    best = -1.0
    barg = k - 1
    for i in range(k - 1, -1, -1):
        if profs[i] >= best:
            best = profs[i]
            barg = i
        suf_max[i] = best
        suf_arg[i] = barg

    cells: List[Dict] = []
    i = 1
    while i < k:
        # Group consecutive indices sharing the same contact r_idx = suf_arg[i]
        # Note: if c_i is a contact (profs[i] >= suf_max[i+1]), its cell is singleton (if preceding prof >= profs[i])
        # Wait: find the first index r_idx >= i such that profs[r_idx] == suf_max[i] (largest r_idx with same B? Smallest!)
        Bi = suf_max[i]
        r_idx = i
        while r_idx < k - 1 and profs[r_idx] < Bi - 1e-14:
            r_idx += 1
        # Preceding contact p_idx < i with profs[p_idx] >= Bi
        p_idx = -1
        for p in range(i - 1, -1, -1):
            if profs[p] >= Bi - 1e-14:
                p_idx = p
                break
        if p_idx >= 0:
            l_val = 1.0 - Bi / F[p_idx]
        else:
            l_val = None  # B > F_0 (zero bypassed!)
        atoms = list(range(i, r_idx + 1))
        is_hole = (len(atoms) >= 2) or (p_idx < i - 1)
        # More precisely, c_i is skipped if profs[i] < Bi - 1e-13!
        has_bypass = any(profs[idx] < Bi - 1e-12 for idx in atoms)
        cells.append({
            "atoms": atoms,
            "p_idx": p_idx,
            "r_idx": r_idx,
            "B": Bi,
            "l": l_val,
            "r": c[r_idx],
            "has_bypass": has_bypass,
        })
        i = r_idx + 1
    return cells


def build_contact_competitor(seller_tuple, mode: str = "flatten_all", tau_thresh: float = 0.0, hole_idx: int = -1):
    """Build CONTACT.md §3 competitor X from bypassed seller_tuple.

    Modes:
      - 'flatten_all': flatten every cell with l >= 0 via z_i = 1 - B / F_i (keep l < 0 untouched? No, collapse l < 0 to 0).
      - 'contact_md_sec3': collapse every cell with (l is None or l < tau_thresh) to 0, flatten remaining via z_i = 1 - B / F_i.
      - 'single_hole': flatten only cell `hole_idx` (must have l >= 0).
      - 'collapse_single_hole': collapse only cell `hole_idx` to 0.
    """
    k, c, F, f = seller_tuple[0], seller_tuple[5], seller_tuple[6], seller_tuple[7]
    cells = find_holes(seller_tuple)
    new_c_map = {0: 0.0}
    new_f_map = {0: f[0]}
    for idx_cell, cell in enumerate(cells):
        collapse = False
        flatten = False
        if mode == "flatten_all":
            if cell["l"] is None or cell["l"] < 0.0:
                collapse = True
            else:
                flatten = True
        elif mode == "contact_md_sec3":
            if cell["l"] is None or cell["l"] < tau_thresh:
                collapse = True
            else:
                flatten = True
        elif mode == "single_hole":
            if idx_cell == hole_idx:
                if cell["l"] is None or cell["l"] < 0.0:
                    return None
                flatten = True
        elif mode == "collapse_single_hole":
            if idx_cell == hole_idx:
                collapse = True
        elif mode == "flatten_retained_only":
            if cell["l"] is not None and cell["l"] >= max(0.0, tau_thresh):
                flatten = True
        else:
            raise ValueError(f"Unknown mode: {mode}")

        for i in cell["atoms"]:
            if collapse:
                new_f_map[0] += f[i]
            elif flatten:
                zi = 1.0 - cell["B"] / F[i]
                new_c_map[i] = zi
                new_f_map[i] = f[i]
            else:
                new_c_map[i] = c[i]
                new_f_map[i] = f[i]

    # Merge equal prices (within 1e-13)
    pairs = sorted((new_c_map[idx], new_f_map[idx]) for idx in new_c_map)
    mc: List[float] = []
    mf: List[float] = []
    for ci, fi in pairs:
        if mc and ci - mc[-1] <= 1e-13:
            mf[-1] += fi
        else:
            mc.append(ci)
            mf.append(fi)
    if len(mc) < 2:
        return None
    return float_seller_from_cf(mc, mf)


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------

def _self_test() -> None:
    print("Self-testing primal_lp.py...")
    # 1. k=3 repo explicit staircase (K = 38653/6825)
    s3 = ck.float_seller_from_aY([1.0 / 6.0, 0.25], [0.875, 0.875])
    sol3 = solve_worst_buyer_lp(s3)
    tau3_exact = 38653.0 / (38653.0 + 6825.0)
    assert abs(sol3["gamma_lp"] - tau3_exact) < 1e-11, (sol3["gamma_lp"], tau3_exact)
    assert abs(sol3["gamma_can"] - tau3_exact) < 1e-11
    assert abs(sol3["ratio_chk"] - tau3_exact) < 1e-11
    assert sol3["m1_mass_norm"] > 0.01
    print(f"  k=3 staircase: gamma_lp={sol3['gamma_lp']:.14f}, exact={tau3_exact:.14f}, nM1={sol3['n_buyers_M1']}, cg={sol3['worst_cg_viol']:.2e}")

    # Test eq. (10) & decomposition on Motion 1 at k=3 explicit
    c3, f3 = s3[5], s3[7]
    t = 0.002
    s3_m1 = float_seller_from_cf([c3[0], c3[1] + t, c3[2]], f3)
    e10 = evaluate_eq10(s3, s3_m1, sol3["M1"], sol3["lam_can"])
    assert abs(e10["rhs_direct"] - e10["rhs_decomp"]) < 1e-7, e10
    kp3 = evaluate_hatJ_and_KP(s3, sol3["M1"], sol3["lam_can"], j=2)
    print(f"  k=3 Motion 1 (t={t}): rhs_dir={e10['rhs_direct']:.3e}, rhs_dec={e10['rhs_decomp']:.3e}, H2={e10['H2_holds']}, S_X={e10['S_X_at_K']:.6f}")
    print(f"  k=3 hatJ/KP: hj1+={kp3['hatJ_prev_plus']:.6f}, hj2-={kp3['hatJ_curr_minus']:.6f}, KP={kp3['KP']:.6f}, RHS15_r={kp3['RHS15_r']:.6f}, RHS15_l={kp3['RHS15_l']:.6f}")

    # 2. Test k=4 bypassed seller (Theorem 1.2 instance)
    s4b = ck.float_seller_from_aY([0.068, 0.331, 0.240], [0.829, 0.968, 0.800])
    sol4b = solve_worst_buyer_lp(s4b)
    print(
        f"  k=4 bypass (Thm1.2): gamma_lp={sol4b['gamma_lp']:.12f}, gamma_can={sol4b['gamma_can']:.12f}, "
        f"ratio_chk={sol4b['ratio_chk']:.12f}, nM1={sol4b['n_buyers_M1']}, cg={sol4b['worst_cg_viol']:.2e}, binding={sol4b['binding']}"
    )
    assert abs(sol4b["gamma_lp"] - sol4b["gamma_can"]) < 1e-8
    holes = find_holes(s4b)
    print(f"  k=4 bypass holes: {holes}")
    X_flat = build_contact_competitor(s4b, mode="flatten_all")
    sol_Xf = solve_worst_buyer_lp(X_flat)
    e10_b = evaluate_eq10(s4b, X_flat, sol4b["M1"], sol4b["lam_can"])
    print(f"  k=4 flatten_all: gamma(X)={sol_Xf['gamma_can']:.12f} vs gamma(F)={sol4b['gamma_can']:.12f}, rhs10={e10_b['rhs_direct']:.3e}, decomp={e10_b['rhs_decomp']:.3e}")


if __name__ == "__main__":
    _self_test()
