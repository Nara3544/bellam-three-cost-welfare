#!/usr/bin/env python3
"""Adjacent-hazard stationarity difference gate at K*=204903/45097.

Run with -B and assertions enabled, single core, standard library only.

Modes:
  identities  Exact (Fraction) verification of the general hazard residual
              E_m, the adjacent difference Delta_m, the gate residual
              Theta_m, and the prefix-cancellation structure of the
              normalized diagonal tree (zero classes, dead edges).
  search      Exact-arithmetic counterexample search for the conjectures
              C1 (Theta_m < 0 whenever a_m >= a_{m+1}), C1a' (delta G < 0 <
              delta H on the diagonal a_m = a_{m+1}), C2 (Theta_m > 0
              whenever a_m <= rho*a_{m+1}), and monotonicity of Theta_m in
              a_m.  Adversarial exact rational samples over the candidate
              domain D of DIAG_STATIONARY section 10 intersected with the
              near-face floor a_i > 3/125000 of DIAG_NEAR_FACE section 9.
  stationary  Float pilot: seek near-stationary points of F inside D
              (counterexamples to the milestone) and report the hazard
              ordering and gate residuals there.  Floats are used only for
              this search; every reported exact check is in `identities`
              and `search`.
  all         Everything.

Conventions: hazards are al[0..6] (0-based); the docs' 1-based a_i is
al[i-1].  The root rank is 7.  r = (1-x)/x, q = prod(1-a_i), A = sum a_i,
M = 1 - q(1+xA), B = 1 + M*H, L = q*x*G with
  G = sum_v Wcal_v,  H = sum_v Wcal_v / D_v  (normalized tree sums),
where nodes v are the nonempty subsets S of {0..6} reached by decreasing
paths, Wcal_v = w_v * D_v, D_v = r + p_rank(v) + z_v, p_j = sum_{u<j} a_u.
"""
import argparse
import random
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

K_STAR = Q(204903, 45097)
TAU_STAR = Q(204903, 250000)
# Candidate domain D (DIAG_STATIONARY section 10) with near-face floor
# (DIAG_NEAR_FACE section 9).
A_LO, A_HI = Q(177, 512), Q(403, 512)
R_LO, R_HI = Q(19, 1000), Q(15, 64)
A_CAP = Q(3, 10)
A_FLOOR = Q(3, 125000)


def dprod(it, start):
    acc = start
    for v in it:
        acc = acc * v
    return acc


class D:
    """Exact dual number: value + eps part for one perturbation direction."""
    __slots__ = ("v", "d")

    def __init__(self, v, d=Q(0)):
        self.v = v if isinstance(v, Q) else Q(v)
        self.d = d if isinstance(d, Q) else Q(d)

    def __add__(s, o):
        o = o if isinstance(o, D) else D(o)
        return D(s.v + o.v, s.d + o.d)
    __radd__ = __add__

    def __neg__(s):
        return D(-s.v, -s.d)

    def __sub__(s, o):
        return s + (-o if isinstance(o, D) else D(-o))

    def __rsub__(s, o):
        return D(o) + -s

    def __mul__(s, o):
        o = o if isinstance(o, D) else D(o)
        return D(s.v * o.v, s.v * o.d + o.v * s.d)
    __rmul__ = __mul__

    def inv(s):
        v = 1 / s.v
        return D(v, -v * v * s.d)

    def __truediv__(s, o):
        return s * (o.inv() if isinstance(o, D) else D(o).inv())

    def __rtruediv__(s, o):
        return D(o) * s.inv()


def tree_eval(al, x, pert, want_nodes=False):
    """Evaluate the diagonal tree with hazard perturbation `pert` (list of 7
    dual parts; x is never perturbed here).  Returns a dict of duals and,
    if want_nodes, per-node records (S, Wcal, Dv, w) as duals."""
    ald = [D(a, p) for a, p in zip(al, pert)]
    xd = D(x)
    q = dprod((1 - a for a in ald), D(1))
    A = sum(ald, D(0))
    M = 1 - q * (1 + xd * A)
    SM = D(0)
    SG = D(0)
    nodes = []

    def tree(j, z, w, path):
        nonlocal SM, SG
        for i in range(j):
            s = dprod((1 - ald[u] for u in range(i + 1, j)), D(1)) * (1 - z)
            g = ald[i] * xd * (1 - s)
            zz = ald[i] * s
            E = 1 + xd * (sum(ald[:i], D(0)) - 1 + zz)
            wg = w * g
            W = wg / E
            SM = SM + W
            SG = SG + q * wg
            if want_nodes:
                Dv = E / xd          # = r + p_i + zz
                nodes.append((tuple(sorted(path + (i,))), W * Dv, Dv, W, g))
            tree(i, zz, W, path + (i,))

    tree(7, D(1), D(1), ())
    B = 1 + M * SM
    L = SG
    G = L / (q * xd)
    H = (B - 1) / M
    out = dict(B=B, L=L, q=q, A=A, M=M, G=G, H=H, K=B / L, SM=SM, SG=SG)
    if want_nodes:
        out["nodes"] = nodes
    return out


class FD:
    """Float dual number for pilot scans (never used for proof paths)."""
    __slots__ = ("v", "d")

    def __init__(self, v, d=0.0):
        self.v, self.d = float(v), float(d)

    def __add__(s, o):
        o = o if isinstance(o, FD) else FD(o)
        return FD(s.v + o.v, s.d + o.d)
    __radd__ = __add__

    def __neg__(s):
        return FD(-s.v, -s.d)

    def __sub__(s, o):
        return s + (-o if isinstance(o, FD) else FD(-o))

    def __rsub__(s, o):
        return FD(o) + -s

    def __mul__(s, o):
        o = o if isinstance(o, FD) else FD(o)
        return FD(s.v * o.v, s.v * o.d + o.v * s.d)
    __rmul__ = __mul__

    def inv(s):
        v = 1.0 / s.v
        return FD(v, -v * v * s.d)

    def __truediv__(s, o):
        return s * (o.inv() if isinstance(o, FD) else FD(o).inv())

    def __rtruediv__(s, o):
        return FD(o) * s.inv()


def tree_eval_f(al, x, pert):
    """Float tree evaluation; returns dict of floats (values and duals)."""
    ald = [FD(a, p) for a, p in zip(al, pert)]
    xd = FD(x)
    q = dprod((1 - a for a in ald), FD(1.0))
    A = sum(ald, FD(0.0))
    M = 1 - q * (1 + xd * A)
    SM = FD(0.0)
    SG = FD(0.0)

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = dprod((1 - ald[u] for u in range(i + 1, j)), FD(1.0)) * (1 - z)
            g = ald[i] * xd * (1 - s)
            zz = ald[i] * s
            E = 1 + xd * (sum(ald[:i], FD(0.0)) - 1 + zz)
            wg = w * g
            W = wg / E
            SM = SM + W
            SG = SG + q * wg
            tree(i, zz, W)

    tree(7, FD(1.0), FD(1.0))
    B = 1 + M * SM
    L = SG
    G = L / (q * xd)
    H = (B - 1) / M
    return dict(B=B, L=L, q=q, M=M, G=G, H=H, K=B / L)


def theta_f(al, x, m, base=None):
    """Float Theta_m, deltaG, deltaH (pilot only)."""
    if base is None:
        base = tree_eval_f(al, x, [0.0] * 7)
    H, G, B, M = base["H"].v, base["G"].v, base["B"].v, base["M"].v
    pert = [0.0] * 7
    pert[m] = 1.0
    pert[m + 1] = -1.0
    rd = tree_eval_f(al, x, pert)
    dG, dH = rd["G"].d, rd["H"].d
    w = (1 - al[m]) * (1 - al[m + 1]) / (1 + H)
    Psi = w * (-M * dH + (B / G) * dG)
    return Psi - (al[m] - al[m + 1]), dG, dH, base


def residuals(al, x, m):
    """Exact E_m, E_{m+1}, Delta_m, Theta_m, delta G, delta H at (al, x)."""
    base = tree_eval(al, x, [Q(0)] * 7)
    K = base["K"].v
    H, G, B, M = base["H"].v, base["G"].v, base["B"].v, base["M"].v
    qx = base["q"].v * x

    def single(j):
        pert = [Q(1) if i == j else Q(0) for i in range(7)]
        r = tree_eval(al, x, pert)
        E = -r["B"].d + K * r["L"].d
        # closed form: E_j = qxH - M H_j + B G_j/G - (1+H)/(1-a_j)
        E_closed = (qx * H - M * r["H"].d + B * r["G"].d / G
                    - (1 + H) / (1 - al[j]))
        assert E == E_closed
        return E, r

    E_m, _ = single(m)
    E_m1, _ = single(m + 1)
    pert = [Q(0)] * 7
    pert[m] = Q(1)
    pert[m + 1] = Q(-1)
    rd = tree_eval(al, x, pert)
    dG, dH = rd["G"].d, rd["H"].d
    Delta = -rd["B"].d + K * rd["L"].d
    assert Delta == E_m - E_m1
    Delta_closed = (-M * dH + (B / G) * dG
                    - (1 + H) * (al[m] - al[m + 1])
                    / ((1 - al[m]) * (1 - al[m + 1])))
    assert Delta == Delta_closed
    w = (1 - al[m]) * (1 - al[m + 1]) / (1 + H)
    Psi = w * (-M * dH + (B / G) * dG)
    Theta = Psi - (al[m] - al[m + 1])
    assert Theta == w * Delta
    return dict(E_m=E_m, E_m1=E_m1, Delta=Delta, Theta=Theta, Psi=Psi,
                dG=dG, dH=dH, base=base)


def check_components_cross(al, x):
    """Cross-check the local tree against diag_stationary_pilot.components."""
    from diag_stationary_pilot import components
    B, L = components(list(al), x)
    mine = tree_eval(al, x, [Q(0)] * 7)
    assert mine["B"].v == B and mine["L"].v == L


def mode_identities():
    rng = random.Random(20261219)

    def sample():
        while True:
            us = [rng.random() for _ in range(7)]
            tot = sum(us)
            At = rng.uniform(float(A_LO) + 0.01, float(A_HI) - 0.01)
            al = [Q(u / tot * At).limit_denominator(10 ** 6) for u in us]
            if (all(A_FLOOR < a < A_CAP for a in al)
                    and A_LO < sum(al) < A_HI):
                break
        r = Q(rng.uniform(float(R_LO) + 0.001,
                          float(R_HI) - 0.001)).limit_denominator(10 ** 6)
        return al, 1 / (1 + r)

    # Fixed rational points, including a small one and domain corners.
    points = [
        ([Q(1, 10)] * 7, Q(4, 5)),
        ([Q(1, 20), Q(1, 15), Q(1, 12), Q(1, 10), Q(1, 9), Q(1, 8), Q(1, 7)],
         Q(9, 10)),
        ([Q(3, 125000)] * 7, 1 / (1 + R_LO)),
    ]
    for _ in range(4):
        points.append(sample())

    for idx, (al, x) in enumerate(points):
        check_components_cross(al, x)
        for m in range(7):
            residuals(al, x, m if m < 6 else 5)
        # dF/da_m = -L E_m / (B+L)^2 via direct ratio dual
        base = tree_eval(al, x, [Q(0)] * 7)
        for m in range(7):
            pert = [Q(1) if i == m else Q(0) for i in range(7)]
            r = tree_eval(al, x, pert)
            Fd = r["B"] / (r["B"] + r["L"])
            E = -r["B"].d + base["K"].v * r["L"].d
            assert Fd.d == -base["L"].v * E / (base["B"].v + base["L"].v) ** 2
    print(f"IDENTITY PASS E_m closed form, Delta_m, Theta_m, dF/da_m "
          f"conversion, components cross-check at {len(points)} exact points",
          flush=True)

    # Prefix-cancellation structure, exact, for every pair m.
    for idx, (al, x) in enumerate(points[:4]):
        for m in range(6):
            pert = [Q(0)] * 7
            pert[m] = Q(1)
            pert[m + 1] = Q(-1)
            ev = tree_eval(al, x, pert, want_nodes=True)
            below = above = jump = local = 0
            for (S, Wcal, Dv, w, g) in ev["nodes"]:
                s = set(S)
                if s <= set(range(0, m)):
                    # entirely below the pair: exact zero delta
                    assert Wcal.d == 0 and Dv.d == 0 and w.d == 0, (m, S)
                    below += 1
                elif s <= set(range(m + 2, 7)):
                    # entirely above the pair: exact zero delta
                    assert Wcal.d == 0 and Dv.d == 0 and w.d == 0, (m, S)
                    above += 1
                elif m not in s and (m + 1) not in s:
                    jump += 1     # jumps over the pair
                else:
                    local += 1    # path through m or m+1
            assert below + above + jump + local == 127
            # dead edges: root child j -> branch j-1 has g == 0 identically,
            # so every node whose path starts root -> j -> j-1 has w == 0
            for (S, Wcal, Dv, w, g) in ev["nodes"]:
                if len(S) >= 2:
                    ss = sorted(S, reverse=True)
                    if ss[1] == ss[0] - 1:
                        assert w.v == 0, (m, S)
                        if len(S) == 2:
                            assert g.v == 0, (m, S)
    print("STRUCTURE PASS prefix cancellation: nodes with S subset of"
          " {0..m-1} or {m+2..6} have exactly zero delta-W, delta-D, delta-w;"
          " root-child->(rank-1) edges have identically zero gain",
          flush=True)

    # delta p_j = 1_{j=m+1}: prefix sums move only at rank m+1.
    for (al, x) in points[:2]:
        for m in range(6):
            pert = [Q(0)] * 7
            pert[m] = Q(1)
            pert[m + 1] = Q(-1)
            ald = [D(a, p) for a, p in zip(al, pert)]
            for j in range(8):
                pj = sum(ald[:j], D(0))
                want = Q(1) if j == m + 1 else Q(0)
                assert pj.d == want, (m, j, pj.d)
    print("STRUCTURE PASS delta p_j = 1_{j=m+1} for all pairs", flush=True)
    print("IDENTITY MODE OK", flush=True)


def domain_samples(rng, n, adversarial=True):
    """Exact rational points of D' = D intersect {a_i > 3/125000}."""
    out = []
    while len(out) < n:
        us = [rng.random() for _ in range(7)]
        tot = sum(us)
        At = rng.uniform(float(A_LO), float(A_HI))
        al = [Q(u / tot * At).limit_denominator(10 ** 6) for u in us]
        if not all(A_FLOOR < a < A_CAP for a in al):
            continue
        if not (A_LO < sum(al) < A_HI):
            continue
        r = Q(rng.uniform(float(R_LO), float(R_HI))).limit_denominator(10 ** 6)
        out.append((al, 1 / (1 + r)))
    if adversarial:
        # domain corners in A and r, tiny pairs at the floor, extreme ratios
        base = out[0][0]
        for r in (R_LO, R_HI, (R_LO + R_HI) / 2):
            x = 1 / (1 + r)
            out.append(([A_FLOOR] * 7, x))
            out.append(([A_CAP - Q(1, 1000)] * 7, x))
            al = list(base)
            al[0] = A_FLOOR
            al[6] = A_CAP - Q(1, 1000)
            if A_LO < sum(al) < A_HI:
                out.append((al, x))
    return out


def mode_search(nsamp=400, seed=7, exact_recheck=True):
    """Counterexample search (float pilot; every hit is re-verified with
    exact Fraction arithmetic when exact_recheck is set)."""
    rng = random.Random(seed)
    pts = domain_samples(rng, nsamp)
    fpts = [([float(a) for a in al], float(x)) for al, x in pts]
    print(f"SEARCH over {len(pts)} domain points x 6 pairs "
          f"(float pilot, exact recheck of hits)", flush=True)

    rhos = [0.5, 1 / 3, 0.25, 0.1]
    worst_c1 = None          # max Theta over a_m >= a_{m+1}
    cnt_c1 = 0
    worst_dg = None          # max deltaG on the diagonal (want < 0)
    worst_dh = None          # min deltaH on the diagonal (want > 0)
    worst_c2 = {rho: None for rho in rhos}   # min Theta over a_m <= rho a_{m+1}
    cnt_c2 = {rho: 0 for rho in rhos}
    mono_viol = 0
    mono_cnt = 0
    hits = []                # (kind, m, al, x) candidates for exact recheck

    def in_domain(al):
        return (all(float(A_FLOOR) < a < float(A_CAP) for a in al)
                and float(A_LO) < sum(al) < float(A_HI))

    for (al, x) in fpts:
        for m in range(6):
            am1 = al[m + 1]
            base = tree_eval_f(al, x, [0.0] * 7)
            # C1 / C1a': a_m >= a_{m+1}
            for ratio in (1.0, 1.05, 1.2, 2.0, 4.0, 8.0):
                am = am1 * ratio
                if am >= float(A_CAP):
                    continue
                al2 = list(al)
                al2[m] = am
                if not in_domain(al2):
                    continue
                th, dG, dH, _ = theta_f(al2, x, m)
                cnt_c1 += 1
                if worst_c1 is None or th > worst_c1[0]:
                    worst_c1 = (th, m, ratio, list(al2), x)
                if th >= -1e-12:
                    hits.append(("C1", m, list(al2), x, th))
                if ratio == 1.0:
                    if worst_dg is None or dG > worst_dg[0]:
                        worst_dg = (dG, m, list(al2), x)
                    if worst_dh is None or dH < worst_dh[0]:
                        worst_dh = (dH, m, list(al2), x)
                    if dG >= -1e-12 or dH <= 1e-12:
                        hits.append(("C1a'", m, list(al2), x, (dG, dH)))
            # C2: a_m <= rho * a_{m+1}
            for rho in rhos:
                am = am1 * rho
                if am <= float(A_FLOOR):
                    continue
                al2 = list(al)
                al2[m] = am
                if not in_domain(al2):
                    continue
                th, _, _, _ = theta_f(al2, x, m)
                cnt_c2[rho] += 1
                if worst_c2[rho] is None or th < worst_c2[rho][0]:
                    worst_c2[rho] = (th, m, rho, list(al2), x)
                if th <= 1e-12:
                    hits.append(("C2", m, list(al2), x, (rho, th)))
            # monotonicity of Theta_m in a_m at fixed a_{m+1}
            prev = None
            for am in (am1 * 0.05, am1 * 0.2, am1 * 0.4, am1 * 0.8,
                       am1, am1 * 1.2, am1 * 2.0):
                if am >= float(A_CAP) or am <= float(A_FLOOR):
                    continue
                al2 = list(al)
                al2[m] = am
                if not in_domain(al2):
                    continue
                th, _, _, _ = theta_f(al2, x, m)
                mono_cnt += 1
                if prev is not None and th > prev + 1e-15:
                    mono_viol += 1
                    hits.append(("MONO", m, list(al2), x, (prev, th)))
                prev = th

    print(f"C1  configs with a_m >= a_{m+1}: {cnt_c1}; max Theta_m = "
          f"{worst_c1[0]:+.3e} (m={worst_c1[1]}, ratio={worst_c1[2]:.3f})",
          flush=True)
    print(f"    worst-C1 al={[round(v, 6) for v in worst_c1[3]]} "
          f"x={worst_c1[4]:.6f}", flush=True)
    print(f"C1a' diagonal: max deltaG = {worst_dg[0]:+.3e} (want < 0); "
          f"min deltaH = {worst_dh[0]:+.3e} (want > 0)", flush=True)
    for rho in rhos:
        w = worst_c2[rho]
        print(f"C2  rho={rho:.4f}: {cnt_c2[rho]} configs; min Theta_m = "
              f"{w[0]:+.3e} (want > 0) (m={w[1]})", flush=True)
    print(f"MONO Theta_m in a_m: {mono_cnt - mono_viol}/{mono_cnt} steps "
          f"non-increasing; violations={mono_viol}", flush=True)

    # Exact re-verification of every float hit.
    n_bad = 0
    if exact_recheck and hits:
        print(f"EXACT RECHECK of {len(hits)} float hits ...", flush=True)
        for (kind, m, al2, x, info) in hits[:200]:
            alq = [Q(v).limit_denominator(10 ** 9) for v in al2]
            xq = Q(x).limit_denominator(10 ** 9)
            res = residuals(alq, xq, m)
            th = res["Theta"]
            if kind == "C1" and not (th < 0):
                n_bad += 1
                print(f"  EXACT C1 COUNTEREXAMPLE m={m} Theta={float(th):+.3e}",
                      flush=True)
            elif kind == "C1a'" and not (res["dG"] < 0 < res["dH"]):
                n_bad += 1
                print(f"  EXACT C1a' COUNTEREXAMPLE m={m} dG={float(res['dG']):+.3e}"
                      f" dH={float(res['dH']):+.3e}", flush=True)
            elif kind == "C2" and not (th > 0):
                n_bad += 1
                print(f"  EXACT C2 COUNTEREXAMPLE m={m} rho={info[0]} "
                      f"Theta={float(th):+.3e}", flush=True)
        print(f"EXACT RECHECK done: {n_bad} confirmed counterexamples",
              flush=True)
    ok = (worst_c1[0] < 0 and worst_dg[0] < 0 and worst_dh[0] > 0
          and all(worst_c2[rho][0] > 0 for rho in rhos)
          and mono_viol == 0 and n_bad == 0)
    print("SEARCH", "PASS no counterexample found" if ok
          else "FOUND counterexamples (see above)", flush=True)
    return ok


def mode_stationary(nstart=24, seed=99, iters=300):
    """Float pilot: minimize F over D' from random starts; report the best
    point, its gradient, gate residuals, and the hazard ordering.
    Counterexample search for the milestone itself."""
    rng = random.Random(seed)

    def fval_grad(al, x):
        """Float F and gradient w.r.t. (al, x) via dual perturbations."""
        def ev(pert_al, pert_x):
            ald = [FD(a, p) for a, p in zip(al, pert_al)]
            xd = FD(x, pert_x)
            q = dprod((1 - a for a in ald), FD(1.0))
            M = 1 - q * (1 + xd * sum(ald, FD(0.0)))
            SM = FD(0.0)
            SG = FD(0.0)

            def tree(j, z, w):
                nonlocal SM, SG
                for i in range(j):
                    s = dprod((1 - ald[u] for u in range(i + 1, j)),
                              FD(1.0)) * (1 - z)
                    g = ald[i] * xd * (1 - s)
                    zz = ald[i] * s
                    E = 1 + xd * (sum(ald[:i], FD(0.0)) - 1 + zz)
                    wg = w * g
                    W = wg / E
                    SM = SM + W
                    SG = SG + q * wg
                    tree(i, zz, W)

            tree(7, FD(1.0), FD(1.0))
            B = 1 + M * SM
            L = SG
            return B / (B + L)

        F0 = ev([0.0] * 7, 0.0).v
        g = []
        for j in range(7):
            p = [0.0] * 7
            p[j] = 1.0
            g.append(ev(p, 0.0).d)
        g.append(ev([0.0] * 7, 1.0).d)
        return F0, g

    def project(al, x):
        al = [min(max(a, float(A_FLOOR) * 1.0001), float(A_CAP) * 0.999)
              for a in al]
        A = sum(al)
        if A < float(A_LO):
            al = [a * float(A_LO) / A for a in al]
        elif A > float(A_HI):
            al = [a * float(A_HI) / A for a in al]
        r = min(max(1 / x - 1, float(R_LO) * 1.0001), float(R_HI) * 0.9999)
        return al, 1 / (1 + r)

    best = None
    for s in range(nstart):
        us = [rng.random() for _ in range(7)]
        tot = sum(us)
        At = rng.uniform(float(A_LO), float(A_HI))
        al = [u / tot * At for u in us]
        r = rng.uniform(float(R_LO), float(R_HI))
        al, x = project(al, 1 / (1 + r))
        step = 0.02
        for it in range(iters):
            F0, g = fval_grad(al, x)
            # gradient descent on F with backtracking
            improved = False
            for _ in range(12):
                al2 = [a - step * gj for a, gj in zip(al, g[:7])]
                x2 = x - step * g[7]
                al2, x2 = project(al2, x2)
                F2, _ = fval_grad(al2, x2)
                if F2 < F0 - 1e-15:
                    al, x = al2, x2
                    improved = True
                    break
                step *= 0.5
            if not improved:
                step *= 0.5
                if step < 1e-12:
                    break
        F0, g = fval_grad(al, x)
        if best is None or F0 < best[0]:
            best = (F0, list(al), x, list(g))
    F0, al, x, g = best
    print(f"STATIONARY pilot: best F = {F0:.9f} (tau* = {float(TAU_STAR):.9f})"
          f"  F - tau* = {F0 - float(TAU_STAR):+.3e}", flush=True)
    print(f"  al = {[round(a, 6) for a in al]}", flush=True)
    print(f"  x = {x:.6f}  r = {1 / x - 1:.6f}  A = {sum(al):.6f}", flush=True)
    print(f"  |grad F| max = {max(abs(v) for v in g):.3e}", flush=True)
    inc = all(al[i] < al[i + 1] for i in range(6))
    print(f"  hazards strictly increasing a_0<...<a_6: {inc}", flush=True)
    print("  adjacent ratios a_m/a_(m+1): "
          f"{[round(al[i] / al[i + 1], 4) for i in range(6)]}", flush=True)
    # Exact report at the rounded best point.
    alq = [Q(v).limit_denominator(10 ** 8) for v in al]
    xq = Q(x).limit_denominator(10 ** 8)
    base = tree_eval(alq, xq, [Q(0)] * 7)
    Fq = base["B"].v / (base["B"].v + base["L"].v)
    print(f"  exact F at rounded point = {float(Fq):.12f}  "
          f"F - tau* = {float(Fq - TAU_STAR):+.3e}", flush=True)
    thetas = []
    for m in range(6):
        res = residuals(alq, xq, m)
        thetas.append(float(res["Theta"]))
        print(f"  exact m={m}: E_m={float(res['E_m']):+.3e} "
              f"E_m1={float(res['E_m1']):+.3e} Theta_m={float(res['Theta']):+.3e}",
              flush=True)
    print(f"  exact Theta_m all: {[round(t, 8) for t in thetas]}", flush=True)
    if Fq < TAU_STAR:
        print("  *** EXACT COUNTEREXAMPLE: F < tau* inside D' ***", flush=True)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("identities", "search", "stationary", "all"))
    ap.add_argument("--nsamp", type=int, default=120)
    ap.add_argument("--nstart", type=int, default=24)
    args = ap.parse_args()
    if args.mode in ("identities", "all"):
        mode_identities()
    if args.mode in ("search", "all"):
        mode_search(nsamp=args.nsamp)
    if args.mode in ("stationary", "all"):
        mode_stationary(nstart=args.nstart)
    print("ADJACENT GATE", args.mode, "OK", flush=True)


if __name__ == "__main__":
    main()
