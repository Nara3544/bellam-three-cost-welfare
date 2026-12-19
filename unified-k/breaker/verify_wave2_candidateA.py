#!/usr/bin/env python3
"""Pure-stdlib exact rational evaluation of Prover's Candidate A (PROJECTION_AND_VARIATION.md §§2-3).

Evaluates at the staircase sellers for k = 3 (repo explicit & near-opt), 4, 5, 6, 7 (repo exact),
and 8 (witnesses_k8_9_10.json):
  - J_j^(k), E(c_j)^2 J_j^(k), E(U_j)^2 J_j^(k)
  - exact identity hat_J(c_j+; beta_j) == lam * J_j^(k) (eq. (11))
  - exact primal Motion 3 LHS K_P(c_j) vs RHS (eq. (15) t -> 0 limit),
    explicitly handling the kink of P at t_j(1) = U_j = c_{j-1} (both P'(c_{j-1}+) for the
    strict-drop limit B_{j-1} > B_j, t -> 0, and P'(c_{j-1}-) for exact B_{j-1} = B_j, t -> 0)!
  - Exact Fraction dual-number verification of eq. (10) & eq. (15) sign and of J_j^(k).

Uses ONLY Python stdlib (fractions.Fraction, zero floats in assertions, run without -O).
"""

from __future__ import annotations

import json
import sys
from bisect import bisect_right
from fractions import Fraction as Q
from pathlib import Path
from typing import Dict, List, Tuple

if not __debug__:
    raise RuntimeError("Run with assertions enabled (never -O)")

sys.set_int_max_str_digits(100000)
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import canonical_k as ck  # noqa: E402


class Dual:
    """Exact rational dual number a + b * eps with eps^2 = 0."""

    __slots__ = ("v", "dv")

    def __init__(self, v: Q, dv: Q = Q(0)):
        self.v = v if isinstance(v, Q) else Q(v)
        self.dv = dv if isinstance(dv, Q) else Q(dv)

    def __add__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v + o.v, self.dv + o.dv)

    def __radd__(self, o):
        return self + o

    def __sub__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v - o.v, self.dv - o.dv)

    def __rsub__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return o - self

    def __mul__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v * o.v, self.v * o.dv + self.dv * o.v)

    def __rmul__(self, o):
        return self * o

    def __truediv__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.v / o.v, (self.dv * o.v - self.v * o.dv) / (o.v * o.v))

    def __rtruediv__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return o / self


def load_staircase_sellers() -> List[Tuple[str, ck.ExactSeller, Q]]:
    """Load exact rational staircase sellers for k = 3..8."""
    sellers: List[Tuple[str, ck.ExactSeller, Q]] = []

    # k=3 repo explicit (verify.py)
    s3_exp = ck.ExactSeller.from_aY([Q(1, 6), Q(1, 4)], [Q(7, 8), Q(7, 8)])
    _, _, _, K3_exp, _ = s3_exp.staircase_stats()
    assert K3_exp == Q(38653, 6825)
    sellers.append(("k3_repo_explicit", s3_exp, K3_exp))

    # k=3 near-optimal (10-digit rationalized from witnesses_k8_9_10.json)
    s3_opt = ck.ExactSeller.from_aY(
        [Q(1769335777, 10**10), Q(2261161563, 10**10)],
        [Q(8741520190, 10**10), Q(8741520190, 10**10)],
    )
    _, _, _, K3_opt, _ = s3_opt.staircase_stats()
    sellers.append(("k3_near_opt", s3_opt, K3_opt))

    # k=4 repo exact (four-cost/ENCLOSURE.md)
    w4 = Q("0.240952652412578071413007978105")
    c4 = Q("0.475380659429974285587364033515")
    d4 = Q("0.741216577511514947691932779804")
    H4 = Q("2.222804932924641708482494289616")
    s4 = ck.ExactSeller.from_cf(
        [Q(0), c4 / H4, d4 / H4, Q(1) / H4],
        [
            (H4 - 1) / (H4 - w4),
            (H4 - 1) / (H4 - c4) - (H4 - 1) / (H4 - w4),
            (H4 - 1) / (H4 - d4) - (H4 - 1) / (H4 - c4),
            1 - (H4 - 1) / (H4 - d4),
        ],
    )
    _, _, _, K4, _ = s4.staircase_stats()
    sellers.append(("k4_repo_exact", s4, K4))

    # k=5 repo exact (five-cost/verify.py)
    a5 = [Q(n, 10**12) for n in (87341320220, 112671202115, 129072804143, 141769916827)]
    x5 = Q(901996502713, 10**12)
    s5 = ck.ExactSeller.from_aY(a5, [x5] * 4)
    _, _, _, K5, _ = s5.staircase_stats()
    sellers.append(("k5_repo_exact", s5, K5))

    # k=6 repo exact (six-cost/verify_upper.py)
    a6 = [Q(n, 10**12) for n in (68649787158, 88102834782, 101393447721, 110949417010, 119018257556)]
    x6 = Q(908703919160, 10**12)
    s6 = ck.ExactSeller.from_aY(a6, [x6] * 5)
    _, _, _, K6, _ = s6.staircase_stats()
    sellers.append(("k6_repo_exact", s6, K6))

    # k=7 repo exact (seven-cost/upper.py)
    a7 = [Q(n, 10**8) for n in (5630307, 7157420, 8265670, 9060784, 9686575, 10241737)]
    x7 = Q(91332648, 10**8)
    s7 = ck.ExactSeller.from_aY(a7, [x7] * 6)
    _, _, _, K7, _ = s7.staircase_stats()
    sellers.append(("k7_repo_exact", s7, K7))

    # k=8 (witnesses_k8_9_10.json)
    w_data = json.loads((HERE / "witnesses_k8_9_10.json").read_text())
    rec8 = w_data["exact_verified_witnesses"]["8"]
    a8 = [Q(st) for st in rec8["a_str"]]
    x8 = Q(rec8["x_str"])
    s8 = ck.ExactSeller.from_aY(a8, [x8] * 7)
    _, _, _, K8, _ = s8.staircase_stats()
    sellers.append(("k8_wave1_exact", s8, K8))

    return sellers


def eval_raw_and_derivs_exact(
    s: ck.ExactSeller, K: Q, v: Q, side: str = "right"
) -> Tuple[Q, Q, bool]:
    """Exact rational n_raw(v) and one-sided derivative n_raw'(v+/-) on an ordered seller.

    Checks whether v hits ell = M/(f0*K), any cost c_r, or any recursive preimage of ell or c_r.
    Returns (n_val, np_val, is_smooth_at_v).
    For side='right', costs strictly below v are {c_i <= v} (row j with c_{j-1} <= v < c_j).
    For side='left', costs strictly below v are {c_i < v} (row j with c_{j-1} < v <= c_j).
    """
    assert v >= 0
    ell = s.M / (s.f[0] * K)
    if v == 0:
        return Q(0), Q(0), True
    if v < ell:
        return Q(0), Q(0), True
    if v == ell:
        # At ell, left derivative is 0 and right derivative is K / ell
        np_val = Q(0) if side == "left" else s.M / (s.f[0] * ell * ell)
        return Q(0), np_val, False

    if side == "right":
        j = bisect_right(s.c, v)  # c[j-1] <= v < c[j]
        hit_cost = (j > 1 and s.c[j - 1] == v)
    else:
        j = bisect_right(s.c, v)
        hit_cost = False
        while j > 0 and s.c[j - 1] >= v:
            if s.c[j - 1] == v:
                hit_cost = True
            j -= 1
    if j <= 1:
        # In (ell, c_1) or at c_1-
        nv = K - s.M / (s.f[0] * v)
        npv = s.M / (s.f[0] * v * v)
        return nv, npv, not hit_cost

    # Costs active are 0..j-1.
    # For child l in 1..j-1: t_l(v) = c_l - rho_l * (v - c_l).
    # As v increases, t_l(v) DECREASES! So v+ maps to t_l(v)- and v- maps to t_l(v)+!
    child_side = "left" if side == "right" else "right"
    Ev = v * s.F[j - 1] - s._fc_pref[j]
    assert Ev > 0
    sh = Q(0)
    sh_d = Q(0)
    smooth = not hit_cost
    for l in range(1, j):
        rho = s.a[l - 1] / (1 - s.a[l - 1])
        if v == s.c[l]:
            # Only happens in side='right' for l = j - 1!
            # t_l(c_l) = c_l, and v - c_l = 0, so derivative of (v-c_l)*n(t_l(v)) at c_l+ is n(c_l)!
            # Since n is continuous, evaluate n(c_l) with side='left' (costs 0..l-1 only).
            nc, _, _ = eval_raw_and_derivs_exact(s, K, s.c[l], side="left")
            sh_d += s.f[l] * nc
            smooth = False
            continue
        tl = s.c[l] - rho * (v - s.c[l])
        assert tl >= 0 or (l == 1 and tl < ell)
        if tl <= 0:
            nc, npc, c_sm = Q(0), Q(0), True
        else:
            nc, npc, c_sm = eval_raw_and_derivs_exact(s, K, tl, side=child_side)
        if not c_sm:
            smooth = False
        sh += s.f[l] * (v - s.c[l]) * nc
        sh_d += s.f[l] * nc - s.f[l] * (v - s.c[l]) * rho * npc
    nv = K + (sh - s.M) / Ev
    npv = ((K - nv) * s.F[j - 1] + sh_d) / Ev
    return nv, npv, smooth


def build_diag_tree_with_raw(
    s: ck.ExactSeller, K: Q
) -> Tuple[Dict[Tuple[int, ...], Dict], List[Q]]:
    """Build exact diagonal tree T_k with exact raw n_w, n_w'(right/left), and smoothness flag."""
    m = s.m
    nodes: Dict[Tuple[int, ...], Dict] = {
        (): {"v": Q(1), "w": Q(1), "last": m + 1, "n": None, "np_r": None, "np_l": None, "smooth": True}
    }
    ell = s.M / (s.f[0] * K)
    st_s = 1 - s.Y[0]
    assert st_s > ell, f"s={st_s} must exceed ell={ell}"

    def build(word: Tuple[int, ...], v_u: Q, w_u: Q, max_rank: int, is_root: bool) -> None:
        for l in range(1, max_rank + 1):
            al = s.a[l - 1]
            rhol = al / (1 - al)
            tl = s.c[l] - rhol * (v_u - s.c[l])
            assert tl > ell, f"node {word + (l,)} has v={tl} <= ell={ell}"
            assert tl < s.c[l]
            if l == 1:
                assert st_s <= tl
            else:
                assert s.c[l - 1] <= tl
            if not is_root:
                assert tl > (st_s if l == 1 else s.c[l - 1])
            El = s.E(tl)
            assert El > 0
            wl = w_u * s.f[l] * (v_u - s.c[l]) / El
            nv_r, np_r, sm_r = eval_raw_and_derivs_exact(s, K, tl, side="right")
            nv_l, np_l, sm_l = eval_raw_and_derivs_exact(s, K, tl, side="left")
            assert nv_r == nv_l
            nodes[word + (l,)] = {
                "v": tl,
                "w": wl,
                "last": l,
                "n": nv_r,
                "np_r": np_r,
                "np_l": np_l,
                "smooth": (sm_r and sm_l and np_r == np_l),
            }
            cmax = l - 2 if is_root else l - 1
            if cmax >= 1:
                build(word + (l,), tl, wl, cmax, False)

    build((), Q(1), Q(1), m, True)
    assert len(nodes) == 1 + 2 ** (s.k - 2)
    vals = [nd["v"] for nd in nodes.values()]
    assert len(set(vals)) == len(vals)
    # Check max nonroot v < c_m
    assert max(nd["v"] for word, nd in nodes.items() if word != ()) < s.c[-1]
    c_vals_n = [Q(0)]
    for j in range(1, s.k):
        nr, _, _ = eval_raw_and_derivs_exact(s, K, s.c[j], side="right")
        nl, _, _ = eval_raw_and_derivs_exact(s, K, s.c[j], side="left")
        assert nr == nl
        c_vals_n.append(nr)
    return nodes, c_vals_n


def verify_raw_eq_canon_exact(
    s: ck.ExactSeller, K: Q, nodes: Dict[Tuple[int, ...], Dict], c_vals_n: List[Q]
) -> bool:
    """Verify exact equality n_raw == n_K at all c_j and all tree nodes via ExactCanonicalEnv."""
    env = ck.ExactCanonicalEnv(s, K)
    # Check exact zero-width agreement at all c_j and all v_w!
    all_exact = True
    for j in range(1, s.k):
        lo, hi = env.n_interval(s.c[j], tol=Q(0), max_splits=40)
        assert lo <= c_vals_n[j] <= hi or lo > c_vals_n[j], (
            f"canonical n_K({s.c[j]}) = [{lo}, {hi}] vs n_raw = {c_vals_n[j]}"
        )
        if not (lo == hi == c_vals_n[j]):
            all_exact = False
    for word, nd in nodes.items():
        if word == ():
            continue
        lo, hi = env.n_interval(nd["v"], tol=Q(0), max_splits=40)
        assert lo <= nd["n"] <= hi, f"canonical != raw at {word}: [{lo},{hi}] vs {nd['n']}"
        if lo != hi:
            all_exact = False
    return all_exact


def analyze_candidateA(label: str, s: ck.ExactSeller, K: Q) -> Dict:
    m = s.m
    lam = Q(1) / (1 + K)
    tau = K / (1 + K)
    assert tau == 1 - lam
    nodes, c_vals_n = build_diag_tree_with_raw(s, K)
    all_canon_exact = verify_raw_eq_canon_exact(s, K, nodes, c_vals_n)
    assert all_canon_exact, f"{label}: raw != canon or non-zero width on staircase!"

    # Verify S_raw == 1 identically
    S_raw = sum(s.f[i] * (1 - s.c[i]) * nodes[(i,)]["n"] for i in range(1, m + 1))
    assert S_raw == 1, f"{label}: expected S_raw == 1, got {S_raw}"

    # Verify non-root node smoothness pattern
    unsmooth_depth1 = []
    unsmooth_deeper = []
    for word, nd in nodes.items():
        if word == ():
            continue
        if not nd["smooth"]:
            if len(word) == 1:
                unsmooth_depth1.append(word)
            else:
                unsmooth_deeper.append(word)

    # Buyer measure M_1 = delta_1 + Q_1 as list of (v, weight)
    M1 = [(nd["v"], nd["w"]) for nd in nodes.values()]
    Q1 = [(nd["v"], nd["w"]) for word, nd in nodes.items() if word != ()]
    b = sum(ww for _, ww in Q1)

    # Exact P(v) = lam * n_raw(v) at all c_i and v_w
    P_c = [lam * x for x in c_vals_n]
    P_map = {nd["v"]: lam * nd["n"] for word, nd in nodes.items() if word != ()}
    assert all(0 < pv < 1 for pv in P_map.values())
    assert 0 < P_c[-1] < 1

    # Exact w(x) = int (v - x)^+ dM1(v) and D_P(x) = lam*b + int_{v > x} (tau - P(v)) dQ1(v)
    def w_fn(x: Q) -> Q:
        return sum(ww * (vv - x) for vv, ww in M1 if vv > x)

    def D_P_fn(x: Q, closed_left: bool = False) -> Q:
        if closed_left:
            return lam * b + sum(ww * (tau - P_map[vv]) for vv, ww in Q1 if vv >= x)
        return lam * b + sum(ww * (tau - P_map[vv]) for vv, ww in Q1 if vv > x)

    # Exact K_P(c_j) = int_0^{c_j} F_old(s) J_P(s) ds
    # Using exact antiderivative on each (c_i, c_{i+1}) (zero quadrature!):
    #   int_{c_i}^{c_{i+1}} J_P(s) ds = int_{c_i}^{c_{i+1}} D_P(s) ds - [w(c_{i+1}) P(c_{i+1}) - w(c_i) P(c_i)].
    # Summing weighted by F_i for i=0..j-1:
    #   K_P(c_j) = sum_{i=0}^{j-1} F_i * int_{c_i}^{c_{i+1}} D_P(s) ds
    #              - F_{j-1} * w(c_j) * P(c_j) + sum_{i=1}^{j-1} f_i * w(c_i) * P(c_i).
    # Verify this matches explicit step-by-step subinterval summation too!
    def int_DP(a_pt: Q, b_pt: Q) -> Q:
        assert a_pt <= b_pt
        tot = lam * b * (b_pt - a_pt)
        for vv, ww in Q1:
            if vv > a_pt:
                hi_pt = vv if vv < b_pt else b_pt
                tot += ww * (tau - P_map[vv]) * (hi_pt - a_pt)
        return tot

    # Exact T_P(c_i, v, beta_i) where beta_i = f_i / F_{i-1} = rho_i
    beta = [Q(0)] + [s.f[i] / s.F[i - 1] for i in range(1, m + 1)]
    for i in range(1, m + 1):
        assert beta[i] == s.a[i - 1] / (1 - s.a[i - 1])

    def t_val(i: int, v: Q) -> Q:
        return s.c[i] - (v - s.c[i]) * beta[i]

    def P_at(x: Q) -> Q:
        if x <= 0:
            return Q(0)
        if x in P_map:
            return P_map[x]
        nv, _, _ = eval_raw_and_derivs_exact(s, K, x, side="right")
        return lam * nv

    def int_TP(i: int) -> Q:
        tot = Q(0)
        ci = s.c[i]
        Pci = P_c[i]
        for vv, ww in M1:
            if vv > ci:
                ti = t_val(i, vv)
                Pti = Q(0) if ti <= 0 else P_at(ti)
                tot += ww * (vv - ci) * (Pci - Pti)
        return tot

    # Exact J_j^(k) from Theorem 2 eq. (5) on diagonal (note w_{(i,i-1)} = 0 so only T_k contributes!)
    sum_w_Q1 = b
    J_list: List[Q] = []
    Ec2J_list: List[Q] = []
    EU2J_list: List[Q] = []
    hatJ_plus_r_list: List[Q] = []
    hatJ_minus_r_list: List[Q] = []
    hatJ_minus_l_list: List[Q] = []
    atom_at_c_list: List[Q] = []
    motion3_rows: List[Dict] = []

    for j in range(1, m + 1):
        aj = s.a[j - 1]
        cj = s.c[j]
        # On the diagonal staircase, node (j+1) sits EXACTLY at c_j for 1 <= j <= m-1 (and no atom at c_m)!
        atoms_at_cj = [ww for vv, ww in Q1 if vv == cj]
        if j < m:
            assert len(atoms_at_cj) == 1 and atoms_at_cj[0] == nodes[(j + 1,)]["w"]
            atom_w = atoms_at_cj[0]
        else:
            assert len(atoms_at_cj) == 0
            atom_w = Q(0)
        atom_at_c_list.append(atom_w)

        # Theorem 2 eq. (5)
        t1 = nodes[(j,)]["n"]
        t2 = sum_w_Q1
        t3 = ((1 - cj) / (1 - aj)) * nodes[(j,)]["np_r"]
        for word, nd in nodes.items():
            if word != () and nd["last"] > j:
                if word == (j + 1,):
                    # Boundary tie node (j+1, j): v_w == c_j, so child value is c_j and (v_w - c_j) == 0!
                    assert nd["v"] == cj
                    t1 += nd["w"] * c_vals_n[j]
                    t2 += nd["w"] * (K - nd["n"])
                else:
                    child_nd = nodes[word + (j,)]
                    t1 += nd["w"] * child_nd["n"]
                    t2 += nd["w"] * (K - nd["n"])
                    t3 += nd["w"] * ((nd["v"] - cj) / (1 - aj)) * child_nd["np_r"]
        Jj = t1 + t2 - t3
        J_list.append(Jj)
        Ecj = s.E(cj)
        EUj = s.E(nodes[(j,)]["v"])
        Ec2J_list.append(Ecj * Ecj * Jj)
        EU2J_list.append(EUj * EUj * Jj)

        # Theorem 3 eq. (11): hat_J(c_j; beta_j) = D_P(c_j) + int [P(t_j(v)) - (1+beta_j)(v-c_j) P'(t_j(v))] dM1(v)
        # Note the atom w_{(j+1)} * delta_{c_j} at v = c_j (for j < m):
        #   - In hat_J(c_j-; beta_j) (v >= c_j, relevant to Motion 2 & dS/dY_j), atom IS included, contributing
        #     w_{(j+1)} * [(tau - P(c_j)) + P(c_j)] = w_{(j+1)} * tau = lam * K * w_{(j+1)}.
        #     So hat_J(c_j-; beta_j) (with P'(c_{j-1}+)) == lam * J_j^(k) identically!
        #   - In hat_J(c_j+; beta_j) (v > c_j, relevant to Motion 1), atom is EXCLUDED, so
        #     hat_J(c_j+; beta_j) == lam * J_j^(k) - w_{(j+1)} * tau!
        int_r = Q(0)
        int_l = Q(0)
        for word, nd in nodes.items():
            vv, ww = nd["v"], nd["w"]
            if vv > cj:
                tjv = t_val(j, vv)
                assert tjv == nodes[word + (j,)]["v"]
                Pt = P_map[tjv]
                if word == ():
                    # v = 1, t_j(1) = c_{j-1} (kink when j >= 2!)
                    dPt_r = lam * nodes[(j,)]["np_r"]
                    dPt_l = lam * nodes[(j,)]["np_l"]
                else:
                    assert nodes[word + (j,)]["smooth"], f"Unexpected kink at deeper node {word + (j,)}"
                    dPt_r = lam * nodes[word + (j,)]["np_r"]
                    dPt_l = lam * nodes[word + (j,)]["np_l"]
                int_r += ww * (Pt - (1 + beta[j]) * (vv - cj) * dPt_r)
                int_l += ww * (Pt - (1 + beta[j]) * (vv - cj) * dPt_l)
        hatJ_plus_r = D_P_fn(cj, closed_left=False) + int_r
        hatJ_minus_r = D_P_fn(cj, closed_left=True) + int_r + atom_w * P_c[j]
        hatJ_minus_l = D_P_fn(cj, closed_left=True) + int_l + atom_w * P_c[j]
        assert hatJ_minus_r == lam * Jj, f"{label} j={j}: hatJ_minus_r={hatJ_minus_r} != lam*J={lam*Jj}"
        assert hatJ_plus_r == lam * Jj - atom_w * tau, (
            f"{label} j={j}: hatJ_plus_r={hatJ_plus_r} != lam*J - w*tau={lam*Jj - atom_w*tau}"
        )
        hatJ_plus_r_list.append(hatJ_plus_r)
        hatJ_minus_r_list.append(hatJ_minus_r)
        hatJ_minus_l_list.append(hatJ_minus_l)

        # Motion 3 eq. (15) for j = 2..m
        if j >= 2:
            # Exact K_P(c_j)
            KP_cj = (
                sum(s.F[i] * int_DP(s.c[i], s.c[i + 1]) for i in range(j))
                - s.F[j - 1] * w_fn(cj) * P_c[j]
                + sum(s.f[i] * w_fn(s.c[i]) * P_c[i] for i in range(1, j))
            )
            # Independent cross-check via explicit subinterval telescoping over all atoms in [0, c_j]
            KP_check = Q(0)
            for i in range(j):
                atoms_in = sorted([vv for vv, _ in Q1 if s.c[i] < vv < s.c[i + 1]])
                pts = [s.c[i]] + atoms_in + [s.c[i + 1]]
                seg_val = Q(0)
                for p0, p1 in zip(pts[:-1], pts[1:]):
                    Dp_const = D_P_fn(p0)  # right-continuous at p0, constant on (p0, p1)
                    seg_val += Dp_const * (p1 - p0) - (w_fn(p1) * P_at(p1) - w_fn(p0) * P_at(p0))
                KP_check += s.F[i] * seg_val
            assert KP_cj == KP_check, f"{label} j={j}: KP mismatch!"

            term1 = sum(s.f[i] * int_TP(i) for i in range(1, j))
            term2 = -s.F[j - 1] * int_TP(j)
            t3_int_r = Q(0)
            t3_int_l = Q(0)
            for word, nd in nodes.items():
                vv, ww = nd["v"], nd["w"]
                if vv > cj:
                    cnd = nodes[word + (j,)]
                    t3_int_r += ww * (vv - cj) * (vv - cj) * (lam * cnd["np_r"])
                    t3_int_l += ww * (vv - cj) * (vv - cj) * (lam * cnd["np_l"])
            term3_r = -s.f[j] * (1 + beta[j]) * t3_int_r
            term3_l = -s.f[j] * (1 + beta[j]) * t3_int_l
            rhs_r = term1 + term2 + term3_r
            rhs_l = term1 + term2 + term3_l
            jump_dP = lam * (nodes[(j,)]["np_r"] - nodes[(j,)]["np_l"])
            expected_jump = lam * s.f[j - 1] * K / s.E(s.c[j - 1])
            assert jump_dP == expected_jump, f"jump mismatch: {jump_dP} vs {expected_jump}"
            assert rhs_l - rhs_r == s.f[j] * (1 + beta[j]) * (1 - cj) ** 2 * expected_jump

            motion3_rows.append({
                "j": j,
                "KP_cj": float(KP_cj),
                "KP_cj_str": str(KP_cj) if s.k <= 4 else None,
                "term1": float(term1),
                "term2": float(term2),
                "term3_right": float(term3_r),
                "term3_left": float(term3_l),
                "RHS_right": float(rhs_r),
                "RHS_left": float(rhs_l),
                "LHS_minus_RHS_right": float(KP_cj - rhs_r),
                "LHS_minus_RHS_left": float(KP_cj - rhs_l),
                "LHS_lt_RHS_right": (KP_cj < rhs_r),
                "LHS_lt_RHS_left": (KP_cj < rhs_l),
                "RHS_right_over_absLHS": float(rhs_r / abs(KP_cj)) if KP_cj != 0 else None,
                "RHS_left_over_absLHS": float(rhs_l / abs(KP_cj)) if KP_cj != 0 else None,
                "kink_jump_dP": float(expected_jump),
                "RHS_kink_gap": float(rhs_l - rhs_r),
            })

    # Verify J_j^(k) with exact Fraction dual numbers for k <= 5
    dual_J_ok = False
    if s.k <= 5:
        for j_diff in range(m):
            Yd = [Dual(s.Y[i], Q(1) if i == j_diff else Q(0)) for i in range(m)]
            cd = [Dual(0)] + [1 - s.P[i] * Yd[i - 1] for i in range(1, m + 1)]
            Md = sum(s.f[i] * cd[i] for i in range(s.k))

            def rec_d(vd: Dual, max_rank: int) -> Dual:
                Ev = sum(s.f[l] * (vd - cd[l]) for l in range(max_rank + 1))
                sh = Dual(0)
                for l in range(1, max_rank + 1):
                    rho = s.a[l - 1] / (1 - s.a[l - 1])
                    tl = cd[l] - rho * (vd - cd[l])
                    sh = sh + s.f[l] * (vd - cd[l]) * rec_d(tl, l - 1)
                return K + (sh - Md) / Ev

            Sd = Dual(0)
            for i in range(1, m + 1):
                Ui = 1 - s.P[i - 1] * Yd[i - 1]
                Sd = Sd + s.f[i] * (1 - cd[i]) * rec_d(Ui, i - 1)
            assert Sd.dv == s.q * s.a[j_diff] * J_list[j_diff]
        dual_J_ok = True

    return {
        "label": label,
        "k": s.k,
        "tau": float(tau),
        "K": float(K),
        "lam": float(lam),
        "n_buyers": len(nodes),
        "all_canon_exact_eq_raw": all_canon_exact,
        "S_raw_exact_1": True,
        "hatJ_minus_r_eq_lamJ_exact": True,
        "hatJ_plus_r_eq_lamJ_minus_atom_tau": True,
        "dual_J_exact_verified": dual_J_ok,
        "unsmooth_depth1": [list(w) for w in unsmooth_depth1],
        "unsmooth_deeper": [list(w) for w in unsmooth_deeper],
        "J": [float(x) for x in J_list],
        "Ec2J": [float(x) for x in Ec2J_list],
        "EU2J": [float(x) for x in EU2J_list],
        "Ec2J_inc": all(Ec2J_list[i] < Ec2J_list[i + 1] for i in range(m - 1)),
        "EU2J_inc": all(EU2J_list[i] < EU2J_list[i + 1] for i in range(m - 1)),
        "atom_w_at_cj": [float(x) for x in atom_at_c_list],
        "hatJ_minus_r": [float(x) for x in hatJ_minus_r_list],
        "hatJ_minus_l": [float(x) for x in hatJ_minus_l_list],
        "hatJ_plus_r": [float(x) for x in hatJ_plus_r_list],
        "motion3": motion3_rows,
    }


def verify_motion3_eq10_sign_dual() -> None:
    """Exact Fraction dual-number verification of Motion 3 eq. (10) & eq. (15) sign at fixed P.

    Uses k=3 with exact seller and checks:
      (a) Exact staircase (B1 = B2): d/dt|_{t=0+} [eq. (10) RHS] == -K_P(c_2) + RHS_left!
      (b) Strict drop (B1 > B2): d/dt|_{t=0+} [eq. (10) RHS] == -K_P(c_2) + RHS_right (here smooth)!
    """
    # (a) Exact k=3 staircase
    s = ck.ExactSeller.from_aY([Q(1, 6), Q(1, 4)], [Q(7, 8), Q(7, 8)])
    _, _, _, K, _ = s.staircase_stats()
    res = analyze_candidateA("k3_tmp", s, K)
    lam = Q(1) / (1 + K)
    nodes, c_vals_n = build_diag_tree_with_raw(s, K)
    # Build dual seller X_t for Motion 3 at j=2: F0 -> (1-t)*F0, F1 -> (1-t)*F1, F2 -> F2
    f0d = Dual(s.f[0], -s.f[0])
    f1d = Dual(s.f[1], -s.f[1])
    f2d = Dual(s.f[2], s.F[1])  # f2 + t*F1
    F0d = f0d
    F1d = f0d + f1d
    c1, c2 = s.c[1], s.c[2]
    assert f0d.v + f1d.v + f2d.v == 1 and f0d.dv + f1d.dv + f2d.dv == 0
    M_d = f1d * c1 + f2d * c2
    M_old = s.M
    # P(s) = lam * (K - M_old / (f0 * s)) on [ell, c1], and row 2 on [c1, c2].
    ell = M_old / (s.f[0] * K)
    v1 = nodes[(2,)]["v"]
    v1 = c1  # verify!
    assert nodes[(2,)]["v"] == c1
    v_1 = nodes[(1,)]["v"]
    assert ell < v_1 < c1
    M1 = [(nd["v"], nd["w"]) for nd in nodes.values()]

    # Exact integral of (L_{X_t} - lam W_{X_t}) - (L_F - lam W_F) under nu_P (fixed P!):
    # Since X_t - F = -t * F_old * 1_{[0, c2)}, the integral term is -t * K_P(c2) EXACTLY!
    # Check the shading correction R_F(P) - R_{X_t}(P) as a function of dual t!
    def P_lin_d(xd: Dual) -> Dual:
        return lam * (K - M_old / (s.f[0] * xd))

    # For i=1: beta1_t = f1d / F0d = beta1 (constant!).
    # For i=2: beta2_t = f2d / F1d = (beta2 + t)/(1-t), so t_2(1) = c2 - (1-c2)*beta2_t < c1 for t > 0!
    # Thus for t > 0, P(t_2(1)) uses P_lin_d(t_2(1))!
    beta1_d = f1d / F0d
    assert beta1_d.dv == 0
    beta2_d = f2d / F1d
    assert beta2_d.dv == 1 + s.f[2] / s.F[1]
    t2_1_d = c2 - (1 - c2) * beta2_d
    assert t2_1_d.v == c1 and t2_1_d.dv < 0
    P_t2_1_d = P_lin_d(t2_1_d)
    P_c2 = lam * c_vals_n[2]
    R_X2_d = f2d * (1 - c2) * (P_c2 - P_t2_1_d)
    # R_F2 = f2 * (1-c2) * (P_c2 - P(c1)); R_F1 - R_X1 = t * f1 * int T_P(c1, v, beta1) dM1
    P_c1 = lam * c_vals_n[1]
    R_F1_d = f1d * (1 - c1) * (P_c1 - lam * nodes[(1,)]["n"])  # only v=1 > c1 (since v2 = c1)
    R_F1_0 = s.f[1] * (1 - c1) * (P_c1 - lam * nodes[(1,)]["n"])
    R_F2_0 = s.f[2] * (1 - c2) * (P_c2 - P_c1)
    dR_diff = (R_F1_0 - R_F1_d.v) + (R_F2_0 - R_X2_d.v)
    assert dR_diff == 0
    dR_diff_dt = -R_F1_d.dv - R_X2_d.dv
    # Match against RHS_left computed in analyze_candidateA!
    rhs_left_q = (
        s.f[1] * (1 - c1) * (P_c1 - lam * nodes[(1,)]["n"])
        - s.F[1] * (1 - c2) * (P_c2 - P_c1)
        - s.f[2] * (1 + s.f[2] / s.F[1]) * (1 - c2) ** 2 * (lam * nodes[(2,)]["np_l"])
    )
    assert dR_diff_dt == rhs_left_q, f"{dR_diff_dt} != {rhs_left_q}"

    # Also verify exact direct loss minus lam*W for X_t vs F on [0, c2] at fixed P!
    # For v = 1: L_X - lam W_X = f1*(1-c1)*P(t1(1)) + f2*(1-c2)*P(t2(1)) - lam.
    L1_d = f1d * (1 - c1) * lam * nodes[(1,)]["n"] + f2d * (1 - c2) * P_t2_1_d - lam
    # For v = c1 (mass w2): c1 < c2, only costs 0 and 1 matter! Since t1(c1) = c1, P(c1) - P(c1) = 0:
    # L(c1) = (1 - P(c1)) * f0 * c1, W(c1) = M + f0 * c1
    L2_d = (1 - P_c1) * (f0d * c1) - lam * (M_d + f0d * c1)
    # For v = v_1 < c1 (mass w1): L(v_1) = (1 - P(v_1)) * f0 * v_1, W(v_1) = M + f0 * v_1
    P_v1 = lam * nodes[(1,)]["n"]
    L3_d = (1 - P_v1) * (f0d * v_1) - lam * (M_d + f0d * v_1)
    tot_d = L1_d + nodes[(2,)]["w"] * L2_d + nodes[(1,)]["w"] * L3_d
    assert tot_d.v == 0  # H1 equality at staircase!
    # Compare tot_d.dv with -K_P(c2) + rhs_left_q!
    kp_c2_q = Q(res["motion3"][0]["KP_cj_str"])
    assert tot_d.dv == -kp_c2_q + rhs_left_q, f"{tot_d.dv} != {-kp_c2_q + rhs_left_q}"

    # (b) Strict drop k=3 seller (Y1 > Y2 so B1 > B2 strictly => t2(1) > c1 strictly => P'(U2) smooth!)
    s_drop = ck.ExactSeller.from_aY([Q(1, 6), Q(1, 4)], [Q(9, 10), Q(4, 5)])
    K_d = Q(6)
    lam_d = Q(1) / (1 + K_d)
    f0d = Dual(s_drop.f[0], -s_drop.f[0])
    f1d = Dual(s_drop.f[1], -s_drop.f[1])
    f2d = Dual(s_drop.f[2], s_drop.F[1])
    F0d = f0d
    F1d = f0d + f1d
    c1, c2 = s_drop.c[1], s_drop.c[2]
    Md = f1d * c1 + f2d * c2
    Mold = s_drop.M
    ell_d = Mold / (s_drop.f[0] * K_d)
    U1 = 1 - s_drop.Y[0]
    U2 = 1 - s_drop.P[1] * s_drop.Y[1]
    assert ell_d < U1 < c1 < U2 < c2
    t1_U2 = c1 - (s_drop.f[1] / s_drop.f[0]) * (U2 - c1)
    assert ell_d < t1_U2 < c1
    # Take arbitrary buyer M1 = delta_1 + w2*delta_{U2} + w1*delta_{U1}
    w2 = Q(1, 3)
    w1 = Q(1, 5)
    b_d = w1 + w2
    tau_d = K_d / (1 + K_d)

    def P_lin(x: Q) -> Q:
        return lam_d * (K_d - Mold / (s_drop.f[0] * x))

    def P_seg2_d(xd: Dual) -> Dual:
        t1d = c1 - (s_drop.f[1] / s_drop.f[0]) * (xd - c1)
        return lam_d * (K_d + (s_drop.f[1] * (xd - c1) * (K_d - Mold / (s_drop.f[0] * t1d)) - Mold) / (s_drop.f[0] * xd + s_drop.f[1] * (xd - c1)))

    beta2_d = f2d / F1d
    t2_1_d = c2 - (1 - c2) * beta2_d
    assert t2_1_d.v == U2 and c1 < U2 < c2
    P_t2_d = P_seg2_d(t2_1_d)
    P_U2 = P_t2_d.v
    P_U1 = P_lin(U1)
    P_c1 = P_lin(c1)
    P_c2 = P_seg2_d(Dual(c2)).v
    # Direct loss - lam*W derivative at t=0:
    L1_d = f1d * (1 - c1) * P_U1 + f2d * (1 - c2) * P_t2_d - lam_d
    t1_U2_d = c1 - (f1d / F0d) * (U2 - c1)
    assert t1_U2_d.dv == 0
    E_U2_d = f0d * U2 + f1d * (U2 - c1)
    L2_d = (1 - P_U2) * E_U2_d + f1d * (U2 - c1) * P_lin(t1_U2) - lam_d * (Md + E_U2_d)
    E_U1_d = f0d * U1
    L3_d = (1 - P_U1) * E_U1_d - lam_d * (Md + E_U1_d)
    direct_dt = (L1_d + w2 * L2_d + w1 * L3_d).dv

    # Formula -K_P(c2) + RHS_right
    M1_d = [(Q(1), Q(1)), (U2, w2), (U1, w1)]
    Q1_d = [(U2, w2), (U1, w1)]
    Pmap_d = {U2: P_U2, U1: P_U1}
    wd = lambda x: sum(ww * (vv - x) for vv, ww in M1_d if vv > x)

    def int_DP_d(a_p: Q, b_p: Q) -> Q:
        tot = lam_d * b_d * (b_p - a_p)
        for vv, ww in Q1_d:
            if vv > a_p:
                tot += ww * (tau_d - Pmap_d[vv]) * (min(vv, b_p) - a_p)
        return tot

    KP_d = (
        s_drop.F[0] * int_DP_d(Q(0), c1)
        + s_drop.F[1] * int_DP_d(c1, c2)
        - s_drop.F[1] * wd(c2) * P_c2
        + s_drop.f[1] * wd(c1) * P_c1
    )
    TP1 = (1 - c1) * (P_c1 - P_U1) + w2 * (U2 - c1) * (P_c1 - P_lin(t1_U2))
    TP2 = (1 - c2) * (P_c2 - P_U2)
    dP_U2 = P_seg2_d(Dual(U2, Q(1))).dv
    rhs_d = s_drop.f[1] * TP1 - s_drop.F[1] * TP2 - s_drop.f[2] * (1 + s_drop.f[2] / s_drop.F[1]) * (1 - c2) ** 2 * dP_U2
    assert direct_dt == -KP_d + rhs_d, f"strict drop mismatch: {direct_dt} != {-KP_d + rhs_d}"
    print("[PASS] Exact Fraction dual-number check of Motion 3 eq. (10) & eq. (15) (both B1=B2 left-kink AND B1>B2 right-smooth)!")


def main() -> None:
    verify_motion3_eq10_sign_dual()
    sellers = load_staircase_sellers()
    out = []
    for label, s, K in sellers:
        rec = analyze_candidateA(label, s, K)
        out.append(rec)
        print(f"\n=== {label} (k={rec['k']}, tau={rec['tau']:.10f}, K={rec['K']:.10f}, buyers={rec['n_buyers']}) ===")
        print(f"  canon==raw exact: {rec['all_canon_exact_eq_raw']}, S_raw==1: {rec['S_raw_exact_1']}, "
              f"hatJ-==lam*J: {rec['hatJ_minus_r_eq_lamJ_exact']}, hatJ+==lam*J-w*tau: {rec['hatJ_plus_r_eq_lamJ_minus_atom_tau']}, dual_J: {rec['dual_J_exact_verified']}")
        print(f"  unsmooth_depth1={rec['unsmooth_depth1']}, unsmooth_deeper={rec['unsmooth_deeper']}")
        print(f"  J^(k)    = {[round(x, 6) for x in rec['J']]}")
        print(f"  Ec2*J    = {[round(x, 6) for x in rec['Ec2J']]} (inc={rec['Ec2J_inc']})")
        print(f"  EU2*J    = {[round(x, 6) for x in rec['EU2J']]} (inc={rec['EU2J_inc']})")
        for row in rec["motion3"]:
            print(
                f"  j={row['j']}: LHS=KP={row['KP_cj']:+.8f} | "
                f"RHS_r={row['RHS_right']:+.8f} (LHS<RHS_r: {row['LHS_lt_RHS_right']}, |RHS_r/LHS|={abs(row['RHS_right_over_absLHS']):.3f}) | "
                f"RHS_l={row['RHS_left']:+.8f} (LHS<RHS_l: {row['LHS_lt_RHS_left']}, |RHS_l/LHS|={abs(row['RHS_left_over_absLHS']):.3f}) | "
                f"[t1={row['term1']:+.6f}, t2={row['term2']:+.6f}, t3r={row['term3_right']:+.6f}, t3l={row['term3_left']:+.6f}]"
            )
    out_path = HERE / "wave2_candidateA.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
