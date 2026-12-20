#!/usr/bin/env python3
"""map_r5.py — rigorous coordinate map from physical l=2 five-live sellers to
the C1 r=5 (j=2, k=8) INACTIVE-MULTIPLE polynomial cube [0,1]^11.

Implements the action item of C1.md §7.4: the map inherited from
six-cost/INACTIVE.md §1 (block grouping by first maximizer of F(c_i)(1-c_i),
downward alignment, variables a_i = f_{j+i}/F(c_{j+i}), s = theta_{j+1}(1),
h = w/s, ratios Y_{i+1}/Y_i), specialized to k=8, j=2, r=5, and verified end
to end in exact rational arithmetic (fractions.Fraction, zero floats).

Physical input: canonical_k hazard/profit coordinates (a^ck_1..a^ck_7,
Y^ck_1..Y^ck_7) of an eight-cost seller 0 = c_0 < c_1 < ... < c_7 < 1 with
  c_i = 1 - P^ck_i Y^ck_i,  P^ck_i = prod_{j<=i}(1-a^ck_j),  q_ck = P^ck_7 = f_0,
  F_i = q_ck/P^ck_i,  f_i = q_ck a^ck_i/P^ck_i,  M = 1 - q_ck(1 + sum a^ck_i Y^ck_i).
Branch input: at the actual odds K the high-buyer (v=1) inactive prefix is
exactly {c_1, c_2} (n_K(theta_1(1)) = n_K(theta_2(1)) = 0) and c_3..c_7 are
live (n_K(theta_i(1)) > 0) — the l=2 five-live branch, (j, r) = (2, 5).

Cube output (C1 polynomial variables, build_k8(5) order):
  (a_1..a_5, s, rho_1..rho_4, h) in [0,1]^11 with
  a_i = a^ck_{2+i},  s = theta_3(1) = 1 - P^ck_2 Y^ck_{m*},
  rho_i = Y^IN_{i+1}/Y^IN_i,  h = w/s,
  Y^IN_i = P^ck_2 Y^ck_{sel(2+i)} (sel = selected node = last index of the
  first-maximizer block containing 2+i),  w = (f_1 c_1 + f_2 c_2)/F_2.

Verified per configuration (all exact):
  * block common thresholds match the adverse-tie engine theta_i(1);
  * s = theta_3(1), c_2 <= s < c_3, r_3 = 2;
  * U_i >= theta_{2+i}(1) with equality exactly at block starts;
  * cube membership with strictness flags; Y^IN reconstruction from (s, rho);
  * P^IN_5 = F_2; M' = aligned-seller mean <= M, M' > 0; D_i >= s - w > 0;
  * aligned prices C_i strictly increasing, C_1 > s, C_i <= c_{2+i};
  * f_{2+i}(1-c_{2+i}) <= F_2 W_i (equality iff 2+i is its block's last index);
  * polynomial identity: build_k8(5) polynomial at the cube point equals
    condition (4) of six-cost §3 times v t^2 M' prod D_i (v=27, t=100000);
  * recurrence intermediates equal the physical mapped quantities;
  * envelope chain at the actual K: n_K(theta_{2+i}) <= K_+ + (L(U_i) +
    (K_++1)G_i - M'/F_2)/D_i and S <= Bound = 1 - (4) <= 1;
  * l=2 five-live classification at the actual K via exact n_K intervals.

Also cross-checks the recurrence evaluator against the fully expanded sparse
polynomial (build_k8) at r=2,3,4 on random points, and at r=5 on
dyadic-rational points when --full-poly is passed (build ~2 min, ~2 GB).

Usage:
  python3 -B map_r5.py                 # self-tests + synthetic edge cases + B1 example
  python3 -B map_r5.py --full-poly     # additionally cross-check r=5 expanded build
                                       # at dyadic points (build ~2 min, ~2 GB)
  python3 -B map_r5.py --b1-poly       # additionally cross-check the r=5 expanded
                                       # build at the B1 cube point (slow evaluation)
  python3 -B map_r5.py --b1-only       # only the B1 exact example
"""
from __future__ import annotations

import json
import random
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]                      # bellam-three-cost-welfare/
sys.path.insert(0, str(HERE.parent / "breaker"))
sys.path.insert(0, str(ROOT / "seven-cost"))
sys.path.insert(0, str(HERE))
import canonical_k as ck                    # noqa: E402

# C1 / six-cost §4 constants at k=8, (j, r) = (2, 5).
K_NUM, K_DEN = 454362, 100000               # K_+ = k/t
K_PLUS = Q(K_NUM, K_DEN)
T = Q(K_DEN)
K = Q(K_NUM)
J_INACT = 2
R_ACT = 5
TOTAL_POS = 7
V_DEN = (J_INACT + 1) ** (J_INACT + 1)      # v = 27
U_NUM = J_INACT ** (J_INACT + 1)            # u = 8
ETA_J = Q(U_NUM, V_DEN)                     # eta_2 = 8/27
K8_LO = Q(45436146362329341, 10**16)        # exact witness lower bracket
N_TERMS = 7                                 # positive costs at k=8

FAILURES: list = []
WARN: list = []


def check(cond, msg):
    if not cond:
        FAILURES.append(msg)
        raise AssertionError(msg)


# ---------------------------------------------------------------------------
# Exact physical seller and adverse-tie thresholds
# ---------------------------------------------------------------------------

def seller_data(a, Y):
    """Exact seller from canonical_k (a^ck, Y^ck); lists are 0-indexed with
    list index o holding cost c_o (o = 0..7)."""
    s = ck.ExactSeller.from_aY([Q(x) for x in a], [Q(x) for x in Y])
    return s


def engine_thetas(s):
    """Adverse-tie missed-cost thresholds theta_i(1), i = 1..7 (list index
    i-1 -> (theta_i, m_i, r_i))."""
    return ck.exact_theta_at(list(s.c), list(s.F), Q(1))


# ---------------------------------------------------------------------------
# Block grouping (six-cost INACTIVE.md §1): first maximizer of F(c_i)(1-c_i)
# ---------------------------------------------------------------------------

def first_max_blocks(Y):
    """Y: list of N_TERMS Fractions (1-indexed math indices 1..7 held at list
    positions 0..6).  Returns blocks [(l, m)] with 1-indexed inclusive ends:
    starting at l, m = first (smallest) index >= l maximizing Y, block l..m."""
    blocks = []
    l = 1
    n = len(Y)
    while l <= n:
        seg = Y[l - 1:]
        best = max(seg)
        m = l + seg.index(best)          # first occurrence = first maximizer
        blocks.append((l, m))
        l = m + 1
    return blocks


def selected_nodes(blocks, n=N_TERMS):
    """sel[o] = last index of the block containing o (1-indexed o = 1..n)."""
    sel = {}
    for (l, m) in blocks:
        for o in range(l, m + 1):
            sel[o] = m
    return sel


# ---------------------------------------------------------------------------
# The map: physical (a^ck, Y^ck) -> C1 cube coordinates and intermediates
# ---------------------------------------------------------------------------

def map_r5(a, Y):
    """All quantities exact Fractions.  a, Y: 7 canonical_k coordinates."""
    a = [Q(x) for x in a]
    Y = [Q(x) for x in Y]
    s = seller_data(a, Y)
    c, F, f, P = list(s.c), list(s.F), list(s.f), list(s.P)
    q_ck, M, d = s.q, s.M, s.d
    blocks = first_max_blocks(Y)
    sel = selected_nodes(blocks)

    q_IN = F[2]                                   # F(c_2), six-cost q
    w = (f[1] * c[1] + f[2] * c[2]) / q_IN        # prefix conditional mean
    P2 = P[2]

    a_IN = [a[2 + i] for i in range(R_ACT)]       # a_i = f_{2+i}/F_{2+i} = a^ck_{2+i}
    Y_IN = [P2 * Y[sel[3 + i] - 1] for i in range(R_ACT)]   # Y_i^IN, i = 1..5
    s_cut = 1 - Y_IN[0]                           # s = 1 - Y_1^IN
    rho = [Y_IN[i + 1] / Y_IN[i] for i in range(R_ACT - 1)]
    h = w / s_cut

    P_IN = [Q(1)]
    for ai in a_IN:
        P_IN.append(P_IN[-1] * (1 - ai))          # P_IN[m] = prod_{l<=m}(1-a_l), m=0..5

    W = [a_IN[i] * Y_IN[i] for i in range(R_ACT)]         # W_{i+1}
    Sp = [Q(0)]                                        # Sp[i] = sum_{l<=i} W_l (0-idx)
    for i in range(R_ACT):
        Sp.append(Sp[-1] + W[i])
    S_tot = Sp[R_ACT]                                 # S = sum W
    U = [1 - P_IN[i] * Y_IN[i] for i in range(R_ACT)]       # U_{i+1} = 1 - P_i Y_{i+1}
    D = [1 - Y_IN[i] + Sp[i] - w for i in range(R_ACT)]      # D_{i+1}
    G = [Sp[i] - Y_IN[i] + P_IN[i] * Y_IN[i] for i in range(R_ACT)]  # G_{i+1}
    Mprime = 1 - q_IN * (1 + S_tot - w)
    C = [1 - P_IN[i + 1] * Y_IN[i] for i in range(R_ACT)]   # C_{i+1} = 1 - P_{i+1} Y_{i+1}

    cube = a_IN + [s_cut] + rho + [h]
    return dict(
        seller=s, a=a, Y=Y, c=c, F=F, f=f, P=P, q_ck=q_ck, M=M, d=d,
        blocks=blocks, sel=sel, q_IN=q_IN, w=w, P2=P2,
        a_IN=a_IN, Y_IN=Y_IN, s=s_cut, rho=rho, h=h, P_IN=P_IN,
        W=W, Sp=Sp, S=S_tot, U=U, D=D, G=G, Mprime=Mprime, C=C, cube=cube,
    )


# ---------------------------------------------------------------------------
# C1 polynomial evaluation (exact)
# ---------------------------------------------------------------------------

def eval_poly_recurrence(x, r=R_ACT, k=K, t=T, total_positive=TOTAL_POS):
    """Evaluate the build_k8(r) polynomial at cube point x (2r+1 Fractions in
    order a_1..a_r, s, rho_1..rho_{r-1}, h) by mirroring c1_probe_build.build_k8
    step for step in Fraction arithmetic.  Returns (value, intermediates)."""
    a = x[:r]
    s = x[r]
    rho = x[r + 1:2 * r]
    h = x[2 * r]
    Y = 1 - s
    A = Q(0)
    q = Q(1)
    w = h * s
    Z = []
    Y_seq, E_seq, U_seq, G_seq, W_seq = [], [], [], [], []
    for i in range(r):
        E = 1 - Y + A - w
        U = 1 - q * Y
        G = A - Y + q * Y
        Z.append((E, U, G, Y * a[i]))
        Y_seq.append(Y)
        E_seq.append(E)
        U_seq.append(U)
        G_seq.append(G)
        W_seq.append(Y * a[i])
        q = q * (1 - a[i])
        A = A + a[i] * Y
        if i < r - 1:
            Y = Y * rho[i]
    M = 1 - q * (1 + A - w)
    B = t - q * k * A
    j = total_positive - r
    num, den = j ** (j + 1), (j + 1) ** (j + 1)
    B = B * M * t * den
    D = B
    for row in Z:
        D = D * row[0]
    for i, (E, U, G, W) in enumerate(Z):
        Rr = t * M - q * (k + t) * G
        Rr = Rr * M * t * den + num * q * w * k * (t * M - q * k * (1 - h) * U)
        p = Q(1)
        for j2, row in enumerate(Z):
            if j2 != i:
                p = p * row[0]
        D = D + W * Rr * p
    inter = dict(Y_seq=Y_seq, E_seq=E_seq, U_seq=U_seq, G_seq=G_seq,
                 W_seq=W_seq, M=M, q_final=q, A_final=A, w=w)
    return D, inter


def eval_expanded(poly, x):
    """Evaluate the fully expanded sparse polynomial (P object) at Fractions x
    by clearing denominators per axis with exact integer arithmetic."""
    n = len(x)
    deg = [max(m[j] for m in poly.d) for j in range(n)]
    A = []
    for j in range(n):
        nj, dj = x[j].numerator, x[j].denominator
        A.append([(nj ** e) * (dj ** (deg[j] - e)) for e in range(deg[j] + 1)])
    total = 0
    for m, v in poly.d.items():
        p = v
        for j in range(n):
            p *= A[j][m[j]]
        total += p
    den = 1
    for j in range(n):
        den *= x[j].denominator ** deg[j]
    return Q(total, den)


def condition4(m):
    """Condition (4) of six-cost §3 at the mapped physical quantities."""
    q_IN, w, h = m["q_IN"], m["w"], m["h"]
    S, Mprime = m["S"], m["Mprime"]
    total = 1 - q_IN * K_PLUS * S
    for i in range(R_ACT):
        W, D, G, U = m["W"][i], m["D"][i], m["G"][i], m["U"][i]
        L = ETA_J * K_PLUS * w * ((1 - h) * U * K * q_IN / (Mprime * T) - 1)
        total += (W / D) * (Mprime - q_IN * ((K + T) / T) * G - q_IN * L)
    return total


def poly_factor(m):
    """v t^2 M' prod D_i — the positive multiplier relating (4) to the polynomial."""
    f = Q(V_DEN) * T * T * m["Mprime"]
    for D in m["D"]:
        f = f * D
    return f


def envelope_bounds(m):
    """Per-i envelope upper bound for n(theta_{2+i}) and the total Bound."""
    q_IN, w, h = m["q_IN"], m["w"], m["h"]
    Mprime = m["Mprime"]
    nbounds = []
    bound = q_IN * K_PLUS * m["S"]
    for i in range(R_ACT):
        W, D, G, U = m["W"][i], m["D"][i], m["G"][i], m["U"][i]
        L = ETA_J * K_PLUS * w * ((1 - h) * U * K * q_IN / (Mprime * T) - 1)
        nbounds.append(K_PLUS + (L + (K_PLUS + 1) * G - Mprime / q_IN) / D)
        bound += (W / D) * (q_IN * L + q_IN * (K_PLUS + 1) * G - Mprime)
    return nbounds, bound


# ---------------------------------------------------------------------------
# Verification suite for one physical configuration
# ---------------------------------------------------------------------------

def verify_config(a, Y, Kact=None, label="", classify=True, envelope=True,
                  poly=True, quiet=False):
    """Full exact verification of the map at one configuration.

    Kact: actual odds (Fraction) for classification/envelope checks; if None
    those K-dependent checks are skipped (map identities are K-independent).
    """
    t0 = time.time()
    m = map_r5(a, Y)
    s = m["seller"]
    c, F, f = m["c"], m["F"], m["f"]
    th = engine_thetas(s)                      # list index i-1 -> (theta_i, m_i, r_i)
    thetas = [t[0] for t in th]
    blocks, sel = m["blocks"], m["sel"]
    ok = []

    def note(name, cond, detail=""):
        check(cond, f"[{label}] {name} FAILED {detail}")
        ok.append(name)

    # --- nested thresholds -------------------------------------------------
    note("nested thetas", all(thetas[i] <= thetas[i + 1] for i in range(6)),
         str([str(t) for t in thetas]))

    # --- engine argmax m_i equals the block selected node -------------------
    note("engine m_i == sel(i)", all(th[i - 1][1] == sel[i] for i in range(1, 8)),
         str([(th[i - 1][1], sel[i]) for i in range(1, 8)]))

    # --- block common thresholds match engine and the six-cost formula -----
    for (l, bb) in blocks:
        formula = max(Q(0), 1 - F[bb] * (1 - c[bb]) / F[l - 1])
        for o in range(l, bb + 1):
            note(f"block({l},{bb}) theta_{o} common",
                 thetas[o - 1] == formula,
                 f"engine={thetas[o - 1]} formula={formula}")

    # --- s = theta_3, range, r_3 = 2 ---------------------------------------
    note("s == theta_3(1)", m["s"] == thetas[2], f"{m['s']} vs {thetas[2]}")
    note("c_2 <= s < c_3", c[2] <= m["s"] < c[3], f"c2={c[2]} s={m['s']} c3={c[3]}")
    note("r_3 == 2", th[2][2] == 2, str(th[2][2]))

    # --- U_i >= theta_{2+i}, equality exactly at block starts ---------------
    starts = {l for (l, _) in blocks}
    for i in range(R_ACT):
        o = 3 + i                                # orig index (1-indexed)
        note(f"U_{i+1} >= theta_{o}", m["U"][i] >= thetas[o - 1],
             f"U={m['U'][i]} th={thetas[o - 1]}")
        note(f"U_{i+1} == theta_{o} iff block start",
             (m["U"][i] == thetas[o - 1]) == (o in starts),
             f"U={m['U'][i]} th={thetas[o - 1]} start={o in starts}")

    # --- cube membership with strictness ------------------------------------
    for i, ai in enumerate(m["a_IN"]):
        note(f"a_{i+1} in (0,1)", 0 < ai < 1, str(ai))
    note("s in (0,1)", 0 < m["s"] < 1, str(m["s"]))
    for i, r in enumerate(m["rho"]):
        note(f"rho_{i+1} in (0,1]", 0 < r <= 1, str(r))
    note("h in (0,1)", 0 < m["h"] < 1, str(m["h"]))
    note("w < c_2 (strict)", m["w"] < c[2], f"w={m['w']} c2={c[2]}")
    note("w > 0", m["w"] > 0, str(m["w"]))

    # --- reconstruction identities ------------------------------------------
    yrec = 1 - m["s"]
    for i in range(R_ACT):
        note(f"Y_{i+1}^IN reconstruction", m["Y_IN"][i] == yrec,
             f"{m['Y_IN'][i]} vs {yrec}")
        if i < R_ACT - 1:
            yrec = yrec * m["rho"][i]
    note("P_IN_5 == F_2", m["P_IN"][5] == m["q_IN"],
         f"{m['P_IN'][5]} vs {m['q_IN']}")
    note("a_i == f_{2+i}/F_{2+i}", all(
        m["a_IN"][i] == f[3 + i] / F[3 + i] for i in range(R_ACT)))

    # --- aligned seller ------------------------------------------------------
    aligned_mean = f[1] * c[1] + f[2] * c[2] + sum(
        f[3 + i] * m["C"][i] for i in range(R_ACT))
    note("M' == aligned mean", m["Mprime"] == aligned_mean,
         f"{m['Mprime']} vs {aligned_mean}")
    note("M' <= M", m["Mprime"] <= m["M"], f"{m['Mprime']} vs {m['M']}")
    note("M' > 0", m["Mprime"] > 0, str(m["Mprime"]))
    note("aligned masses preserved", all(
        m["q_IN"] * m["a_IN"][i] / m["P_IN"][i + 1] == f[3 + i]
        for i in range(R_ACT)))
    for i in range(R_ACT):
        note(f"D_{i+1} >= s-w > 0", m["D"][i] >= m["s"] - m["w"] > 0,
             f"D={m['D'][i]} s-w={m['s'] - m['w']}")
    note("C strictly increasing", all(
        m["C"][i] < m["C"][i + 1] for i in range(R_ACT - 1)), str(m["C"]))
    note("C_1 > s", m["C"][0] > m["s"], f"{m['C'][0]} vs {m['s']}")
    for i in range(R_ACT):
        note(f"C_{i+1} <= c_{3+i} (downward)", m["C"][i] <= c[3 + i],
             f"{m['C'][i]} vs {c[3 + i]}")

    # --- profit domination f(1-c) <= q W --------------------------------------
    for i in range(R_ACT):
        o = 3 + i
        lhs = f[o] * (1 - c[o])
        rhs = m["q_IN"] * m["W"][i]
        note(f"f_{o}(1-c_{o}) <= q_IN W_{i+1}", lhs <= rhs, f"{lhs} vs {rhs}")
        note(f"equality iff o is block last",
             (lhs == rhs) == (sel[o] == o), f"lhs={lhs} rhs={rhs} sel={sel[o]}")

    # --- E(s) = q_IN (s - w) ---------------------------------------------------
    Es = s.E(m["s"])
    note("E(s) == q_IN (s-w)", Es == m["q_IN"] * (m["s"] - m["w"]),
         f"{Es} vs {m['q_IN'] * (m['s'] - m['w'])}")

    # --- polynomial identity ----------------------------------------------------
    if poly:
        val, inter = eval_poly_recurrence(m["cube"])
        # recurrence intermediates pinned to the physical map
        note("rec Y_seq == Y_IN", inter["Y_seq"] == m["Y_IN"])
        note("rec E_seq == D", inter["E_seq"] == m["D"])
        note("rec U_seq == U", inter["U_seq"] == m["U"])
        note("rec G_seq == G", inter["G_seq"] == m["G"])
        note("rec W_seq == W", inter["W_seq"] == m["W"])
        note("rec M == M'", inter["M"] == m["Mprime"])
        note("rec q_final == q_IN", inter["q_final"] == m["q_IN"])
        note("rec A_final == S", inter["A_final"] == m["S"])
        note("rec w == h*s == w", inter["w"] == m["h"] * m["s"] == m["w"])
        c4 = condition4(m)
        factor = poly_factor(m)
        note("poly == (4) * v t^2 M' prod D", val == c4 * factor,
             f"poly={val} (4)*factor={c4 * factor}")
        note("poly >= 0 at mapped point", val >= 0, str(val))
        note("(4) >= 0 at mapped point", c4 >= 0, str(c4))
        m["poly_val"] = val
        m["cond4"] = c4

    # --- K-dependent checks ------------------------------------------------------
    if Kact is not None:
        Kact = Q(Kact)
        env = ck.ExactCanonicalEnv(s, Kact)
        tol = Q(1, 10**18)
        nints = [env.n_interval(thetas[i], tol=tol, max_splits=800)
                 for i in range(7)]
        m["n_intervals"] = nints
        m["in_regime"] = bool(c[1] > m["d"] / Kact)
        if classify:
            note("c_1 inactive (n hi == 0)", nints[0][1] == 0, str(nints[0]))
            note("c_2 inactive (n hi == 0)", nints[1][1] == 0, str(nints[1]))
            for i in range(2, 7):
                note(f"c_{i+1} live (n lo > 0)", nints[i][0] > 0, str(nints[i]))
        # Activation inequality E(s) > M/K used by six-cost §1-§2.  Automatic
        # in-regime (E(s) >= E(c_1) = q_ck c_1 > M/K); checked exactly here.
        act_ok = Es > m["M"] / Kact
        m["activation_ok"] = bool(act_ok)
        if not act_ok:
            WARN.append(f"[{label}] E(s) > M/K FAILS at K={Kact} "
                        f"(in_regime={m['in_regime']}): E(s)={Es} "
                        f"M/K={m['M'] / Kact}")
            print(f"  [{label}] WARNING: E(s) > M/K fails at K={float(Kact):.6f} "
                  f"(in_regime={m['in_regime']})", flush=True)
        if envelope:
            if Kact > K_PLUS:
                print(f"  [{label}] K={Kact} > K_+= {K_PLUS}: envelope check "
                      f"skipped (outside certificate coverage K <= K_+)",
                      flush=True)
            else:
                nbounds, bound = envelope_bounds(m)
                for i in range(R_ACT):
                    note(f"envelope n(theta_{3+i}) <= bound_{i+1}",
                         nints[2 + i][1] + (K_PLUS-Kact) <= nbounds[i],
                         f"n_hi={nints[2 + i][1]} bound={nbounds[i]}")
                Slo, Shi, _ = env.score_interval(tol=tol, max_splits=800)
                note("strict cap debit", Shi + (K_PLUS-Kact)*m["q_IN"]*m["S"] <= bound, f"S_hi={Shi} Bound={bound}")
                note("Bound <= 1", bound <= 1, str(bound))
                note("Bound == 1 - (4)", bound == 1 - m["cond4"],
                     f"{bound} vs {1 - m['cond4']}")
                m["S_lo"], m["S_hi"], m["Bound"] = Slo, Shi, bound
    if not quiet:
        print(f"  [{label}] all {len(ok)} checks passed "
              f"({time.time() - t0:.1f}s)", flush=True)
    return m


# ---------------------------------------------------------------------------
# Cross-check: recurrence evaluator vs fully expanded polynomial
# ---------------------------------------------------------------------------

def crosscheck_expanded(r_list=(2, 3, 4), seed=20261220, n_points=3):
    """Validate eval_poly_recurrence against build_k8's expanded sparse
    polynomial at random dyadic points, for several r."""
    from c1_probe_build import build_k8
    import verify_inactive_multiple as vm
    rng = random.Random(seed)
    for r in r_list:
        t0 = time.time()
        poly = build_k8(r)
        vm.P.n = 2 * r + 1
        for _ in range(n_points):
            x = [Q(rng.randint(0, 64), 64) for _ in range(2 * r + 1)]
            v_rec, _ = eval_poly_recurrence(x, r=r)
            v_exp = eval_expanded(poly, x)
            check(v_rec == v_exp,
                  f"expanded cross-check r={r} mismatch: {v_rec} vs {v_exp}")
        print(f"  expanded cross-check r={r}: PASS "
              f"({len(poly.d)} monomials, {time.time() - t0:.1f}s)", flush=True)


def crosscheck_expanded_r5(points, labels=None):
    """r=5 expanded cross-check at the given cube points (slow build ~2 min)."""
    from c1_probe_build import build_k8
    import verify_inactive_multiple as vm
    t0 = time.time()
    poly = build_k8(5)
    vm.P.n = 11
    print(f"  r=5 expanded build: {len(poly.d)} monomials "
          f"({time.time() - t0:.1f}s)", flush=True)
    for idx, x in enumerate(points):
        t1 = time.time()
        v_rec, _ = eval_poly_recurrence(x, r=5)
        v_exp = eval_expanded(poly, x)
        check(v_rec == v_exp,
              f"r=5 expanded mismatch at point {idx}: {v_rec} vs {v_exp}")
        lab = labels[idx] if labels else f"point {idx}"
        print(f"  r=5 expanded cross-check {lab}: PASS "
              f"({time.time() - t1:.1f}s)", flush=True)


# ---------------------------------------------------------------------------
# Synthetic edge-case configurations (exact small rationals)
# ---------------------------------------------------------------------------

def synth_cases():
    """Record-at-2 family variants exercising ties, bypasses, block structure.
    Each returns (a, Y, name).  Hazards chosen so costs are strictly increasing."""
    cases = []
    a_base = [Q(1, 20), Q(1, 15), Q(1, 10), Q(1, 8), Q(1, 6), Q(1, 5), Q(1, 4)]

    # T1: tie at the top of the suffix: Y_2 = Y_3 (record at 2, tie with 3).
    # Expect s = c_2 exactly, block {1,2} then singletons.
    Y = [Q(9, 10), Q(19, 20), Q(19, 20), Q(9, 10), Q(17, 20), Q(4, 5), Q(3, 4)]
    cases.append((a_base, Y, "T1 tie Y2=Y3"))

    # T2: suffix bypass: Y_4 > Y_3 (block {3,4}); Y_2 strict record.
    Y = [Q(9, 10), Q(19, 20), Q(4, 5), Q(17, 20), Q(17, 20), Q(4, 5), Q(3, 4)]
    cases.append((a_base, Y, "T2 suffix bypass block{3,4}"))

    # T3: cross-block tie Y_3 = Y_4 < Y_2 (singleton blocks {3},{4}, rho_1 = 1).
    Y = [Q(9, 10), Q(19, 20), Q(17, 20), Q(17, 20), Q(4, 5), Q(3, 4), Q(7, 10)]
    cases.append((a_base, Y, "T3 cross-block tie Y3=Y4"))

    # T4: ordered decreasing suffix (all singleton blocks), B1-like shape.
    Y = [Q(9, 10), Q(19, 20), Q(9, 10), Q(17, 20), Q(4, 5), Q(3, 4), Q(7, 10)]
    cases.append((a_base, Y, "T4 ordered suffix"))

    # T5: deep bypass chain in the suffix: Y_5 > Y_4 > Y_3 (block {3,4,5}).
    Y = [Q(9, 10), Q(19, 20), Q(3, 4), Q(4, 5), Q(17, 20), Q(17, 20), Q(4, 5)]
    cases.append((a_base, Y, "T5 bypass chain block{3,4,5}"))

    # T6: sub-case (b) shape: ordered decreasing Y from index 1 (Y_1 > Y_2 > ...).
    # Blocks all singletons {1},{2},...; map identities are K-independent.
    Y = [Q(19, 20), Q(9, 10), Q(17, 20), Q(4, 5), Q(3, 4), Q(7, 10), Q(13, 20)]
    cases.append((a_base, Y, "T6 ordered from 1 (sub-case b shape)"))
    return cases


def b1_perturbation_cases():
    """In-regime variants of B1's best exact candidate exercising a suffix
    bypass block, a bypass chain, and the top tie Y_2 = Y_3 (s = c_2).
    Returns list of (a, Y, name)."""
    path = HERE / "b1_verify_results.json"
    if not path.exists():
        return []
    data = json.loads(path.read_text())
    cand = data["part2_candidates"]["candidates"][0]
    a = [Q(x) for x in cand["a_exact"]]
    Y0 = [Q(x) for x in cand["Y_exact"]]
    cases = []
    Y1 = list(Y0)
    Y1[2], Y1[3] = Y0[3], Y0[2]                      # suffix bypass block {3,4}
    cases.append((a, Y1, "B1-pert bypass{3,4}"))
    Y2 = list(Y0)
    Y2[4] = Y0[3] * Q(101, 100)
    Y2[3] = Y0[2]                                    # bypass chain block {3,4,5}
    cases.append((a, Y2, "B1-pert bypass-chain{3,4,5}"))
    Y3 = list(Y0)
    Y3[2] = Y0[1]                                    # top tie Y_2 = Y_3, s = c_2
    cases.append((a, Y3, "B1-pert tie Y2=Y3"))
    return cases


def find_K_for_pattern(a, Y, K_lo=Q(1, 2), K_hi=None, steps=60):
    """Scan K in (0, K_+] for an actual l=2 five-live classification at this
    seller (the C1 certificate covers only K <= K_+).  Returns (K, intervals)
    or None.  Classification only; map identities are K-independent."""
    if K_hi is None:
        K_hi = K_PLUS
    s = seller_data(a, Y)
    th = engine_thetas(s)
    thetas = [t[0] for t in th]
    for i in range(steps + 1):
        Kact = K_lo + (K_hi - K_lo) * Q(i, steps)
        try:
            env = ck.ExactCanonicalEnv(s, Kact)
            nints = [env.n_interval(thetas[j], tol=Q(1, 10**12), max_splits=400)
                     for j in range(7)]
        except Exception:
            continue
        if (nints[0][1] == 0 and nints[1][1] == 0
                and all(nints[j][0] > 0 for j in range(2, 7))):
            return Kact, nints
    return None


# ---------------------------------------------------------------------------
# B1 exact example
# ---------------------------------------------------------------------------

def run_b1_example():
    """Map B1's best in-regime l=2 candidate (exact rationals from
    b1_verify_results.json) through the map at K = K8_LO and verify the whole
    chain, cross-checking the stored exact score interval."""
    path = HERE / "b1_verify_results.json"
    data = json.loads(path.read_text())
    cand = data["part2_candidates"]["candidates"][0]
    a = [Q(x) for x in cand["a_exact"]]
    Y = [Q(x) for x in cand["Y_exact"]]
    Kact = Q(cand["K"])
    print(f"B1 candidate label={cand['label']} K={Kact}", flush=True)
    print(f"  stored S interval: [{cand['S_lo_float']}, {cand['S_hi_float']}]"
          f" width={cand['width_float']}", flush=True)
    m = verify_config(a, Y, Kact=Kact, label="B1-best", classify=True,
                      envelope=True, poly=True)
    # cross-check the recomputed exact score against the stored interval
    Slo_stored, Shi_stored = Q(cand["S_lo"]), Q(cand["S_hi"])
    check(m["S_lo"] == Slo_stored and m["S_hi"] == Shi_stored,
          f"B1 score mismatch: recomputed [{m['S_lo']}, {m['S_hi']}] vs stored "
          f"[{Slo_stored}, {Shi_stored}]")
    print("  recomputed exact S interval matches stored zero-width interval",
          flush=True)
    print(f"  S = {float(m['S_lo']):.16f}", flush=True)
    print("  cube coordinates (a_1..a_5, s, rho_1..rho_4, h):", flush=True)
    names = (["a_%d" % (i + 1) for i in range(5)] + ["s"]
             + ["rho_%d" % (i + 1) for i in range(4)] + ["h"])
    for nm, x in zip(names, m["cube"]):
        print(f"    {nm:6s} = {x}  (~{float(x):.10f})", flush=True)
    print(f"  blocks (1-indexed): {m['blocks']}", flush=True)
    print(f"  s = theta_3 = {m['s']} (~{float(m['s']):.10f}); "
          f"c_2 = {m['c'][2]} (~{float(m['c'][2]):.10f})", flush=True)
    print(f"  w = {m['w']} (~{float(m['w']):.10f}); h = w/s = {m['h']}", flush=True)
    print(f"  M' = {m['Mprime']} (~{float(m['Mprime']):.10f}) <= M = {m['M']}",
          flush=True)
    print(f"  condition (4) = {m['cond4']} (~{float(m['cond4']):.6e}) >= 0",
          flush=True)
    print(f"  polynomial value = {m['poly_val']} (~{float(m['poly_val']):.6e}) >= 0",
          flush=True)
    print(f"  Bound = 1-(4) = {m['Bound']} (~{float(m['Bound']):.10f}); "
          f"S = {float(m['S_lo']):.10f} <= Bound <= 1", flush=True)
    return m


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    args = set(sys.argv[1:])
    t0 = time.time()
    print("map_r5: exact coordinate map l=2 five-live -> C1 r=5 cube", flush=True)

    if "--full-poly" in args:
        print("cross-checking recurrence vs expanded polynomial (r=2,3,4)...",
              flush=True)
        crosscheck_expanded()
        pts = [
            [Q(1, 64), Q(3, 64), Q(5, 64), Q(7, 64), Q(9, 64), Q(11, 64),
             Q(13, 64), Q(15, 64), Q(17, 64), Q(19, 64), Q(21, 64)],
            [Q(0), Q(1, 2), Q(1), Q(1, 4), Q(3, 4), Q(1, 8),
             Q(1), Q(1), Q(1), Q(1), Q(1, 2)],
            [Q(1, 524288), Q(29, 256), Q(61, 512), Q(65, 512), Q(35, 256),
             Q(3, 2048), Q(1, 2), Q(1, 2), Q(1, 2), Q(1, 2), Q(1, 8)],
        ]
        print("cross-checking r=5 expanded build (slow)...", flush=True)
        crosscheck_expanded_r5(pts)

    if "--b1-only" not in args:
        print("cross-checking recurrence vs expanded polynomial (r=2,3,4)...",
              flush=True)
        crosscheck_expanded()

        print("synthetic edge cases (map identities; classification scanned):",
              flush=True)
        for (a, Y, name) in synth_cases() + b1_perturbation_cases():
            # map identities are K-independent; verify without K first
            m = verify_config(a, Y, Kact=None, label=name, classify=False,
                              envelope=False, poly=True)
            found = find_K_for_pattern(a, Y, K_lo=Q(4) if "B1-pert" in name
                                       else Q(1, 2))
            if found is not None:
                Kact, _ = found
                print(f"  [{name}] l=2 five-live classification found at "
                      f"K={Kact} (~{float(Kact):.4f}); re-verifying with K...",
                      flush=True)
                verify_config(a, Y, Kact=Kact, label=name + "@K", classify=True,
                              envelope=True, poly=True)
            else:
                print(f"  [{name}] no l=2 five-live K found in scan "
                      f"(map identities still verified K-independently)",
                      flush=True)

    print("B1 exact example:", flush=True)
    m_b1 = run_b1_example()

    if "--b1-poly" in args:
        print("r=5 expanded cross-check at the B1 cube point (slow)...",
              flush=True)
        crosscheck_expanded_r5([m_b1["cube"]], labels=["B1 cube point"])

    if WARN:
        print("WARNINGS (precise observations, non-fatal):", flush=True)
        for wmsg in WARN:
            print("  " + wmsg, flush=True)
    print(f"ALL CHECKS PASSED ({time.time() - t0:.1f}s total)", flush=True)


if __name__ == "__main__":
    main()
