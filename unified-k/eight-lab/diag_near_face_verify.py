#!/usr/bin/env python3
"""Exact verification for DIAG_NEAR_FACE (near-face hazard deletion).

Modes: delete, face, lemmas, all.  Standard-library exact Fraction
arithmetic only; run with -B and assertions enabled.  Single core.

Proves/verifies:
  delete : setting a_i = 0 in the 8-cost diagonal tree gives EXACTLY the
           7-cost (6-hazard) tree on the reduced hazard vector at the same
           x, for EVERY index i (arbitrary rank, not just first/last).
  face   : on every face a_i = 0 the seven-cost floor K_D^(7) >= 231/50
           applies, giving the explicit uniform margins
             welfare   F - tau* >= 172257/70250000,
             residual  Rs = 45097B - 204903L >= (172257/50) q7 x A7
                       >= (172257/50) (63/100)^6 (5/7) (647/2048 - eps).
  lemmas : L >= q x A (root edges), B >= 1 (M = q x delta > 0),
           SM = H (node-weight sum), E = x (r + beta_child) with beta
           decreasing along edges, and the telescoping node-weight bound
           w_v <= 1 + A/r -- the factored estimate that replaces naive
           per-node bounds of order (A/r)^depth ~ 1e6..1e9.
"""
import random
import sys
from fractions import Fraction as Q
from math import prod
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

K_STAR = Q(204903, 45097)
TAU_STAR = Q(204903, 250000)
K7_FLOOR = Q(231, 50)
A_LO, A_HI = Q(647, 2048), Q(959, 1024)
R_LO, R_HI = Q(31, 2000), Q(2, 5)
A_MAX = Q(37, 100)
X_LO = 1 / (1 + R_HI)   # 5/7
X_HI = 1 / (1 + R_LO)   # 2000/2031


def components_m(al, x):
    """Equal-profit diagonal tree B, L=SG for m=len(al) hazards (exact)."""
    m = len(al)
    q = prod(1 - a for a in al)
    M = 1 - q * (1 + x * sum(al))
    SM = Q(0)
    SG = Q(0)

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = prod(1 - al[u] for u in range(i + 1, j)) * (1 - z)
            g = al[i] * x * (1 - s)
            zz = al[i] * s
            E = 1 + x * (sum(al[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(m, Q(1), Q(1))
    return 1 + M * SM, SG


def residual_rs(al, x):
    """Rs = 45097*B - 204903*L = 45097*(B - K* L); Rs > 0 iff B/L > K*."""
    B, L = components_m(al, x)
    return 45097 * B - 204903 * L


def sample_domain(rng):
    """Exact rational point in the finite-gate candidate domain D."""
    while True:
        A_target = Q(rng.uniform(float(A_LO) + 0.01, float(A_HI) - 0.01)).limit_denominator(10**6)
        us = [rng.random() for _ in range(7)]
        tot = sum(us)
        al = [(Q(u) / Q(tot) * A_target).limit_denominator(10**8) for u in us]
        if all(0 < a < A_MAX for a in al) and A_LO < sum(al) < A_HI:
            break
    r = Q(rng.uniform(float(R_LO) + 0.001, float(R_HI) - 0.001)).limit_denominator(10**6)
    return al, 1 / (1 + r)


def mode_delete(rng, n=6):
    from diag_stationary_pilot import components as components8_ref
    for _ in range(3):
        al, x = sample_domain(rng)
        assert components_m(al, x) == components8_ref(al, x)
    print("DELETE sanity: components_m(m=7) == diag_stationary_pilot.components",
          flush=True)
    for i in range(7):
        for _ in range(n):
            al, x = sample_domain(rng)
            al0 = list(al)
            al0[i] = Q(0)
            got = components_m(al0, x)
            red = al[:i] + al[i + 1:]
            want = components_m(red, x)
            assert got == want, (i, al, x)
        print(f"DELETE PASS index {i}: a_i=0 gives exactly the 6-hazard tree "
              f"on the reduced vector at the same x ({n} exact points)", flush=True)
    # seven-cost floor sanity on reduced trees (necessary condition)
    worst = None
    for _ in range(20):
        al, x = sample_domain(rng)
        red = al[:2] + al[3:]
        B7, L7 = components_m(red, x)
        if L7 > 0:
            k = B7 / L7
            worst = k if worst is None or k < worst else worst
    assert worst is not None and worst > K7_FLOOR
    print(f"DELETE seven-cost floor sanity: min sampled B7/L7 = {float(worst):.6f} "
          f"> 231/50 = {float(K7_FLOOR)}", flush=True)


def face_margin_rs(eps):
    """Explicit uniform lower bound on Rs at any face point z^0 of D with
    a_i <= eps:  Rs >= (172257/50) * q7 * x * A7  with
    q7 >= (63/100)^6, x > 5/7, A7 >= 647/2048 - eps."""
    gap = 45097 * (K7_FLOOR - K_STAR)
    assert gap == Q(172257, 50)
    return gap * (1 - A_MAX) ** 6 * X_LO * (A_LO - eps)


def mode_face(rng, n=12):
    eps = Q(1, 1000)
    bound = face_margin_rs(eps)
    welfare_margin = K7_FLOOR / (1 + K7_FLOOR) - TAU_STAR
    assert welfare_margin == Q(172257, 70250000)
    print(f"FACE welfare margin on any face: F - tau* >= {welfare_margin} "
          f"= {float(welfare_margin):.6e}", flush=True)
    print(f"FACE residual margin (eps=1/1000): Rs >= {bound} "
          f"= {float(bound):.6f}", flush=True)
    worst = None
    for _ in range(n):
        al, x = sample_domain(rng)
        for i in range(7):
            al0 = list(al)
            al0[i] = Q(0)
            rs = residual_rs(al0, x)
            red = al[:i] + al[i + 1:]
            B7, L7 = components_m(red, x)
            q7 = prod(1 - a for a in red)
            A7 = sum(red)
            # L1: L7 >= q7 * x * A7 (root edges), exact check
            assert L7 >= q7 * x * A7
            analytic = Q(172257, 50) * q7 * x * A7
            assert rs >= analytic > 0, (rs, analytic)
            assert rs >= bound
            # welfare form
            F7 = B7 / (B7 + L7)
            assert F7 >= K7_FLOOR / (1 + K7_FLOOR)
            if worst is None or rs < worst:
                worst = rs
    print(f"FACE PASS {n * 7} exact face points: Rs >= per-point analytic "
          f"margin >= uniform bound; sampled min Rs = {float(worst):.4f}",
          flush=True)


def mode_lemmas(rng, n=10):
    """Exact verification of lemmas L1..L5 at rational points of D."""
    for _ in range(n):
        al, x = sample_domain(rng)
        i = rng.randrange(7)
        al[i] = Q(rng.randrange(1, 500), 10000)  # near-face t
        r = 1 / x - 1
        q = prod(1 - a for a in al)
        A = sum(al)
        M = 1 - q * (1 + x * A)
        SM = Q(0)
        SG = Q(0)
        H = Q(0)

        def tree(j, z, w, beta_parent):
            nonlocal SM, SG, H
            for i2 in range(j):
                s = prod(1 - al[u] for u in range(i2 + 1, j)) * (1 - z)
                g = al[i2] * x * (1 - s)
                zz = al[i2] * s
                E = 1 + x * (sum(al[:i2]) - 1 + zz)
                wg = w * g
                W = wg / E
                SM += W
                SG += q * wg
                H += W
                beta_child = sum(al[:i2]) + zz
                # L5: E = x (r + beta_child), beta decreasing along edges
                assert E == x * (r + beta_child)
                assert beta_child <= beta_parent
                # L4: telescoping node-weight bound w_v <= 1 + A/r
                assert W <= 1 + A / r, (W, 1 + A / r)
                tree(i2, zz, W, beta_child)

        tree(7, Q(1), Q(1), A + 1)
        B = 1 + M * SM
        L = SG
        # L1: L >= q x A
        assert L >= q * x * A
        # L2: B >= 1  (M = q x delta, delta >= A^2/2 > 0)
        delta = (1 + r) * (1 / q - 1) - A
        assert delta >= A * A / 2
        assert M == q * x * delta
        assert B >= 1
        # L3: SM = H  (B = 1 + M SM = 1 + q x delta H)
        assert SM == H
        assert B == 1 + q * x * delta * H
    print(f"LEMMAS PASS L1..L5 at {n} exact near-face points "
          f"(L>=qxA, B>=1, SM=H, E=x(r+beta), w_v<=1+A/r)", flush=True)


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    rng = random.Random(20261219)
    if mode in ("delete", "all"):
        mode_delete(rng)
    if mode in ("face", "all"):
        mode_face(rng)
    if mode in ("lemmas", "all"):
        mode_lemmas(rng)
    print("VERIFY PASS", mode, flush=True)


if __name__ == "__main__":
    main()
