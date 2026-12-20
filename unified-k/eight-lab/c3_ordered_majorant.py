#!/usr/bin/env python3
"""C3 core module: exact ordered-k8 forced majorant and necessary test.

Generalizes the seven-cost unrelaxed forced majorant (seven-cost/SHARP.md section 4,
building on six-cost/ORDERED.md section 1) from m = 6 to m = 7 positive costs and
turns it into a rigorous per-point necessary test for ordered k = 8 deviations:

  Hypotheses (all checked exactly, zero floats):
    (H1) seller in (a, Y) coordinates, costs 0 = c_0 < ... < c_7 < 1, masses positive;
    (H2) ordered high profits Y_1 >= ... >= Y_7 > 0;
    (H3) all high thresholds active and equal to U_i exactly: theta_i(1) = U_i > 0
         (verified with the adverse-tie exact threshold engine of canonical_k.py);
    (H4) activation K*s >= d, where s = U_1 = 1 - Y_1, d = M/q.

  Conclusion (rigorous): the true adverse-tie canonical prefix satisfies
    n_K(v) <= h(v)  for all v >= s,
  where h is the unclipped forced recursion with lower coefficients frozen at their
  own costs, and the high score satisfies
    J_K = q * sum_i W_i n_K(U_i) <= q * sum_i W_i h(U_i) =: F.
  Hence a strict failure J_K > 1 at this profile forces F > 1.  Contrapositive:
    F <= 1  ==>  this ordered active profile is EXCLUDED as a strict failure
  at this K, under every well-defined tie rule (the adverse rule dominates all
  others; see finite-support/THEOREM.md).

Adverse ties are handled by construction: n_K is the adverse (least-acceptance)
canonical prefix; threshold endpoint ambiguity at tied profits is immaterial
because n_K is continuous (finite-support/THEOREM.md); opt-out at zero profit is
the adverse default.  c3_adverse_ties.py stress-tests each of these exactly.

Run with assertions enabled (never -O).  Pure stdlib + canonical_k.py.
"""

from __future__ import annotations

import json
import sys
from bisect import bisect_right
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("c3 scripts must run with assertions enabled (never -O)")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "breaker"))
import canonical_k as ck  # noqa: E402


def load_k8_witness():
    """Exact rational k = 8 staircase witness from breaker/witnesses_k8_9_10.json."""
    data = json.loads((HERE.parent / "breaker" / "witnesses_k8_9_10.json").read_text())
    rec = data["exact_verified_witnesses"]["8"]
    denom = rec["denom"]
    a = [Q(n, denom) for n in rec["a_num"]]
    x = Q(rec["x_num"], denom)
    s = Q(rec["s_num"], denom)
    assert s == 1 - x and len(a) == 7
    K_lo = Q(rec["K_upper_lo_str"])
    K_hi = Q(rec["K_upper_hi_str"])
    tau_lo = Q(rec["tau_upper_lo_str"])
    tau_hi = Q(rec["tau_upper_hi_str"])
    seller = ck.ExactSeller.from_aY(a, [x] * 7)
    B, L, tau_w, K_w, n_buyers = seller.staircase_stats()
    assert n_buyers == 65 == 1 + 2 ** (8 - 2)
    assert K_lo <= K_w < K_hi and tau_lo <= tau_w < tau_hi
    return {
        "a": a, "s": s, "x": x, "seller": seller,
        "K_lo": K_lo, "K_w": K_w, "K_hi": K_hi,
        "tau_lo": tau_lo, "tau_hi": tau_hi, "tau_w": tau_w,
    }


class ForcedMajorant:
    """Unrelaxed forced majorant h and score bound F at a fixed K (exact rationals).

    Math indices are 1-based in comments; Python lists are 0-based:
      W[i] = W_{i+1}, D[i] = D_{i+1}, Z[i] = Z_{i+1},
      Ap[i] = A'_{i}, L[i] = L_{i}   (Ap[0] = A'_0 = 0, L[0] = L_0 = d).
    Recurrence (seven-cost SHARP.md section 4, verbatim in m = 7):
      A'_i = A'_{i-1} + a_i (K - L_{i-1} / Z_i)
      L_i  = (1 - a_i) L_{i-1} + a_i K Z_i
      h(v) = K + A'_j - L_j / e(v)   on the cost segment c_j < v <= c_{j+1}
      F    = q * sum_i W_i (K + A'_{i-1} - L_{i-1} / D_i)   [= q sum W_i h(U_i)
             when c_{i-1} <= U_i < c_i, the ordered case]
    """

    def __init__(self, seller: ck.ExactSeller, K: Q):
        self.seller = seller
        self.K = Q(K)
        a, Y = seller.a, seller.Y
        m = seller.m
        assert m == 7, "C3 tests the k = 8 case (7 positive costs) only"
        self.W = [a[i] * Y[i] for i in range(m)]
        self.D = [1 - Y[i] + sum(self.W[:i]) for i in range(m)]
        self.Z = [self.D[i] + self.W[i] for i in range(m)]
        self.Ap = [Q(0)] * (m + 1)
        self.L = [Q(0)] * (m + 1)
        self.L[0] = seller.d
        for i in range(1, m + 1):
            self.Ap[i] = self.Ap[i - 1] + a[i - 1] * (self.K - self.L[i - 1] / self.Z[i - 1])
            self.L[i] = (1 - a[i - 1]) * self.L[i - 1] + a[i - 1] * self.K * self.Z[i - 1]
        assert all(l > 0 for l in self.L), "L_j > 0 keeps h increasing"
        # Score majorant F = q sum_i W_i h(U_i) in the ordered case.
        self.F = seller.q * sum(
            self.W[i] * (self.K + self.Ap[i] - self.L[i] / self.D[i]) for i in range(m)
        )
        # Normalized deficit and matched diagonal switch (seven-cost SHARP.md section 4).
        self.A = sum(a)
        self.S = sum(self.W)
        self.V = 1 + self.S
        self.deficit = (1 - self.F) / (self.K * seller.q * self.V)
        z1 = self.Z[0] / self.V
        self.s_star = ((1 + self.A) * z1 - a[0]) / (1 - a[0] + self.A * z1)
        self.t = 1 - self.S / self.A

    def h(self, v: Q) -> Q:
        """Closed-form majorant at 0 < v <= c_7 (segment containing v).

        Certified only up to the top cost: every score evaluation (thresholds
        theta_i(1) <= c_i and the prefix queries) lies in (0, c_7].
        """
        v = Q(v)
        c = self.seller.c
        assert 0 < v <= c[-1], "h closed form certified only on (0, c_7]"
        j = bisect_right(c, v) - 1
        if j >= 1 and c[j] == v:
            j -= 1
        assert 0 <= j <= self.seller.m - 1
        return self.K + self.Ap[j] - self.L[j] / self.seller.e(v)

    def h_raw(self, v: Q) -> Q:
        """Direct unclipped recursion with coefficients frozen at own costs.

        h_raw(v) = K + [sum_{0 < c_i < v} (f_i/q)(v - c_i) h(c_i) - d] / e(v).
        Must equal h(v) exactly (self-tested); this is the algebraic identity
        behind the majorant (six-cost/ORDERED.md section 1).
        """
        v = Q(v)
        num = -self.seller.d
        for i in range(self.seller.m):
            ci = self.seller.c[i + 1]
            if ci < v:
                hci = self.K + self.Ap[i] - self.L[i] / self.Z[i]  # h(c_{i+1})
                num += (self.seller.f[i + 1] / self.seller.q) * (v - ci) * hci
        return self.K + num / self.seller.e(v)


def check_hypotheses(seller: ck.ExactSeller, K: Q):
    """Exact verification of (H1)-(H4).  Returns (ok, reasons)."""
    reasons = []
    ok = True
    if not seller.is_ordered_Y():
        ok = False
        reasons.append("H2 fails: Y not nonincreasing (bypass profile)")
    if seller.has_bypass_at_1():
        ok = False
        reasons.append("H2 fails: bypass at high value 1")
    th = seller.theta_at(Q(1))
    U = [1 - seller.P[i] * seller.Y[i] for i in range(seller.m)]
    for i, (t_i, _m_i, r_i) in enumerate(th):
        if r_i < 0 or t_i <= 0:
            ok = False
            reasons.append(f"H3 fails: theta_{i+1}(1) inactive (r={r_i}, t={float(t_i):.6f})")
        elif t_i != U[i]:
            ok = False
            reasons.append(
                f"H3 fails: theta_{i+1}(1)={float(t_i):.12f} != U_{i+1}={float(U[i]):.12f}"
            )
    s = U[0]
    if not (s > 0):
        ok = False
        reasons.append("H4 fails: s <= 0")
    if not (Q(K) * s >= seller.d):
        ok = False
        reasons.append(f"H4 fails: K*s={float(Q(K)*s):.6f} < d={float(seller.d):.6f}")
    return ok, reasons


def necessary_test(seller: ck.ExactSeller, K: Q, tol=Q(1, 10**18), max_splits=400):
    """Run the C3 necessary test at one exact point.  Zero floats in all verdicts.

    Returns a dict with the exact score interval, exact majorant F, hypothesis
    status, and the verdict: EXCLUDED (F <= 1), SURVIVES (F > 1), or
    OUT-OF-SCOPE (hypotheses fail).  Asserts the majorant sanity property
    J_hi <= F whenever the hypotheses hold.
    """
    K = Q(K)
    ok, reasons = check_hypotheses(seller, K)
    fm = ForcedMajorant(seller, K)
    env = ck.ExactCanonicalEnv(seller, K)
    J_lo, J_hi, terms = env.score_interval(tol=tol, max_splits=max_splits)
    if ok:
        assert J_hi <= fm.F, (
            f"majorant violated: J_hi={float(J_hi):.12f} > F={float(fm.F):.12f}"
        )
        verdict = "EXCLUDED" if fm.F <= 1 else "SURVIVES"
    else:
        verdict = "OUT-OF-SCOPE"
    return {
        "ok": ok, "reasons": reasons, "verdict": verdict,
        "J_lo": J_lo, "J_hi": J_hi, "F": fm.F, "deficit": fm.deficit,
        "s_star": fm.s_star, "t": fm.t, "majorant": fm,
    }


def _self_test() -> None:
    w = load_k8_witness()
    seller, K = w["seller"], w["K_w"]

    # 1. h_raw == h closed form exactly, on every cost segment and at cost points.
    fm = ForcedMajorant(seller, K)
    c = seller.c
    probes = [w["s"]]
    probes += [(c[i - 1] + c[i]) / 2 for i in range(1, 8)]  # one interior point per segment
    probes += [c[i] for i in range(1, 8)]                    # all cost points
    probes += [c[i] + Q(1, 1000) for i in range(1, 7)]       # just above each cost
    probes += [1 - seller.P[i] * seller.Y[i] for i in range(7)]  # all U_i
    assert all(0 < v <= c[-1] for v in probes)
    for v in probes:
        assert fm.h(v) == fm.h_raw(v), f"h identity fails at v={float(v)}"
    print(f"PASS h-identity: h_raw == h exactly at {len(probes)} probes (all 7 segments)")

    # 2. Diagonal witness: hypotheses hold, score exactly 1, majorant sanity.
    res = necessary_test(seller, K)
    assert res["ok"] and res["J_lo"] == res["J_hi"] == 1
    assert res["J_hi"] <= res["F"]
    print(
        f"PASS diagonal: J == 1 exactly, F = {float(res['F']):.12f} "
        f"(majorant strict: F > 1 = J), deficit R = {float(res['deficit']):.6e}"
    )

    # 3. Matched switch: on the diagonal s* == s exactly, and s <= s* <= t.
    assert fm.s_star == w["s"], "diagonal matched switch must equal s exactly"
    assert w["s"] <= fm.s_star <= fm.t
    print(f"PASS matched switch: s* == s == {float(w['s']):.12f} exactly on diagonal; s <= s* <= t")

    # 4. Pointwise majorant n_K(v) <= h(v) at every threshold and cost, v >= s.
    env = ck.ExactCanonicalEnv(seller, K)
    th = seller.theta_at(Q(1))
    pts = [t[0] for t in th] + [seller.c[i] for i in range(1, 8)]
    for v in pts:
        assert v >= w["s"]
        n_lo, n_hi = env.n_interval(v, tol=Q(1, 10**20), max_splits=100)
        assert n_hi <= fm.h(v), f"pointwise majorant fails at v={float(v)}"
    print(f"PASS pointwise majorant: n_K(v) <= h(v) exactly at {len(pts)} points >= s")

    # 5. Ordered deviation: hypotheses hold, J < 1, majorant sanity, verdict logic.
    x = w["x"]
    dev = ck.ExactSeller.from_aY(w["a"], [x] * 6 + [x - Q(1, 100)])
    res = necessary_test(dev, K)
    assert res["ok"] and res["J_hi"] < 1
    assert res["verdict"] in ("EXCLUDED", "SURVIVES")
    print(
        f"PASS deviation sanity: tail-drop 1/100 gives J = {float(res['J_hi']):.12f}, "
        f"F = {float(res['F']):.12f}, verdict {res['verdict']}"
    )
    print("c3_ordered_majorant self-test: ALL PASS")


if __name__ == "__main__":
    _self_test()
