#!/usr/bin/env python3
"""Leaf test for the deep-survival note, using decay_valid.py unmodified.

Imports the exact fixed-point replica ../startup-decay-valid/decay_valid.py
(read-only) and tests, at the reported [30,32] seam leaf:

1. BASELINE reproduction: linear/exp/multi(single) full-sum gaps at
   N in {2048,4096,8192} (README of startup-decay-valid section 5:
   353,425 linear / 350,354 exp at N=2048).

3. FALSIFICATION test: the only locatable second certificate from
   second-level flow is (x1=0, W2).  Runs mode="multi" with
   thresholds=[(0,W2),(box_x,box_w)] (contract-respecting increasing x)
   against thresholds=[(0,0),(box_x,box_w)] for W2 in
   {0, W2_diag, box_mass, 4U}: results must be IDENTICAL (early-stop and
   full-sum) -- the additional certificate's mass has zero effect because
   the decay factor at x1=0 is exp(min(s,0)/p)-1 = 0.
   (Both runs reset the replica's (box_x,box_w) to thresholds[0]=(0,.),
   which disables the INITIAL_RATIO reduction identically in both, so the
   comparison isolates the decay subtraction.)

3. CONSISTENCY: multi([(box_x,box_w)]) == exp exactly (inherited check),
   and the B-vs-C difference is quantified as the INITIAL_RATIO reduction
   (a plumbing artifact of the replica's threshold reset, not mathematics).

2. DIAGNOSTIC (not a certificate): evaluation of the SECOND_LAYER bonus
   formula at the leaf coordinates under the uniform k=98..109 driver
   conventions (B=5075/1000, band [30,32]), using the leaf's extracted
   box_w/box_mass for w/mass -- giving N_lo and W2_diag = floor(N_lo/B).
   verify_98.py does not instantiate the bonus patch and SECOND_LAYER is
   proved only for 242..258, so this is a scale diagnostic only.

4. DIAGNOSTIC sweep (not a certificate): hypothetical deeper certificates
   [(box_x,box_w),(x1,W2_diag)] for x1 between box_x and L, showing what a
   location proof would be worth at the leaf.  The location is unproven
   (see README section 3), so these runs are what-ifs, not claims.

Writes leaf_results.json next to this script.  Run: python3 -B leaf_test.py
"""
import importlib.util
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SDV = os.path.normpath(os.path.join(HERE, "..", "startup-decay-valid"))
_spec = importlib.util.spec_from_file_location(
    "decay_valid", os.path.join(SDV, "decay_valid.py"))
dv = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(dv)

U = dv.U
LEAF = dv.LEAF
md, mu, dd, du, logone = dv.md, dv.mu, dv.dd, dv.du, dv.logone


def diagnostic_bonus(B):
    """Diagnostic SECOND_LAYER bonus at the leaf (NOT a certificate).

    Mirrors the Python-variant patch lines of wave3/teamB verify_second.py,
    with the uniform 98..109 driver conventions (cap 4.075 => B=1+kappa).
    w and mass are the leaf's C++-extracted box_w/box_mass; s, S, h1, c1, t
    come from the plain tangent_cut finite() formulas at the leaf coords.
    """
    p, P, k, K = LEAF["p"], LEAF["P"], LEAF["k"], LEAF["K"]
    r, R, l, L = LEAF["r"], LEAF["R"], LEAF["l"], LEAF["L"]
    w = LEAF["box_w"]
    mass = LEAF["box_mass"]
    s = max(30 * U, U + md(p, U + k))          # S_lo, band [30,32]
    S = min(32 * U, U + mu(P, U + K))          # S_hi
    h1 = du(U + R, p + U + R)                   # h upper
    c1 = du(S + B - U, p + U + l)               # C upper
    t = logone(c1 - U)                          # log C upper
    E = mu(P, K) - l - mass                     # J-M upper
    # --- verify_second.py patch lines (Python variant), verbatim logic ---
    bonus = max(0, U - du(mu(B - U, max(0, mu(P, K) - l - w - U)), s))
    d_lo = bonus
    rho = du(mu(E, h1), U - h1)
    slack = max(0, t - dd(max(0, md(p, k) - L), P))
    den = mu(mu(B, rho), slack) + mu(bonus, du(S, p))
    rejected = bool(bonus) and den <= bonus
    if bonus and not rejected:
        bonus += dd(md(bonus, bonus), den - bonus)
    N_lo = bonus
    W2 = dd(N_lo, B) if N_lo else 0
    return {
        "B": B, "s": s, "S": S, "h1": h1, "c1": c1, "t": t, "E": E,
        "d_lo": d_lo, "rho": rho, "slack": slack, "den": den,
        "rejected": rejected, "N_lo": N_lo, "W2_diag": W2,
    }


def run(mode, N, thresholds=None, early_stop=True, b=None):
    return dv.integral_test(b or LEAF, N, mode=mode, thresholds=thresholds,
                            early_stop=early_stop)


def gap(res):
    ok, total, rhs, stopped = res
    return total - rhs


def main():
    out = {"leaf": {k: LEAF[k] for k in LEAF}, "baseline": {},
           "falsification": {}, "diagnostic_bonus": {}, "sweep": []}
    box_x, box_w = LEAF["box_x"], LEAF["box_w"]
    box_mass = LEAF["box_mass"]
    L = LEAF["L"]

    print("=== 1. Baseline reproduction at the seam leaf ===")
    for N in (2048, 4096, 8192):
        row = {}
        for mode in ("linear", "exp"):
            es = run(mode, N, early_stop=True)
            full = run(mode, N, early_stop=False)
            row[mode] = {"early_ok": es[0], "early_gap": gap(es),
                         "full_gap": gap(full), "stop": es[3]}
            print(f"  N={N} {mode:7s} early_ok={es[0]!s:5s} "
                  f"full_gap={gap(full):>8d} stop@{es[3]}")
        single = run("multi", N, thresholds=[(box_x, box_w)], early_stop=False)
        exp_full = run("exp", N, early_stop=False)
        assert single == exp_full, "multi(single) != exp: consistency failure"
        row["multi_single_eq_exp"] = True
        out["baseline"][N] = row
    # README validation: N=2048 full-sum gaps 353,425 (linear) / 350,354 (exp)
    assert out["baseline"][2048]["linear"]["full_gap"] == 353425, \
        out["baseline"][2048]["linear"]
    assert out["baseline"][2048]["exp"]["full_gap"] == 350354, \
        out["baseline"][2048]["exp"]
    print("  multi([(box_x,box_w)]) == exp exactly at every N: OK")
    print("  N=2048 full-sum gaps reproduce startup-decay-valid README")
    print("  (353,425 linear / 350,354 exp): OK\n")

    print("=== 2. Diagnostic SECOND_LAYER bonus at the leaf (NOT a certificate) ===")
    diag = {}
    for B in (5075 * U // 1000, 5050 * U // 1000):
        d = diagnostic_bonus(B)
        diag[B] = d
        print(f"  B={B/U:.4f}: d_lo={d['d_lo']/U:.6f} den={d['den']/U:.6f} "
              f"rejected={d['rejected']} N_lo={d['N_lo']/U:.6f} "
              f"W2_diag={d['W2_diag']/U:.6f}")
        print(f"    (s={d['s']/U:.4f} S={d['S']/U:.4f} t={d['t']/U:.6f} "
              f"E={d['E']/U:.4f} rho={d['rho']/U:.6f} slack={d['slack']/U:.6f})")
    out["diagnostic_bonus"] = {str(B): {k: (v if not isinstance(v, bool) else v)
                                        for k, v in d.items()}
                               for B, d in diag.items()}
    B_main = 5075 * U // 1000
    W2_diag = diag[B_main]["W2_diag"]
    N_lo = diag[B_main]["N_lo"]
    print(f"  using B=5.075 (98..109 cap): N_lo={N_lo} ({N_lo/U:.6f}), "
          f"W2_diag={W2_diag} ({W2_diag/U:.6f})")
    print("  NOTE: diagnostic only -- verify_98.py has no bonus patch and")
    print("  SECOND_LAYER is proved only for 242..258.\n")

    # per-cell budget bound B0 (cell-independent): pre-subtraction slope
    p, P, K = LEAF["p"], LEAF["P"], LEAF["K"]
    l, R = LEAF["l"], LEAF["R"]
    B0 = du(mu(max(0, mu(P, K) - l - box_mass), U + R), p)
    print(f"  per-cell budget bound B0 = {B0} ({B0/U:.6f}); "
          f"W2_diag = {W2_diag} ({W2_diag/U:.6f})"
          f"{' < B0' if W2_diag < B0 else ' >= B0'}")
    out["B0"] = B0
    print()

    print("=== 3. Falsification: zero-location certificate has zero effect ===")
    fals = {}
    for N in (2048, 4096, 8192):
        B_res = run("multi", N, thresholds=[(0, 0), (box_x, box_w)],
                    early_stop=False)
        B_es = run("multi", N, thresholds=[(0, 0), (box_x, box_w)],
                   early_stop=True)
        row = {"reference_gap": gap(B_res), "reference_early": B_es[0],
               "W2_tests": {}}
        for W2 in (0, W2_diag, box_mass, 4 * U):
            A = run("multi", N, thresholds=[(0, W2), (box_x, box_w)],
                    early_stop=False)
            A_es = run("multi", N, thresholds=[(0, W2), (box_x, box_w)],
                       early_stop=True)
            assert A == B_res, f"N={N} W2={W2}: full-sum differs!"
            assert A_es == B_es, f"N={N} W2={W2}: early-stop differs!"
            row["W2_tests"][W2] = {"full_gap": gap(A), "early_ok": A_es[0],
                                   "identical_to_W2_0": True}
        # C: single certificate (INITIAL_RATIO enabled with real box_x)
        C = run("multi", N, thresholds=[(box_x, box_w)], early_stop=False)
        row["single_cert_gap"] = gap(C)
        row["initial_ratio_effect"] = gap(C) - gap(B_res)
        # probe (out-of-contract order, labeled): with thresholds[0] =
        # (box_x,box_w) the reset preserves INITIAL_RATIO, and the zero
        # certificate's increment floors at max(0, 0 - cs_hi[0]) = 0, so the
        # run must equal exp EXACTLY for any W2 -- the subtraction itself is
        # unchanged, not just W2-independent.
        for W2 in (0, W2_diag, 4 * U):
            probe = run("multi", N, thresholds=[(box_x, box_w), (0, W2)],
                       early_stop=False)
            assert probe == run("exp", N, early_stop=False), \
                f"N={N} W2={W2}: probe != exp"
        row["probe_decreasing_order_eq_exp"] = True
        fals[N] = row
        print(f"  N={N}: multi([(0,W2),(box_x,box_w)]) == multi([(0,0),...])")
        print(f"    for W2 in {{0, {W2_diag}, {box_mass}, {4*U}}}: IDENTICAL")
        print(f"    (full_gap={gap(B_res)}, early_ok={B_es[0]}).")
        print(f"    single-certificate gap={gap(C)}; difference "
              f"{gap(C)-gap(B_res)} = INITIAL_RATIO reduction (replica")
        print(f"    plumbing: multi resets (box_x,box_w) to thresholds[0]).")
    out["falsification"] = {str(N): {
        "reference_gap": r["reference_gap"],
        "reference_early_ok": r["reference_early"],
        "W2_tests": {str(k): v for k, v in r["W2_tests"].items()},
        "single_cert_gap": r["single_cert_gap"],
        "initial_ratio_effect": r["initial_ratio_effect"],
        "probe_decreasing_order_eq_exp": r["probe_decreasing_order_eq_exp"],
    } for N, r in fals.items()}
    print("  probe: multi([(box_x,box_w),(0,W2)]) == exp EXACTLY for")
    print("  W2 in {0, W2_diag, 4U} at every N (out-of-contract order;")
    print("  shows the subtraction itself is unchanged when the replica's")
    print("  INITIAL_RATIO reset is preserved).")
    print("  RESULT: the only locatable second certificate (x1=0) changes")
    print("  nothing at the leaf, whatever its mass. QED\n")

    print("=== 4. Diagnostic sweep: hypothetical certificates (NOT certificates) ===")
    print(f"  (B0={B0/U:.6f}; terms are (W-B0)_+, so W2_diag={W2_diag/U:.6f}"
          f"{' < B0: adds nothing even if located' if W2_diag < B0 else ''})")
    for frac in (1, 2, 4):
        x1 = box_x + (L - box_x) * frac // 4
        if x1 <= box_x:
            continue
        for W2, tag in ((W2_diag, "W2_diag"), (box_mass, "box_mass")):
            res = run("multi", 2048, thresholds=[(box_x, box_w), (x1, W2)],
                      early_stop=False)
            res_es = run("multi", 2048, thresholds=[(box_x, box_w), (x1, W2)],
                         early_stop=True)
            out["sweep"].append({"x1": x1, "W2": W2, "W2_tag": tag, "N": 2048,
                                 "full_gap": gap(res), "early_ok": res_es[0]})
            print(f"  deeper x1={x1/U:.6f} W2={tag}={W2/U:.6f}: "
                  f"full_gap={gap(res)} early_ok={res_es[0]} "
                  f"(exp baseline 350354)")
    # what raising W at the EXISTING x0 would be worth (gap G3 avenue:
    # live-entered depth-2 mass sits at level >= 1+x0 by THREE_LIVE, same
    # threshold as depth-1; no inherited certificate provides the split)
    for extra, tag in ((W2_diag, "W2_diag"), (box_mass, "box_mass")):
        b2 = dict(LEAF)
        b2["box_w"] = box_w + extra
        res = run("exp", 2048, b=b2, early_stop=False)
        res_es = run("exp", 2048, b=b2, early_stop=True)
        out["sweep"].append({"raised_W_at_x0": box_w + extra, "extra": extra,
                             "extra_tag": tag, "N": 2048,
                             "full_gap": gap(res), "early_ok": res_es[0]})
        print(f"  raised W at existing x0: box_w+{tag}={b2['box_w']/U:.6f}: "
              f"full_gap={gap(res)} early_ok={res_es[0]} "
              f"(exp baseline 350354) -- what-if for gap G3, not a certificate")
    print("  DIAGNOSTIC ONLY: (x1, W2_diag) is not a certificate -- the")
    print("  location x1>0 is unproven (README section 3) and N_lo is not")
    print("  instantiated at the 98..109 parameters.\n")

    path = os.path.join(HERE, "leaf_results.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"wrote {path}")
    print("ALL LEAF CHECKS PASSED")


if __name__ == "__main__":
    main()
