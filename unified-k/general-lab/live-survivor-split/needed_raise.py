#!/usr/bin/env python3
"""Quantify the raise needed at the [30,32] seam leaf to close gap G3,
by exact directed replay (fixed-point replica of the inherited integral,
imported read-only from ../startup-decay-valid/decay_valid.py).

Procedure (all integers, scale U=1e9, exp mode = the valid deduction of
startup-decay-valid README section 2):

1. Baseline assertion: exp full-sum gap at N=2048 is 350,354 and linear
   is 353,425 (reproduces startup-decay-valid README section 5).
2. Binary search the minimal replacement value W* of box_w (all other
   leaf parameters held at their C++-extracted values) such that the
   exp-mode FULL-SUM total is < rhs at N=2048 (the C++ pass criterion
   at depth >= 68).  Also the minimal W for an early-stop pass, and the
   full-sum W* at N=4096.  Monotonicity of the total in box_w is
   verified on a grid around the threshold before the search.
3. Report, with the trace decomposition (trace_boxes.py):
     naive needed raise      = W* - box_w
     sound-rule needed dW2   = W* - w_H      (since W* > w_A, closing
                               requires max(w_A, w_H+dW2) >= W*)
     absorption capacity     = w_A - w_H = box_w - w_H
   i.e. the sound live/prefix split must deliver exactly the absorption
   capacity MORE extra mass than the naive (unsound) add.
4. Evaluate the replay at the certifiable (diagnostic) combinations from
   split_bound.py: W_new = max(w_A, w_H + dW2_lo) (must equal the
   baseline exactly -- zero effective raise) and the naive what-if
   box_w + dW2_lo (unsound per split_bound Test 3, quantified only).

Every raise here is a WHAT-IF, not a certificate: the real checker
recomputes box_mass/box_x/box_w per box, and box_x would shrink as W
rises through the TANGENT_PRICE iteration E = J_hi - M - x*W.  No claim
is made beyond the listed leaf evaluations.

Run: python3 -B needed_raise.py
Writes needed_raise_results.json next to this script.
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

TRACE = json.load(open(os.path.join(HERE, "trace_results.json")))
SPLIT = json.load(open(os.path.join(HERE, "split_bound_results.json")))
W_H = TRACE["replica"]["w_H"]
W_A = TRACE["replica"]["w_A"]
BOX_W = TRACE["replica"]["box_w"]
BOX_X = TRACE["replica"]["box_x"]


def run_with_w(W, N, early_stop):
    b = dict(LEAF)
    b["box_w"] = W
    return dv.integral_test(b, N, mode="exp", early_stop=early_stop)


def gap(res):
    return res[1] - res[2]


def minimal_W(N, early_stop, lo, hi):
    """Minimal W in [lo,hi] with full-sum/early-stop pass (total < rhs).
    Assumes monotone nonincreasing total in W (verified by caller)."""
    # invariant: lo fails, hi passes
    while hi - lo > 1:
        mid = (lo + hi) // 2
        res = run_with_w(mid, N, early_stop)
        ok = res[1] < res[2] if not early_stop else res[0]
        if ok:
            hi = mid
        else:
            lo = mid
    return hi


def main():
    out = {"leaf": {k: LEAF[k] for k in LEAF},
           "w_H": W_H, "w_A": W_A, "box_w": BOX_W, "box_x": BOX_X}

    print("=== 1. Baseline reproduction (exp mode, valid deduction) ===")
    base = {}
    for N in (2048, 4096):
        lin = dv.integral_test(LEAF, N, mode="linear", early_stop=False)
        exp = dv.integral_test(LEAF, N, mode="exp", early_stop=False)
        base[N] = {"linear_gap": gap(lin), "exp_gap": gap(exp)}
        print(f"  N={N}: linear full-sum gap={gap(lin)}  "
              f"exp full-sum gap={gap(exp)}")
    assert base[2048]["linear_gap"] == 353425, base[2048]
    assert base[2048]["exp_gap"] == 350354, base[2048]
    print("  N=2048 gaps reproduce startup-decay-valid README (353,425 /"
          " 350,354): OK")
    out["baseline"] = {str(k): v for k, v in base.items()}

    print("\n=== 2. Monotonicity check of exp full-sum total in box_w ===")
    grid = [BOX_W + d for d in (0, 100_000_000, 300_000_000, 600_000_000,
                                1_000_000_000, 1_500_000_000, 2_000_000_000)]
    totals = [run_with_w(W, 2048, False)[1] for W in grid]
    mono = all(totals[i] >= totals[i + 1] for i in range(len(totals) - 1))
    print(f"  grid W-box_w = {[d for d in (0,100000000,300000000,600000000,1000000000,1500000000,2000000000)]}")
    print(f"  totals       = {totals}")
    print(f"  nonincreasing: {mono}")
    assert mono, "total not monotone in box_w; binary search invalid"
    out["monotone_grid"] = {"W": grid, "totals": totals, "monotone": mono}

    print("\n=== 3. Minimal closing W* (exact binary search) ===")
    # bracket: BOX_W fails (baseline gap > 0); BOX_W + 4U passes?
    hi = BOX_W + 4 * U
    res_hi = run_with_w(hi, 2048, False)
    print(f"  bracket check: W=box_w+4U={hi} full-sum gap={gap(res_hi)} "
          f"({'pass' if res_hi[1] < res_hi[2] else 'FAIL'})")
    assert res_hi[1] < res_hi[2], "bracket upper end does not pass"
    W_star_2048 = minimal_W(2048, False, BOX_W, hi)
    g_at = gap(run_with_w(W_star_2048, 2048, False))
    g_below = gap(run_with_w(W_star_2048 - 1, 2048, False))
    print(f"  N=2048 full-sum: W* = {W_star_2048} ({W_star_2048/U:.6f})")
    print(f"    gap at W*     = {g_at}  (must be < 0)")
    print(f"    gap at W*-1   = {g_below}  (must be >= 0)")
    assert g_at < 0 <= g_below
    # early-stop pass threshold
    W_star_es = minimal_W(2048, True, BOX_W, hi)
    es_ok = run_with_w(W_star_es, 2048, True)[0]
    es_ok_below = run_with_w(W_star_es - 1, 2048, True)[0]
    print(f"  N=2048 early-stop: W*_es = {W_star_es} "
          f"({W_star_es/U:.6f}); ok at W*_es={es_ok}, "
          f"at W*_es-1={es_ok_below}")
    assert es_ok and not es_ok_below
    # N=4096 full-sum
    hi4 = BOX_W + 4 * U
    assert run_with_w(hi4, 4096, False)[1] < run_with_w(hi4, 4096, False)[2]
    W_star_4096 = minimal_W(4096, False, BOX_W, hi4)
    g4 = gap(run_with_w(W_star_4096, 4096, False))
    g4b = gap(run_with_w(W_star_4096 - 1, 4096, False))
    print(f"  N=4096 full-sum: W* = {W_star_4096} ({W_star_4096/U:.6f}); "
          f"gap at W*={g4}, at W*-1={g4b}")
    assert g4 < 0 <= g4b
    out["W_star"] = {"N2048_fullsum": W_star_2048,
                     "N2048_earlystop": W_star_es,
                     "N4096_fullsum": W_star_4096,
                     "gap_at_Wstar_2048": g_at,
                     "gap_below_2048": g_below}

    print("\n=== 3b. Sound compounding channel: box_mass raised with W ===")
    print("  (H >= mass{level >= 1+x0} >= W, so M_new = max(M, W) is a")
    print("   valid H floor; it lowers B0 = (J_hi-M)(1+R)/p further.)")

    def run_compounded(W, N):
        b = dict(LEAF)
        b["box_w"] = W
        b["box_mass"] = max(LEAF["box_mass"], W)
        return dv.integral_test(b, N, mode="exp", early_stop=False)

    lo_c, hi_c = BOX_W, BOX_W + 4 * U
    assert run_compounded(hi_c, 2048)[1] < run_compounded(hi_c, 2048)[2]
    while hi_c - lo_c > 1:
        mid = (lo_c + hi_c) // 2
        if run_compounded(mid, 2048)[1] < run_compounded(mid, 2048)[2]:
            hi_c = mid
        else:
            lo_c = mid
    W_star_c = hi_c
    g_c = gap(run_compounded(W_star_c, 2048))
    g_c_b = gap(run_compounded(W_star_c - 1, 2048))
    print(f"  N=2048 full-sum compounded: W*_c = {W_star_c} "
          f"({W_star_c/U:.6f}); gap at W*_c={g_c}, at W*_c-1={g_c_b}")
    assert g_c < 0 <= g_c_b
    out["W_star_compounded"] = {"N2048_fullsum": W_star_c,
                                 "gap_at": g_c, "gap_below": g_c_b}
    print(f"  vs uncoupled W* = {W_star_2048}: compounding lowers the needed W")
    print(f"  by {W_star_2048 - W_star_c} "
          f"({(W_star_2048 - W_star_c)/U:.6f}); both remain far above any")
    print("  derivable dW2_lo (section 5).")

    print("\n=== 4. Needed raise: naive vs sound live/prefix split ===")
    W_star = W_star_2048
    naive_raise = W_star - BOX_W
    assert W_star > W_A, "expected W* above the ABOVE_COST branch"
    sound_dW2 = W_star - W_H
    absorption = W_A - W_H
    print(f"  W* (N=2048 full-sum)        = {W_star} ({W_star/U:.6f})")
    print(f"  box_w = w_A                 = {BOX_W} ({BOX_W/U:.6f})")
    print(f"  w_H (HARMONIC depth-1)      = {W_H} ({W_H/U:.6f})")
    print(f"  naive needed raise W*-box_w = {naive_raise} "
          f"({naive_raise/U:.6f})   [UNSOUND add, split_bound Test 3]")
    print(f"  sound needed dW2 = W*-w_H   = {sound_dW2} "
          f"({sound_dW2/U:.6f})")
    print(f"  absorption capacity w_A-w_H = {absorption} "
          f"({absorption/U:.6f})")
    print(f"  check: sound - naive = {sound_dW2 - naive_raise} "
          f"= absorption capacity: {sound_dW2 - naive_raise == absorption}")
    assert sound_dW2 - naive_raise == absorption
    out["needed"] = {"W_star": W_star, "naive_raise": naive_raise,
                     "sound_dW2": sound_dW2, "absorption": absorption}

    print("\n=== 5. Certifiable (diagnostic) combinations vs needed ===")
    for tag in ("source_faithful", "deep_survival"):
        dW2_lo = SPLIT["leaf"][f"dW2_lo_{tag}"]
        W_new = max(W_A, W_H + dW2_lo)
        res_new = run_with_w(W_new, 2048, False)
        res_naive = run_with_w(BOX_W + dW2_lo, 2048, False)
        print(f"  [{tag}] dW2_lo = {dW2_lo} ({dW2_lo/U:.6f})")
        print(f"    sound W_new = max(w_A, w_H+dW2_lo) = {W_new} "
              f"-> full-sum gap = {gap(res_new)} "
              f"({'== baseline' if W_new == BOX_W else 'CHANGED'})")
        print(f"    naive what-if box_w+dW2_lo = {BOX_W + dW2_lo} "
              f"-> full-sum gap = {gap(res_naive)} (unsound, quantified)")
        print(f"    needed sound dW2 = {sound_dW2} "
              f"({sound_dW2/U:.6f}); derivable dW2_lo covers "
              f"{dW2_lo / sound_dW2 * 100:.2f}% of it")
        assert W_new == BOX_W and gap(res_new) == base[2048]["exp_gap"]
        out[f"certifiable_{tag}"] = {
            "dW2_lo": dW2_lo, "W_new": W_new,
            "gap_at_W_new": gap(res_new),
            "naive_whatif_gap": gap(res_naive),
            "coverage_pct_of_sound_need": dW2_lo / sound_dW2 * 100}

    print("\n  CONCLUSION: at the seam leaf the sound live/prefix split")
    print("  needs dW2 >= W*-w_H = "
          f"{sound_dW2} ({sound_dW2/U:.6f}) of deeper mass at level")
    print("  >= 1+box_x beyond the HARMONIC depth-1 floor, while the")
    print("  score-vs-level route derives at most dW2_lo = "
          f"{SPLIT['leaf']['dW2_lo_deep_survival']}")
    print(f"  ({SPLIT['leaf']['dW2_lo_deep_survival']/U:.6f}) even with the")
    print("  optimistic wiring -- and any dW2 below the absorption")
    print(f"  capacity {absorption} ({absorption/U:.6f}) is fully absorbed")
    print("  by the ABOVE_COST branch already inside box_w.")

    path = os.path.join(HERE, "needed_raise_results.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    print(f"\nwrote {path}")
    print("NEEDED-RAISE QUANTIFICATION COMPLETE")


if __name__ == "__main__":
    main()
