#!/usr/bin/env python3
"""Trace box_w / box_mass from the actual generated source at the seam leaf.

Replicates, line for line, the `if(L<=U){...}` block of prove() in
../lower-activation-seam/generated_source.cpp (the generated verify_98
C++ driver for k=98..109), at the reported [30,32] seam leaf coordinates
(startup-jumps README section 1.3 DEEP extract), with band [30,32] and
low_mass = 12*U/10 (main()'s band floor for Slo=30).

The replication ASSERTS exact reproduction of the C++-extracted globals
    box_mass = 1935868610, box_x = 335350223, box_w = 1809295841
and then prints the full decomposition, in particular:

  - every `mass` candidate (the INACTIVE_MASS(2) radial term, the
    SECOND_LAYER bonus term, and each patched mix/net term) with the
    running max, so it is visible which term sets box_mass;
  - box_w branch 1  w_H = dd(md(t,j0),t-j0)      (HARMONIC first-level
    floor, COUPLED_PRICE "Computation of M and W": W = tau*j0/(tau-j0),
    "apply HARMONIC to all z_i" = live root children only);
  - box_w branch 2  w_A = mass - mu(alpha,E)     (ABOVE_COST.md:
    H_+ >= M - alpha_hi(J_hi-M), where H_+ is the mass at v >= c_1,
    i.e. depth-1 PLUS all deeper live-entered weight by THREE_LIVE);
  - which branch is active, and the final x iteration (TANGENT_PRICE).

Semantics proved by the trace (see README.md):
  box_mass = max(low_mass, mass) floors H = TOTAL nonroot weight
  (INACTIVE_MASS (2) / SECOND_LAYER radial form (R + B*Aj/(A-j))/(B-R));
  box_w = max(w_H, w_A) floors the mass at level >= 1+box_x, where
  w_H counts depth-1 only and w_A already counts deeper live-entered
  weight in aggregate inside H_+.

Primitives are imported read-only from ../startup-decay-valid/decay_valid.py
(same fixed-point semantics as the C++: md/dd floor, mu/du ceil).

Run: python3 -B trace_boxes.py
Writes trace_results.json next to this script.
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
md, mu, dd, du, cu = dv.md, dv.mu, dv.dd, dv.du, dv.cu
el, logone = dv.el, dv.logone

# Reported seam leaf, post-update coordinates at the depth-68 integral
# call (startup-jumps README section 1.3, DEEP line; decay_valid.LEAF).
LEAF = dv.LEAF
# C++-extracted globals at that call (same source):
CPP_BM, CPP_BX, CPP_BW = 1935868610, 335350223, 1809295841

SLO, SHI = 30, 32          # band [30,32]
LOW_MASS = 12 * U // 10     # main(): Slo=30 -> 12*U/10
A_CAP = 4075 * U // 1000   # constexpr A


def prove_L_block(p, P, k, K, r, R, l, L, Slo, Shi, low_mass, trace=None):
    """Verbatim Python transcription of generated_source.cpp prove()'s
    `if(L<=U){...}` block.  Returns dict with box_mass/box_x/box_w and
    the full decomposition; raises AssertionError where the C++ would
    `return true` (reject) -- at the leaf no reject may trigger."""
    def note(key, val):
        if trace is not None:
            trace[key] = val

    B = 5075 * U // 1000
    s = max(Slo * U, U + md(p, U + k))
    S = min(Shi * U, U + mu(P, U + K))
    h0 = dd(U + r, P + U + r)
    h1 = du(U + R, p + U + R)
    y0 = dd(max(0, U - mu(U + L, h1)), P)
    c1 = du(S + B - U, p + U + l)
    cq = md(s + 4037000000, h0)
    c1 = min(c1, max(du(B + mu(p, U + K), p + U + l),
                     du(B + mu(P, U + K), P + U + l)))
    cq = max(cq, min(md(5037000000 + md(p, U + k), dd(U + r, p + U + r)),
                     md(5037000000 + md(P, U + k), dd(U + r, P + U + r))))
    c1 = min(c1, du(mu(S + B - U, U - h0), p + l))
    note("s", s); note("S", S); note("h0", h0); note("h1", h1)
    note("y0", y0); note("c1", c1); note("cq", cq)

    E0 = mu(P, K) - l - low_mass
    assert E0 > 0, "E0<=0: C++ would reject"
    x0 = 0
    x0_iter = []
    for _ in range(6):
        x0 = dd(md(md(cq, U + low_mass), md(U + x0, U + x0)), mu(B - U, E0))
        assert x0 <= L, "x0>L: C++ would reject"
        x0_iter.append(x0)
    note("x0_preiter", x0_iter)
    if p + l > x0:
        c1 = min(c1, du(mu(S + B - U, max(0, U - md(U + x0, h0))), p + l - x0))
    note("c1_final", c1)

    R0 = md(cq, U + dd(dd(l, P + l), U + L))
    assert R0 < B, "R0>=B: C++ would reject"
    assert c1 > U and cq < B, "c1<=U or cq>=B: C++ would reject"
    note("R0", R0)

    debit = max(0, md(p, k) - L - du(S + B - U, B))
    lg = logone(c1 - U)
    haz = lg - md(lg, lg) // 218 + cu(mu(mu(lg, lg), lg), 71286)
    budget = haz - dd(debit, P)
    rat = dd(U + dd(4037000000, S), B)
    vv = dd(rat, 2 * U - rat)
    j = 2 * md(vv, U + md(vv, vv) // 3 + md(md(vv, vv), md(vv, vv)) // 5
              + md(md(md(vv, vv), md(vv, vv)), md(vv, vv)) // 7)
    j += md(j, j) // 218
    lam = md(dd(4037000000, B), dd(l, U + l))
    unused = max(0, md(p, k) - L - du(S + B - U, B))
    frac = dd(unused, S)
    rawScore = j
    alphaMin = lam
    note("debit", debit); note("lg", lg); note("haz", haz)
    note("budget", budget); note("rat", rat); note("j_pre", j)
    note("lam_pre", lam); note("frac", frac)

    lam_raised = None
    if lam >= 100000000 and s >= 24 * U and rat >= 220000000:
        vlow = U - du(max(0, mu(P, K) - l), s)
        choices = [(68, 5), (66, 7), (65, 7), (64, 8), (62, 10), (60, 13),
                   (58, 16), (56, 16), (54, 16), (52, 16), (50, 16)]
        for (c0, c1_) in choices:
            if frac > c1_ * 10000000:
                continue
            target = c0 * 10000000
            trial = j + md(dd(target, U - target),
                           md(md(frac, frac), 1550000000)) // 2
            if vlow <= 0 or trial >= budget:
                continue
            low = lam
            high = 110000000
            while high <= target:
                if high <= low:
                    high += 10000000
                    continue
                length = du(U, md(s, U - du(mu(high, B), 4037000000)))
                diff = max(0, U - du(trial, budget) - du(length, vlow))
                if dd(md(diff, diff), length) < mu(
                        du(mu(frac, 1550000000), U - target),
                        du(target - low, low)):
                    break
                low = high
                high += 10000000
            if low == target:
                lam = target
                lam_raised = target
                break
    note("lam_post", lam); note("lam_raised_to", lam_raised)

    j += md(dd(lam, U - lam),
            md(md(frac, frac), 1550000000 if lam >= 500000000 else U)) // 2
    assert budget > j, "budget<=j: C++ would reject"
    note("j_post", j)

    # --- mass candidates (box_mass decomposition) ---
    mass_terms = []
    mass = dd(R0 + md(B, dd(md(budget, j), budget - j)), B - R0)
    mass_terms.append(("radial_R0", mass))
    E = mu(P, K) - l - mass
    assert E > 0, "E<=0: C++ would reject"

    z = md(y0, max(0, md(p, k) - L))
    t = haz
    rawJ = max(0, md(p, k) - L)
    assert rawJ < S, "rawJ>=S: C++ would reject"
    v = max(dd(z, 2 * U + z), dd(rawJ, 2 * S - rawJ))
    j0 = 2 * md(v, U + md(v, v) // 3 + md(md(v, v), md(v, v)) // 5
               + md(md(md(v, v), md(v, v)), md(v, v)) // 7)
    j0 += md(j0, j0) // 218
    assert t > j0, "t<=j0: C++ would reject"
    note("z", z); note("t_haz", t); note("rawJ", rawJ); note("v_atanh", v)
    note("j0", j0)

    # box_w branch 1: HARMONIC first-level floor  W_H = t*j0/(t-j0)
    w_H = dd(md(t, j0), t - j0)
    note("w_H_harmonic", w_H)

    bonus = max(0, U - du(mu(B - U, max(0, mu(P, K) - l - w_H - U)), s))
    rho = du(mu(E, h1), U - h1)
    slack = max(0, t - dd(max(0, md(p, k) - L), P))
    den = mu(mu(B, rho), slack) + mu(bonus, du(S, p))
    assert not (bonus and den <= bonus), "bonus&&den<=bonus: reject"
    if bonus:
        bonus += dd(md(bonus, bonus), den - bonus)
    note("bonus", bonus); note("rho", rho); note("slack", slack)
    note("den", den)

    jlive = max(0, md(p, k) - L)
    rp = cq + md(R0 - cq, dd(jlive, U + L + jlive))
    note("rp", rp)
    m2 = dd(rp + md(B, dd(md(budget, j), budget - j)) + bonus, B - rp)
    mass = max(mass, m2)
    mass_terms.append(("rp_plus_bonus", m2))

    def mix_patch(cond, trial_lo, w_trial, w_j0, w_haz, div):
        if not cond:
            return None
        fjoint = min(frac, 70000000)
        trialJ = rawScore + md(dd(trial_lo, U - trial_lo),
                               md(md(fjoint, fjoint), 1550000000)) // 2
        mix = (w_trial * trialJ + w_j0 * j0) // 100 - w_haz * haz
        if mix <= 0:
            return None
        return dd(rp + md(B, mix // div) + bonus, B - rp)

    def net_patch(cond, trial_lo, c_trial, c_j0, c_haz, div):
        if not cond:
            return None
        fj = min(frac, 70000000)
        tj = rawScore + md(dd(trial_lo, U - trial_lo),
                           md(md(fj, fj), 1550000000)) // 2
        net = c_trial * tj + c_j0 * j0 - c_haz * haz
        if net <= 0:
            return None
        return dd(rp + md(B, net // div) + bonus, B - rp)

    JK = mu(P, K) - l
    common = (B <= 5100000000 and rat >= 220000000)
    cand = mix_patch(s >= 26 * U and common and alphaMin >= 150000000
                     and JK <= md(s, 330000000),
                     500000000, 336, 564, 4, 1)
    if cand is not None:
        mass = max(mass, cand); mass_terms.append(("mix_s26", cand))
    cand = mix_patch(s >= 27 * U and common and alphaMin >= 150000000
                     and JK <= md(s, 320000000),
                     550000000, 332, 568, 4, 1)
    if cand is not None:
        mass = max(mass, cand); mass_terms.append(("mix_s27", cand))
    cand = mix_patch(s >= 28 * U and common and alphaMin >= 150000000
                     and JK <= md(s, 300000000),
                     600000000, 328, 572, 4, 1)
    if cand is not None:
        mass = max(mass, cand); mass_terms.append(("mix_s28", cand))

    Up = U + p + l
    common2 = common and alphaMin >= 200000000
    for (thresh, trial_lo, ct, cj, ch, div, tag) in (
            (15600000000, 570000000, 5248, 9152, 6400, 1600, "net_156"),
            (17420000000, 620000000, 5184, 9216, 6400, 1600, "net_174a"),
            (17420000000, 570000000, 5704, 11196, 8100, 1600, "net_174b"),
            (19320000000, 640000000, 5408, 10217, 7225, 1600, "net_193a"),
            (19320000000, 620000000, 5632, 11268, 8100, 1600, "net_193b"),
            (21000000000, 640000000, 5632, 11268, 8100, 1600, "net_210")):
        cand = net_patch(Up >= thresh and common2, trial_lo, ct, cj, ch,
                         div)
        if cand is not None:
            mass = max(mass, cand); mass_terms.append((tag, cand))
    note("mass_terms", mass_terms)
    note("mass_final", mass)

    E = mu(P, K) - l - mass
    assert E > 0, "E<=0 after mass: C++ would reject"
    E_pre_alpha = E
    note("E_pre_alpha", E)

    # box_w branch 2: ABOVE_COST  H_+ >= M - alpha_hi*(J_hi - M)
    alpha_cond = p > mu(L, U + R)
    alpha = None
    w_A = None
    if alpha_cond:
        alpha = du(mu(R, p + L) + L, p - mu(L, U + R))
        w_A = mass - mu(alpha, E)
    note("alpha_cond", alpha_cond)
    note("alpha", alpha)
    note("w_A_above_cost", w_A)

    w = w_H
    if alpha_cond:
        w = max(w, w_A)
    note("w_after_max", w)

    # final x iteration (TANGENT_PRICE), lhs fixed, E updated inside
    x = 0
    lhs = md(cq, U + mass)
    x_iter = []
    for _ in range(10):
        assert lhs <= mu(B - U, E), "lhs>mu(B-U,E): C++ would reject"
        x = dd(md(lhs, md(U + x, U + x)), mu(B - U, E))
        assert x <= L, "x>L: C++ would reject"
        x_iter.append(x)
        E = mu(P, K) - l - mass - md(x, w)
        assert E > 0, "E<=0 in x loop: C++ would reject"
    note("x_iter", x_iter)
    note("lhs", lhs)

    box_mass = max(low_mass, mass)
    box_x = x
    box_w = w

    # post-assignment saving block (can only reject; replicate to assert)
    slope = min(U // 24, dd(U - L, mu(U + L, P)))
    saving = md(8 * U + x - L, E) - 16 * mass
    if saving > 0:
        pivot = 4 * L // 5
        intercept = 2 * mu(pivot, pivot) + mu(L, U - pivot)
        rate = min(intercept // 24, dd(md(L, U - pivot), P))
        upper = mu(intercept, E) - md(rate, saving)
        assert md(lhs, md(md(U + pivot, U + pivot), U + pivot)) <= mu(
            B - U, upper), "saving block: C++ would reject"
        E -= md(slope, saving)
    assert md(md(cq, U + mass), md(U + L, U + L)) <= mu(mu(B - U, E), L), \
        "final check: C++ would reject"

    return {"box_mass": box_mass, "box_x": box_x, "box_w": box_w,
            "w_H": w_H, "w_A": w_A, "alpha": alpha, "mass": mass,
            "mass_terms": mass_terms, "E_pre_alpha": E_pre_alpha}


def main():
    b = LEAF
    trace = {}
    res = prove_L_block(b["p"], b["P"], b["k"], b["K"], b["r"], b["R"],
                        b["l"], b["L"], SLO, SHI, LOW_MASS, trace)

    print("=== Replication of prove()'s L<=U block at the [30,32] seam leaf ===")
    print(f"  coordinates: p={b['p']} P={b['P']} k={b['k']} K={b['K']}")
    print(f"               r={b['r']} R={b['R']} l={b['l']} L={b['L']}")
    print(f"  band [{SLO},{SHI}], low_mass={LOW_MASS} ({LOW_MASS/U})")
    print()
    print("--- reproduction check against C++-extracted globals ---")
    ok = (res["box_mass"] == CPP_BM and res["box_x"] == CPP_BX
          and res["box_w"] == CPP_BW)
    print(f"  box_mass: replica {res['box_mass']}  C++ {CPP_BM}  "
          f"{'MATCH' if res['box_mass']==CPP_BM else 'MISMATCH'}")
    print(f"  box_x:    replica {res['box_x']}  C++ {CPP_BX}  "
          f"{'MATCH' if res['box_x']==CPP_BX else 'MISMATCH'}")
    print(f"  box_w:    replica {res['box_w']}  C++ {CPP_BW}  "
          f"{'MATCH' if res['box_w']==CPP_BW else 'MISMATCH'}")
    assert ok, "replication does not reproduce the C++ globals"
    print("  ALL THREE MATCH: the transcription is exact.\n")

    print("--- box_mass decomposition (mass candidates, running max) ---")
    run = 0
    for tag, val in res["mass_terms"]:
        run = max(run, val)
        print(f"  {tag:16s} candidate={val:>12d} ({val/U:.6f})  "
              f"running max={run:>12d} ({run/U:.6f})")
    print(f"  low_mass floor {LOW_MASS} ({LOW_MASS/U}); "
          f"box_mass = max(low_mass, mass) = {res['box_mass']} "
          f"({res['box_mass']/U:.6f})")
    active = [tag for tag, val in res["mass_terms"]
              if val == res["mass"]]
    print(f"  active mass term(s): {active}\n")

    print("--- box_w decomposition ---")
    print(f"  branch 1 (HARMONIC, depth-1 only):  w_H = {res['w_H']} "
          f"({res['w_H']/U:.6f})")
    if res["w_A"] is not None:
        print(f"  branch 2 (ABOVE_COST, H_+ at v>=c1): w_A = {res['w_A']} "
              f"({res['w_A']/U:.6f})   [alpha={res['alpha']} "
              f"({res['alpha']/U:.6f}), cond p>mu(L,U+R) held]")
    else:
        print("  branch 2 (ABOVE_COST): condition p>mu(L,U+R) FAILED, "
              "w_A not computed")
    print(f"  box_w = max(w_H, w_A) = {res['box_w']} "
          f"({res['box_w']/U:.6f})")
    if res["w_A"] is not None:
        if res["w_H"] >= res["w_A"]:
            print(f"  ACTIVE BRANCH: 1 (HARMONIC). w_H - w_A = "
                  f"{res['w_H']-res['w_A']} ({(res['w_H']-res['w_A'])/U:.6f})")
        else:
            print(f"  ACTIVE BRANCH: 2 (ABOVE_COST). w_A - w_H = "
                  f"{res['w_A']-res['w_H']} ({(res['w_A']-res['w_H'])/U:.6f})"
                  "  -- deeper live-entered mass is ALREADY counted in"
                  " aggregate inside box_w via H_+.")
    print()
    print("--- key intermediates ---")
    for key in ("s", "S", "cq", "c1_final", "R0", "haz", "budget", "j_post",
                "lam_post", "frac", "j0", "t_haz", "bonus", "rp",
                "E_pre_alpha", "lhs"):
        if key in trace:
            val = trace[key]
            print(f"  {key:12s} = {val} ({val/U:.6f})" if isinstance(val, int)
                  else f"  {key:12s} = {val}")
    print(f"  x_iter     = {trace.get('x_iter')}")
    print(f"  x0_preiter = {trace.get('x0_preiter')}")

    out = {"leaf": {k: b[k] for k in b},
           "replica": {k: (v if not isinstance(v, list) else v)
                       for k, v in res.items() if k != "mass_terms"},
           "mass_terms": res["mass_terms"],
           "trace": {k: v for k, v in trace.items()},
           "cpp_extracted": {"box_mass": CPP_BM, "box_x": CPP_BX,
                             "box_w": CPP_BW},
           "reproduction_match": ok}
    path = os.path.join(HERE, "trace_results.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    print(f"\nwrote {path}")
    print("TRACE REPRODUCTION PASSED")


if __name__ == "__main__":
    main()
