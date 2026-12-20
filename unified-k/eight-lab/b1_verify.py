#!/usr/bin/env python3
"""B1 exact rational verification (pure fractions.Fraction, zero floats in checks).

Part 1 — exact check of the B1 structural characterization on random k=8 sellers
in the Thm-3 regime (c_1 > d/K, K <= K_D^(7) so tau < gamma_7):
  (A) theta_1(1) = (1 - max_i Y_i)^+ exactly;
  (B) zero-reach of n_K is exactly d/K: n_K(d/K) = 0 and n_K > 0 on (d/K, c_1];
  (C) c_i inactive (n_K(theta_i(1)) = 0)  <=>  theta_i(1) <= d/K;
  (D) l=2 five-live pattern  <=>  strict record at j=2:
      Y_2 > Y_1, Y_2 >= max_{i>=3} Y_i, Y_2 >= 1 - d/K, and theta_i(1) > d/K (i=3..7).

Part 2 — exact sound-interval verification of the top search candidates from
b1_results.json at K = K_witness^(8) lower bracket (exact rational) and in-band K:
  S in [S_lo, S_hi] (sound), exact inactivity/liveness of each term, and the
  Theorem-3 necessary conditions (c_1 > ell_C, N_K(c_7) <= 1, f_0+M < tau, f_7 < c_7).

Run: python3 b1_verify.py [--candidates-only]
Writes: b1_verify_results.json
"""
from __future__ import annotations

import json
import random
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "breaker"))
import canonical_k as ck  # noqa: E402

K8_LO = Q(45436146362329341, 10**16)
K7_HI = Q(462573, 100000)
TOL = Q(1, 10**18)
M = 7


def exact_n(env, v):
    """Classify n_K(v): 'zero' (hi==0), 'pos' (lo>0), else 'undetermined'."""
    lo, hi = env.n_interval(v, tol=TOL, max_splits=800)
    if hi == 0:
        return "zero", lo, hi
    if lo > 0:
        return "pos", lo, hi
    return "undetermined", lo, hi


A_D_Q = [Q(4760681, 10**8), Q(5984306, 10**8), Q(6920037, 10**8), Q(7606151, 10**8),
         Q(8134557, 10**8), Q(8576518, 10**8), Q(8980633, 10**8)]
X_D_Q = Q(91667995, 10**8)


def random_exact_seller(rng, record2_bias=False):
    """Witness-biased exact sellers so the Thm-3 regime (c_1 > d/K) is sampled."""
    for _ in range(300):
        mode = rng.random()
        if mode < 0.45:
            # witness-perturbed
            a = [x + Q(rng.randint(-800, 800), 10**6) for x in A_D_Q]
            a = [min(Q(95, 100), max(Q(1, 1000), x)) for x in a]
            Y = [X_D_Q + Q(rng.randint(-6000, 6000), 10**6) for _ in range(M)]
        elif mode < 0.8:
            # record-at-2 structure near witness scale
            a = [x + Q(rng.randint(-1500, 1500), 10**6) for x in A_D_Q]
            a = [min(Q(95, 100), max(Q(1, 1000), x)) for x in a]
            y2 = X_D_Q + Q(rng.randint(0, 25000), 10**6)
            y1 = y2 - Q(rng.randint(100, 20000), 10**6)
            if y1 <= 0:
                continue
            Y = [y1, y2] + [y2 * Q(rng.randint(700, 1000), 1000) for _ in range(M - 2)]
        else:
            a = [Q(rng.randint(2, 90), 100) for _ in range(M)]
            if record2_bias and rng.random() < 0.7:
                y2 = Q(rng.randint(88, 135), 100)
                y1 = y2 - Q(rng.randint(1, 25), 100)
                if y1 <= 0:
                    continue
                Y = [y1, y2] + [y2 * Q(rng.randint(40, 100), 100) for _ in range(M - 2)]
            else:
                Y = [Q(rng.randint(5, 135), 100) for _ in range(M)]
        try:
            s = ck.ExactSeller.from_aY(a, Y)
        except Exception:
            continue
        return s
    return None


def part1_characterization(n_samples=40, seed=777):
    rng = random.Random(seed)
    stats = dict(samples=0, thm3_regime=0, A_ok=0, A_bad=0, B_ok=0, B_bad=0,
                 C_ok=0, C_bad=0, C_undet=0, D_ok=0, D_bad=0, D_undet=0,
                 l2_positive=0, mismatches=[])
    K = K8_LO
    for _ in range(n_samples):
        s = random_exact_seller(rng, record2_bias=True)
        if s is None:
            continue
        stats["samples"] += 1
        d, q = s.d, s.q
        ell = d / K
        thm3 = s.c[1] > ell
        if thm3:
            stats["thm3_regime"] += 1
        try:
            env = ck.ExactCanonicalEnv(s, K)
        except Exception as e:
            stats["mismatches"].append(f"env build failed: {e}")
            continue
        th = s.theta_at(Q(1))
        thetas = [t[0] for t in th]
        # (A) theta_1(1) = (1 - max Y)^+
        expect_th1 = max(Q(0), 1 - max(s.Y))
        if thetas[0] == expect_th1:
            stats["A_ok"] += 1
        else:
            stats["A_bad"] += 1
            stats["mismatches"].append(f"A: theta1={thetas[0]} expect={expect_th1}")
        # (B) zero-reach exactly d/K (Thm-3 regime only)
        if thm3:
            cls_at_ell, _, _ = exact_n(env, ell)
            mid = (ell + s.c[1]) / 2
            cls_mid, _, _ = exact_n(env, mid)
            if cls_at_ell == "zero" and cls_mid == "pos":
                stats["B_ok"] += 1
            else:
                stats["B_bad"] += 1
                stats["mismatches"].append(
                    f"B: n(ell)={cls_at_ell} n(mid)={cls_mid}")
        # (C) inactivity <=> theta <= d/K (Thm-3 regime only)
        ncls = []
        for i in range(M):
            cls, lo, hi = exact_n(env, thetas[i])
            ncls.append(cls)
        if thm3:
            for i in range(M):
                inactive_exact = (ncls[i] == "zero")
                crit = thetas[i] <= ell
                if ncls[i] == "undetermined":
                    stats["C_undet"] += 1
                elif inactive_exact == crit:
                    stats["C_ok"] += 1
                else:
                    stats["C_bad"] += 1
                    stats["mismatches"].append(
                        f"C: i={i+1} ncls={ncls[i]} theta={float(thetas[i]):.6f} "
                        f"ell={float(ell):.6f}")
        # (D) l=2 pattern <=> record-at-2 characterization (Thm-3 regime only)
        if thm3 and all(c != "undetermined" for c in ncls):
            l2_pattern = (ncls[0] == "zero" and ncls[1] == "zero"
                          and all(c == "pos" for c in ncls[2:]))
            Y = s.Y
            rec2 = (Y[1] > Y[0] and all(Y[1] >= Y[i] for i in range(2, M))
                    and Y[1] >= 1 - ell)
            live_suffix = all(thetas[i] > ell for i in range(2, M))
            char = rec2 and live_suffix
            if l2_pattern:
                stats["l2_positive"] += 1
            if l2_pattern == char:
                stats["D_ok"] += 1
            else:
                stats["D_bad"] += 1
                stats["mismatches"].append(
                    f"D: pattern={l2_pattern} char={char} rec2={rec2} "
                    f"live={live_suffix} ncls={ncls} "
                    f"Y={[float(y) for y in Y]} thetas={[float(t) for t in thetas]} "
                    f"ell={float(ell):.6f}")
    return stats


def to_q(x):
    return Q(x).limit_denominator(10**10)


def verify_candidate(a_float, Y_float, K, label):
    a = [to_q(x) for x in a_float]
    Y = [to_q(x) for x in Y_float]
    out = {"label": label, "K": str(K), "K_float": float(K)}
    try:
        s = ck.ExactSeller.from_aY(a, Y)
    except Exception as e:
        out["error"] = f"infeasible after rationalization: {e}"
        return out
    env = ck.ExactCanonicalEnv(s, K)
    ell = s.d / K
    th = s.theta_at(Q(1))
    thetas = [t[0] for t in th]
    terms = []
    ncls = []
    for i in range(M):
        cls, lo, hi = exact_n(env, thetas[i])
        ncls.append(cls)
        coeff = s.q * s.a[i] * s.Y[i]
        terms.append(dict(i=i + 1, theta=str(thetas[i]), theta_float=float(thetas[i]),
                          n_class=cls, n_lo=str(lo), n_hi=str(hi),
                          coeff_float=float(coeff)))
    S_lo, S_hi, _ = env.score_interval(tol=TOL, max_splits=800)
    # Theorem-3 necessary conditions
    ntop_lo, ntop_hi = env.n_interval(s.c[-1], tol=TOL, max_splits=800)
    tau = K / (1 + K)
    out.update({
        "S_lo": str(S_lo), "S_hi": str(S_hi),
        "S_lo_float": float(S_lo), "S_hi_float": float(S_hi),
        "width_float": float(S_hi - S_lo),
        "ell": str(ell), "ell_float": float(ell), "d": str(s.d),
        "terms": terms, "ncls": ncls,
        "l2_pattern": (ncls[0] == "zero" and ncls[1] == "zero"
                       and all(c == "pos" for c in ncls[2:])),
        "thm3": {
            "c1_gt_ell": bool(s.c[1] > ell),
            "NK_c7_le_1": bool(ntop_hi <= K + 1),
            "f0_plus_M_lt_tau": bool(s.q + s.M < tau),
            "f7_lt_c7": bool(s.f[7] < s.c[7]),
            "f0_plus_M_float": float(s.q + s.M), "tau_float": float(tau),
            "ntop_hi_float": float(ntop_hi), "K_plus_1": float(K + 1),
        },
        "a_exact": [str(x) for x in a], "Y_exact": [str(x) for x in Y],
        "c_float": [float(x) for x in s.c], "f_float": [float(x) for x in s.f],
    })
    return out


def part2_candidates():
    res_path = HERE / "b1_results.json"
    if not res_path.exists():
        return {"error": "b1_results.json not found; run b1_search.py first"}
    data = json.loads(res_path.read_text())
    cands = []
    for c in data.get("stages", {}).get("polished", [])[:3]:
        cands.append((c["a"], c["Y"], f"polished_S={c['S']:.12f}"))
    for c in data.get("stages", {}).get("seeds", {}).get("top", [])[:2]:
        cands.append((c["a"], c["Y"], f"seed_S={c['S']:.12f}"))
    best = data.get("best_overall")
    if best:
        cands.append((best["a"], best["Y"], f"best_overall_S={best['S']:.12f}"))
    # dedup
    seen = set()
    uniq = []
    for a, Y, lab in cands:
        key = (tuple(round(x, 12) for x in a), tuple(round(x, 12) for x in Y))
        if key not in seen:
            seen.add(key)
            uniq.append((a, Y, lab))
    results = []
    Ks = [("K8_LO", K8_LO), ("K_4.57", Q(457, 100)), ("K_4.61", Q(461, 100)),
          ("K7_HI_minus", K7_HI - Q(1, 10**6))]
    for a, Y, lab in uniq[:4]:
        for kname, K in Ks:
            t0 = time.time()
            r = verify_candidate(a, Y, K, f"{lab}@{kname}")
            r["kname"] = kname
            r["sec"] = round(time.time() - t0, 2)
            results.append(r)
            print(f"[part2] {lab} @ {kname}: S in [{r.get('S_lo_float')}, "
                  f"{r.get('S_hi_float')}] l2={r.get('l2_pattern')} "
                  f"({r['sec']}s)", flush=True)
    return {"candidates": results}


def main():
    t0 = time.time()
    out = {}
    if "--candidates-only" not in sys.argv:
        print("[part1] exact characterization checks...", flush=True)
        out["part1_characterization"] = part1_characterization(
            n_samples=12 if "--quick" in sys.argv else 40)
        print(json.dumps({k: v for k, v in out["part1_characterization"].items()
                          if k != "mismatches"}, indent=1), flush=True)
        for m in out["part1_characterization"]["mismatches"][:10]:
            print("  MISMATCH:", m, flush=True)
    print("[part2] exact candidate verification...", flush=True)
    out["part2_candidates"] = part2_candidates()
    out["elapsed_sec"] = round(time.time() - t0, 1)
    (HERE / "b1_verify_results.json").write_text(json.dumps(out, indent=1))
    print(f"done in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
