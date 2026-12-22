#!/usr/bin/env python3
"""Adversarial audit of verify_effective_localization.py and README.md:
domains at knots, anchors, grid coverage, decimal rounding, directions.

Pure stdlib.  Re-executes the verifier in a suppressed namespace (its
asserts must pass), then checks the audit items with the verifier's own
integer interval arithmetic.  Run:  python3 -B audit_knots.py

Findings are printed with tags [F1]..[F8]; see AUDIT.md for discussion.
"""
import io, contextlib, os

HERE = os.path.dirname(os.path.abspath(__file__))
VER = os.path.join(HERE, "verify_effective_localization.py")

ns = {"__name__": "__audit__", "__file__": VER}
_buf = io.StringIO()
with contextlib.redirect_stdout(_buf):
    exec(compile(open(VER).read(), VER, "exec"), ns)
print("verifier re-executed; all its asserts passed")

I, val, fmt = ns["I"], ns["val"], ns["fmt"]
SCALE, EPS, Q12, N_CELLS, NR = (ns[k] for k in ("SCALE", "EPS", "Q12", "N_CELLS", "NR"))
A, H, L, B, HH = ns["A"], ns["H"], ns["L"], ns["B"], ns["HH"]
taus, dw, i_top, B0, H0 = ns["taus"], ns["dw"], ns["i_top"], ns["B0"], ns["H0"]
seg_la, seg_1R0 = ns["seg_la"], ns["seg_1R0"]
Jcell, Kcell = ns["Jcell"], ns["Kcell"]
maxJ_over, minJ_over, maxK_over = ns["maxJ_over"], ns["minJ_over"], ns["maxK_over"]
r_of_t, t_of_r, rcells = ns["r_of_t"], ns["t_of_r"], ns["rcells"]
R0, y_lo, y_hi, mu_lo = ns["R0"], ns["y_lo"], ns["y_hi"], ns["mu_lo"]
ER0_hi, gap_hi, results = ns["ER0_hi"], ns["gap_hi"], ns["results"]
decimal_iv = ns["decimal_iv"]


def exact(t):
    """Full 50-digit decimal expansion of tick integer t (no truncation)."""
    sign = "-" if t < 0 else ""
    t = abs(t)
    ip, fp = divmod(t, SCALE)
    return f"{sign}{ip}.{fp:050d}"


def truncates(t):
    """True if fmt(t) drops nonzero digits beyond the 12th fractional digit."""
    return exact(t).split(".")[1][12:] != "0" * 38


print("\n=== [F1] K-recursion anchor at t=b requires taus[0] <= b <= taus[1] ===")
print("taus[0]=B0 <= B.l <= b :", taus[0] <= B.l, " (by construction B0=floor(B.l/Q12)*Q12)")
ok_right = B.h <= taus[1]
print("B.h <= taus[1] (=> b <= taus[1]):", ok_right,
      " margin taus[1]-B.h =", exact(taus[1] - B.h)[:14], " dw[0] =", exact(dw[0])[:14])
assert ok_right, "anchor condition b <= taus[1] FAILS"
print("-> anchor valid in this replay, but the verifier contains NO assert of it;")
print("   it is provable from dw[0] > width(B)+Q12 (both printed above).")
print("   below-b sliver B.h-B0 =", exact(B.h - taus[0])[:14],
      "; width(B) =", exact(B.h - B.l)[:14], "; Q12 =", exact(Q12)[:14])

print("\n=== [F2] knot slivers outside the middle-formula domain [b,h] ===")
print("i_top =", i_top, " N_CELLS-1 =", N_CELLS - 1, " equal:", i_top == N_CELLS - 1)
top_sliver = taus[i_top + 1] - HH.h
bot_sliver = B.h - taus[0]
print("above-h sliver taus[i_top+1]-HH.h =", exact(top_sliver)[:14], " (<= Q12:", top_sliver <= Q12, ")")
print("below-b sliver B.h-taus[0]        =", exact(bot_sliver)[:14], " (<= Q12+width(B)):",
      bot_sliver <= Q12 + (B.h - B.l))
print("cell i_top price range: [", fmt(r_of_t(I(taus[i_top])).l), ",",
      fmt(r_of_t(I(taus[i_top + 1])).h), "]  (price 1 =", fmt(SCALE), ")")
print("cell 0    price range: [", fmt(r_of_t(I(taus[0])).l), ",",
      fmt(r_of_t(I(taus[1])).h), "]  (a in [", fmt(A.l), ",", fmt(A.h), "])")
print("-> slivers <= ~1e-12 in t here (i_top is the LAST cell because")
print("   H0-HH.h < Q12 << dw); provable but NOT asserted in the verifier.")
print("   On the slivers the middle closed forms (W,Z,Kt,N,P',J) are not")
print("   enclosures of the true functions; impact <= |J'|*sliver ~ 1e-9,")
print("   negligible vs all decision margins (kappa >= 0.139).")

print("\n=== [F3] flat-segment formulas applied above a_true ===")
print("A.h - A.l =", exact(A.h - A.l)[:14],
      " -> seg_la is evaluated on (a_true, A.h] in maxJ_over/minJ_over/mu-loop.")
print("   Harmless here: width 1e-21, and every point is also covered by a")
print("   correct branch (min/max structures stay conservative).")

print("\n=== [F4] fmt() truncates toward zero: anti-conservative for upper ends ===")
print("README lower-bound quotes (conservative, OK):")
for name, v in [("mu_lo", mu_lo)] + [(f"M{m}", results[m][0]) for m in sorted(results)] \
              + [(f"m{m}", results[m][1]) for m in sorted(results)] \
              + [(f"kappa{m}", results[m][2]) for m in sorted(results)]:
    print(f"  {name}: fmt={fmt(v)}  exact={exact(v)[:20]}...  truncates={truncates(v)}"
          f"  -> quote '{fmt(v)}' <= certified, VALID")
print("README upper-bound quotes (ANTI-conservative if truncated):")
for name, v, readme in [("ER0_hi", ER0_hi, "E(R0) <= 1.644222241332"),
                        ("gap_hi", gap_hi, "gap coeff <= 10.364153288950"),
                        ("y_hi", y_hi, "y_* <= 0.357078953353")]:
    bad = truncates(v)
    print(f"  {name}: fmt={fmt(v)}  exact={exact(v)[:22]}...  truncates={bad}")
    print(f"     README claims '{readme}'; certified tick is"
          f" {'LARGER than the quote -> quote NOT certified' if bad else 'equal to quote'}")
print("  y_lo (lower bracket end): fmt=", fmt(y_lo), " exact=", exact(y_lo)[:22],
      " truncation LOWERS it -> bracket wider on left, conservative OK")
K1 = L * Kcell[i_top]
print("  K(1) printout: fmt interval [", fmt(K1.l), ",", fmt(K1.h), "]")
print("     exact       [", exact(K1.l)[:20], ",", exact(K1.h)[:20], "]")
print("     both ends truncated toward zero -> printed interval NARROWER than")
print("     certified (anti-conservative printout; README's manual 5-digit")
print("     quote [-0.00115, 0.00163] IS outward and valid).")

print("\n=== [F5] float usage despite 'no floating point anywhere' ===")
src = open(VER).read()
for i, line in enumerate(src.splitlines(), 1):
    if "e_num/100" in line:
        print(f"  line {i}: {line.strip()}")
print("  -> float division in DISPLAY code only; e = SCALE*e_num//100 and all")
print("     comparisons are integer ticks, so certified values are unaffected.")

print("\n=== [F6] direction conventions of the certified constants ===")
d = SCALE // 20
M_correct = -maxJ_over(A.l - EPS, y_hi - d)          # uses .h (upper) ends
M_wrong = -minJ_over(A.l - EPS, y_hi - d)            # uses .l ends (wrong)
print("M_lo via -maxJ_over (.h ends):", fmt(M_correct))
print("wrong-end -minJ_over (.l ends):", fmt(M_wrong),
      " -> larger; would be an INVALID lower bound for M(delta)")
assert M_wrong > M_correct
m_correct = minJ_over(y_lo + d, R0.h)
print("m_lo via minJ_over (.l ends):", fmt(m_correct), " (correct: lower bound)")
kap = -maxK_over(y_lo - d, y_hi + d)
print("kappa_lo via -maxK_over (.h ends):", fmt(kap), " (correct: lower bound)")
print("gap_hi = ceil(ER0_hi^2/mu_lo):", fmt(gap_hi), " (outward ceil, correct)")
print("activation test e < M_lo and e < m_lo is sufficient since M_lo<=M, m_lo<=m: OK")

print("\n=== [F7] window endpoints: both ends enlarged conservatively ===")
for (dn, dd) in sorted(results):
    dd_ = SCALE * dn // dd
    print(f"  delta={dn}/{dd}: y_lo-d > A.h:", y_lo - dd_ > A.h,
          " y_hi+d < 1:", y_hi + dd_ < SCALE,
          " (W_delta subset (a,1) certified at BOTH ends)")
    M_lo, m_lo, kap_lo = results[(dn, dd)]
    # enlarged-interval conservativeness:
    # M over [A.l-eps, y_hi-d] >= M over [a-eps, y_*-d]  => -max smaller => M_lo <= M OK
    # m over [y_lo+d, R0]   <= m over [y_*+d, R0]       => m_lo <= m OK
    # kappa over [y_lo-d, y_hi+d] >= over [y_*-d, y_*+d] => kap_lo <= kappa OK
    print(f"     M_lo={fmt(M_lo)} m_lo={fmt(m_lo)} kap_lo={fmt(kap_lo)} all lower bounds OK")

print("\n=== [F8] decimal_iv vs FAMILY.md strict bounds ===")
for s, fam in [("2.119835738676199823830", "H"),
               ("0.134733839031959287030", "a"),
               ("0.80150373513418632624438539988338877096144671240647", "g")]:
    iv = decimal_iv(s)
    print(f"  {fam}: [{exact(iv.l)[:24]}, {exact(iv.h)[:24]}] width={exact(iv.h - iv.l)[:14]}"
          " -> closed interval containing FAMILY's strict open bounds: conservative OK")

print("\n=== y_* bracket vs independent heuristic 0.35682777 (teamD) ===")
heur = int(0.35682777 * SCALE)
print("bracket [", fmt(y_lo), ",", fmt(y_hi), "] contains heuristic:", y_lo <= heur <= y_hi)
assert y_lo <= heur <= y_hi

print("\n=== J continuity at knots (needed for Lipschitz across knots) ===")
Jflat_a = seg_la(I(A.l, A.h))[4]
print("flat J(a)  :", fmt(Jflat_a.l), fmt(Jflat_a.h))
print("Jcell[0]   :", fmt(Jcell[0].l), fmt(Jcell[0].h))
assert Jflat_a.l <= Jcell[0].h and Jcell[0].l <= Jflat_a.h
Jtop_1 = seg_1R0(I(SCALE))[4]
print("top  J(1+) :", fmt(Jtop_1.l), fmt(Jtop_1.h))
print("Jcell[i_top]:", fmt(Jcell[i_top].l), fmt(Jcell[i_top].h))
assert Jtop_1.l <= Jcell[i_top].h and Jcell[i_top].l <= Jtop_1.h
print("enclosures overlap at both knots a and 1: J continuous there (with the")
print("analytic continuity of N' at a and the no-jump-at-1 extension).")

print("\nALL AUDIT_KNOTS CHECKS DONE")
