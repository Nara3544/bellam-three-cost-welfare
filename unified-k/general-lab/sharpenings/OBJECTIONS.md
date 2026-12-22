# Objections and open proof obligations

Companion to [README.md](README.md). Each objection states the target,
the evidence, and what would resolve it.

## OB-1 — `maxsum` W-interval test: analytic direction proof incomplete (open)

**Target.** `general-lab/drop-uniform/verify_order_split_drop_uniform.cpp`
lines 234–237 (identical in `wave3/teamB_localization/verify_order_split.cpp`
lines 183–186 and `general-lab/drop-110/verify_order_split_drop_110.cpp`
lines 235–238), implementing ORDER_SPLIT lines 141–147:

```cpp
I mcoef=f*n+B*sl;
I wc=y*(1-f*n)-U1*mcoef;
I maxsum=mcoef*min(tail.h,T1.h)+wc*I(W.l,Wplus.h);
if((req1-y*nmax-maxsum).l>0)return true;
```

**Issue.** Soundness requires `maxsum.h ≥ G_t` where
`G_t = (fN+bp)_t·t_t + [y_t(1−f_tN_t) − U_t(fN+bp)_t]·W_t`. The naive
sufficient condition `mcoef.h ≥ (fN+bp)_t` is **false in general**:
`n = pos(1−du/V)` is a proved *lower* bound on `N = (1−d/V)₊`
(`du ≥ d`, cf. ../uniform-bounds/README.md §9), so `n.h ≥ N_t` does not
follow, and `sl` is an upper bound on `p` whose lower endpoint is
unconstrained. In exact free-atom sampling under precisely the verified
interval facts, `mcoef.h < (fN+bp)_t` occurs in ~68% of draws.

**Evidence that the test is nevertheless sound in practice.** Under
exactly the verified facts (and no others), `maxsum.h ≥ G_t` held in
**all ~1.4×10⁵ exact rational free-atom samples** — 4×10⁴ uniform draws
plus 10⁵ biased-regime draws (`b_t < V_t`, `du` loose up to `d_t+2`,
interval widths tightened to 10⁻³, `e_t` large, `Wplus.l` free up to
`Wplus.h`). The compensation is structural: the same `n` enters
`wc = y(1−f·n) − U1·mcoef` with opposite sign, so a deficit in
`mcoef.h` inflates `wc`; the shipped script (Part B) reproduces the
search with zero violations.

**Why this is still an objection.** (a) Free-atom sampling is not a
proof; the samples satisfy the verified facts but are not shown to be
reachable by the code's actual interval computations on feasible
configurations. (b) The naive sufficient condition being false means
any future edit to `n`, `sl`, or `wc` can silently break the
direction. (c) ../uniform-bounds/README.md §9's direction inventory
did not list this use of `n` (it lists only `+h*n` in (2) and
`−f*n*pos(…)` in (3)), so the gap was previously unexamined.

**Resolution.** Either (i) complete the analytic proof that
`maxsum.h ≥ G_t` follows from the verified facts — a sufficient
statement to prove is: for all interval values satisfying the verified
facts, `mcoef.h·X + maxcorner(wc·[W.l,Wplus.h]) ≥ G_t`, exploiting
that `wc` contains `−U1·mcoef` with the same `mcoef`; or (ii) replace
`mcoef`'s `f*n` by an upper bound on `fN` (e.g. `f.h*pos(1−dl/V.l)`
with `dl ≤ d`), making `mcoef.h ≥ (fN+bp)_t` hold by construction and
the direction trivial; or (iii) delete the test (line 221's ζ-grouped
predicate, proved sound in README §6.4, already covers the same
inequality through the other form of the identity).

## OB-2 — cited inputs outside lines 102–158 not re-derived (open, scoped)

**Target.** README §8 items 1–9.

**Evidence.** The derivations in README §3–§6 rest on: TAIL_MOTION (1);
`n̄ ≥ C/a`; the raw-recursion bound `ν ≥ 1−d/L`; FULL_ORDER §1 chamber
premises; the ORDER_ROWS flow `e=t−UW` and `W` rectangle; TOP_FLOOR's
multiplier estimate and flow `Σwv=xa`; DIAGONAL_TELESCOPING (14); and —
outside this review's line range entirely — the base equation (1)
(ORDER_SPLIT lines 33–47), the HYBRID_BOX §6 covariance loss (lines
20–33), and the gain corrections (lines 88–101) with their code sites
(`need`, `dl`, `loss`, `gg`, `gd`, `invB`; cpp lines 222–227). These
were direction-spot-checked only. This mirrors, and does not close,
original-split OBJECTIONS O5's general point that the analytic basis
rests partly on finite regressions.

**Resolution.** Independent re-derivation of the listed inputs, or a
machine-checked proof of the implemented tests against the stated
necessary conditions (O5's stated resolution).

## OB-3 — scope caveat: cap-conditional, not actual-odds (restated)

Per ../drop-uniform/README.md §5 and original-split OBJECTIONS O6: all
conclusions here are conditional on the odds cap `448146/100000`
upper-bounding the true attaining odds (valid for every `k ≥ 9`, not
`k = 8`), on the pinned witness data, on the inherited strict decrease
of `γ_k`, and on the chamber checkers. Nothing in this note identifies
actual attaining odds, and the cover's completeness is a separate
question from the soundness of the tests reviewed here.

## OB-4 — review-range boundary (informational)

Lines 3–101 of ORDER_SPLIT (setting, base (1), gain corrections) are
outside both this review (102–158) and ../uniform-bounds (49–85); lines
49–85 overlap neither completely. A contiguous analytic review of the
whole note remains outstanding; this note plus ../uniform-bounds cover
lines 49–158 with the gaps listed in README §8 and OB-1/OB-2.

## Resolution of OB-1

Use the two endpoint choices n′=n.l and p′=sl.h. The verified
directions give 0≤n′≤N and p′≥p≥0. For the true nonroot aggregate,
0≤e=t−UW≤yW. Set X=min(tail.h,T1.h)≥t. For the true values of
f, b, y, U, W the interval expression maxsum encloses the following
evaluation (the same endpoints may be chosen in both occurrences):

    (fn′+bp′)X + [y(1−fn′)−U(fn′+bp′)]W.

Subtract the true aggregate yW−fN(yW−e)+bp e. The difference equals

    (fn′+bp′)(X−t) + f(N−n′)(yW−e) + b(p′−p)e ≥ 0.

All factors are nonnegative since f,b≥0 and yW−e=Σwα≥0. Consequently
maxsum.h bounds the true aggregate from above. This repairs the
analytic direction argument with the existing C++ and existing replay.
The other proof obligations listed above retain their own scope.
