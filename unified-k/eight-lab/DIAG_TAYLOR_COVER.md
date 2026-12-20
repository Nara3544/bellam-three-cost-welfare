# DIAG_TAYLOR_COVER — moving-box coverage of the ray sector to the §2.2 probe

**Status: FINITE CERTIFIED COLLECTION — the closed ray sector from the
radius-1/550 box to the DIAG_BRIDGE §2.2 mixed-direction probe is covered by
4 (resp. 5) exactly verified boxes, each certified at Taylor order 2 with the
exact DAG checker of `diag_taylor_dag.py` plus new cube-aware sufficient sign
tests.  No full-annulus, off-ray, or beyond-probe claim is made.**

**Scope.** `unified-k/eight-lab/` only.  Writes `DIAG_TAYLOR_COVER.md` and
`diag_taylor_cover*`.  No git, no delegation, single core, standard library
only, peak RSS 34 MiB (verify run).  Target: diagonal-family milestone at
odds `K* = 204903/45097`, welfare `819612/1000000`.  Does not duplicate the
Bernstein stream (`BERNSTEIN_AXIS.md`, `tangent_stream.py`) or boundary
deletion work.

---

## 1. Rigorous sector specification

All coordinates are polynomial coordinates `(a_1..a_7, s)` with `x = 1 − s`;
the §2.2 probe is published in `(a, x)` and is converted by `s = 1 − x`.
Everything below is exact `Fraction` arithmetic.

```
c      = rounded CENTER = (119/2500, 299/5000, 173/2500, 761/10000,
                            813/10000, 429/5000, 449/5000, 833/10000)
P      = (4628405, 5774758, 6655780, 7304271, 7801693, 8212345,
          11112145, 10^8 − 91693281) / 10^8          (probe, (a,s) form)
Delta  = P − c
gamma(t) = c + t·Delta,  t ∈ [0,1]
B0     = {u : |u_i − c_i| ≤ 1/550 ∀i}   — certified by diag_taylor_dag.py
                                          --order 5 (DIAG_TAYLOR_DAG.md)
t_exit = (1/550)/max_i|Delta_i| = 400000/4690719 ≈ 0.0852747734
S      = { gamma(t) : t ∈ [t_exit, 1] }  — the sector under study
```

`max_i|Delta_i| = 426429/20000000 ≈ 0.0213215 > 1/50` (the a_7 coordinate;
the probe lies outside radius 1/50, matching DIAG_BRIDGE §2.2).  `B0`
contains `gamma([0, t_exit])` exactly, since `t·|Delta_i| ≤ t_exit·max|Delta|
= 1/550` for `t ≤ t_exit` (re-verified in the replay script).

## 2. Method

**One fixed tangent model.**  `N = Q·(1−F+cut2_tan)` is built once with the
cap-20 anchors at `c` (the same model as DIAG_TAYLOR_DAG).  Fixed anchors are
safe on this sector: the exact pointwise replay (`diag_taylor_cover_pilot1.py`)
measures tangent error ≤ 2.8e-8 at every sampled ray point while the tangent
residual margin is ≥ 1.15e-5 there (table in §5).  Per DIAG_TANGENT_CUT2 §2,
on the whole open cube `Q > 0`, `E_ij = D_j + W_j·H_ij > D_j > 0`,
`A_ij ≥ 0`, and `cut2_tan ≤ cut2 ≤ F − S_raw`, so for any box strictly inside
the open cube, `N > 0` on the box implies `B_ret − K*·L_ret > 0` on the box,
i.e. diagonal welfare `> K*/(1+K*) = 819612/1000000` there.  No per-box
anchors were needed; the per-box alternative was implemented and measured in
pilot 1 (exact anchors change the pointwise residual by ≤ 2.8e-8 here).

**Moving anisotropic boxes.**  Box `k` is centered exactly on the ray at
`gamma(t_k)` with radii `r_i = rho·|Delta_i| + eps`.  It claims the parameter
interval `[t_k − rho, t_k + rho]` (capped at 1) and leaves uniform tube
thickness `eps` in every coordinate.  Containment of the claimed interval is
re-verified exactly per box (`covered_interval`), as is box-interior
containment in `(0,1)^8`.

**Certification.**  The exact Taylor DAG expansion of `diag_taylor_dag.py`
(`evaluate_dag`, imported unchanged) is computed at order 2 first, around the
box center with the box radii, using all 8 coordinates.  On the unit
`u`-cube the order-2 truncation is `q(u) = c0 + g·u + ½uᵀhu` and the exact
uniform remainder bound `err` satisfies `|N − q| ≤ err` on the cube
(DIAG_TAYLOR_DAG.md; spot-checked at 3 patterns per box).  Four cube-aware
sufficient sign tests lower-bound `min q` over the cube; the certified floor
is `max(applicable tests) − err`:

| test | bound on `min_{|u|≤1} q` | needs |
|---|---|---|
| (a) crude | `c0 − Σ|g_i| − ½Σ_ij|h_ij|` | nothing |
| (b) DD-relaxation | `c0 + Σ_i min_{|u_i|≤1}(g_i u_i + ½d_i u_i²)`, `d_i = h_ii − Σ_{j≠i}|h_ij|` | nothing |
| (c) PD-linear | `c0 − Σ|g_i|` | `h` PD |
| (d) R^8 exact | `c0 − ½gᵀh⁻¹g` | `h` PD |

Proofs (all exact): (a) `g·u ≥ −Σ|g_i|` and `½uᵀhu ≥ −½Σ|h_ij|` on the cube.
(b) `h_ij u_i u_j ≥ −|h_ij|(u_i²+u_j²)/2` gives `½uᵀhu ≥ ½Σ_i d_i u_i²`, then
each 1-D quadratic is minimized on `[−1,1]` in closed form (vertex if
`d_i>0, |g_i|≤d_i`; else an endpoint).  (c) PD `h` gives `½uᵀhu ≥ 0`.  (d) is
the unconstrained minimum, computed by the original `completed_square`.
The max of valid lower bounds is valid.  Test (d) is regression-asserted
equal to `completed_square(h,g,c0)` per box, and the full original
`quadratic_floor` at order 2 (all 256 orthants share one Hessian there) is
re-run in the replay script and equals (d) − err exactly.  If order 2 fails,
orders 3–5 fall back to the original structured orthant-debit machinery
(an instrumented mirror of `quadratic_floor`, cross-checked against it,
classifying failures as `remainder` / `quad_nonpos` / `pd_fail`); no march
box needed the fallback.

**Why new tests were needed.**  At order 2 the original checker minimizes `q`
over all of `R^8`; that minimum equals `c0 − ½∇NᵀH⁻¹∇N` (the Newton
decrement), which is *radius-independent* and goes strongly negative along
this ray (recorded failure table, `rho=1/10`: test (d) = −5.75e-9, −8.75e-8,
−7.66e-7 at t = 0.25, 0.5, 0.75), because the unconstrained minimizer leaves
the cube.  The cube-aware tests (b),(c) remain positive there.  Beyond
`t ≈ 0.9103` the base Hessian loses PD (radius-independent), the original
order-2 path raises `ArithmeticError` at *any* radius, and the PD-free test
(b) still certifies.

## 3. Certified collections

March policy: from `t_cur = t_exit − 1/100`, try `rho ∈ {1/5, 3/20, 1/10,
1/15, 1/20, 1/30, 1/50, 1/100}` (descending) at order 2; place the first
certifying box, advance `t_cur` to its claimed high end, repeat until
`t_cur ≥ 1`.  All floors below are exact rationals (full values in
`diag_taylor_cover_results.json`); displays are rounded.

### Run A — thin tube, `eps = 2^-20 ≈ 9.54e-7` (4 boxes)

| # | `t_k` | `rho` | claimed interval | floor (N units) | best test |
|---|---:|---:|---|---:|---|
| 1 | 0.1253 | 1/20 | [0.075275, 0.175275] | +2.135e-9 | (b) |
| 2 | 0.2753 | 1/10 | [0.175275, 0.375275] | +1.083e-8 | (c) |
| 3 | 0.5753 | 1/5 | [0.375275, 0.775275] | +3.881e-8 | (c) |
| 4 | 0.9753 | 1/5 | [0.775275, 1] | +4.036e-7 | (b) (PD fails here) |

### Run B — thick tube, `eps = 1/10000` (5 boxes)

| # | `t_k` | `rho` | claimed interval | floor (N units) | best test |
|---|---:|---:|---|---:|---|
| 1 | 0.1086 | 1/30 | [0.075275, 0.141941] | +1.996e-9 | (c) |
| 2 | 0.2086 | 1/15 | [0.141941, 0.275275] | +6.785e-9 | (c) |
| 3 | 0.4253 | 3/20 | [0.275275, 0.575275] | +9.607e-9 | (c) |
| 4 | 0.7753 | 1/5 | [0.575275, 0.975275] | +1.708e-7 | (c) |
| 5 | 1.0000 | 1/5 | [0.975275, 1] | +3.776e-7 | (b) (PD fails here) |

**Coverage (exact, re-verified by replay).**  In both runs the claimed
intervals chain from `t_exit − 1/100 = 35309281/469071900` to `1` with
touching closed endpoints, and `B0` covers `[0, t_exit]`.  Hence

```
B0 ∪ (run boxes)  ⊇  gamma([0, 1])      — the whole CENTER→probe segment,
B0 ∪ (run boxes)  ⊇  S = gamma([t_exit, 1]).
```

**Tube claim (exact).**  Each box contains the sup-norm ball of radius
`thickness_k = min_i (r_i − dev_i)` around every point of its claimed
sub-segment (`dev_i` = max endpoint deviation, recomputed exactly).  Run A:
`thickness_k = 2^-20` for all 4 boxes.  Run B: `1/10000` for boxes 1–4 and
`≈1.41e-4` for box 5.  Therefore the run-B union contains the closed
sup-norm `1/10000`-tube around `S`, and the run-A union the `2^-20`-tube.
Nothing beyond these tubes is claimed.

**Per-box gates (all re-verified in replay).**  Box inside `(0,1)^8`;
`Q`-interval lower bound > 0 on the box (recorded per box, 6.1e-4…8.1e-4);
`N(center) = Q(center)·residual(center)` identity replay against
`tangent_eval`; exact `N ≥ floor` at the center, 16 axis points at 0.9·radii,
and 200 deterministic pseudo-random exact interior points per box.

**Milestone consequence.**  On every listed box, `N > 0` with `Q > 0` gives
`1−F+cut2_tan > 0`, and the global open-cube chain of DIAG_TANGENT_CUT2 §2
gives `B_ret − K*·L_ret > 0`, i.e. diagonal welfare strictly above
`819612/1000000` on each box — hence on the segment `gamma([0,1])` (with
`B0`'s existing order-5 certificate) and on the verified tubes around `S`.

## 4. Comparison with the original checker on the same boxes

Order-2 floor of the original `quadratic_floor` (R^8 minimization) vs the new
cube-aware floor, from the independent replay:

| box (run A / run B) | original floor | new floor |
|---|---:|---:|
| A1 / B1 | +8.46e-11 / +4.66e-12 | +2.13e-9 / +2.00e-9 |
| A2 / B2 | −9.93e-9 / −4.40e-9 | +1.08e-8 / +6.79e-9 |
| A3 / B3 | −1.76e-7 / −5.47e-8 | +3.88e-8 / +9.61e-9 |
| A4 / B4 | raises (not PD) / −1.02e-6 | +4.04e-7 / +1.71e-7 |
| B5 | raises (not PD) | +3.78e-7 |

The original order-2 path certifies only 2 of the 9 boxes (barely); the
cube-aware tests certify all 9.  This is a measured statement about these
boxes only, not a claim that the original method fails everywhere.

## 5. Diagnostics: remainder failure vs Hessian-sign failure

**PD-loss location (exact bisection, 40 iterations).**  The order-2 base
Hessian `D_r H D_r` (PD iff `H` PD, radius-independent) is positive definite
for `t ≤ 20018362260279/21990232555520 ≈ 0.9103297206947445` and not PD for
`t ≥ 500459056507/549755813888 ≈ 0.91032972069479` along this ray.  Beyond it
the original order-2 path raises at any radius; tests (a),(b) are unaffected.

**Failure table at a standard box (`rho = 1/10`, `eps = 2^-20`).**

| `t` | order 2 | order 3 | order 4 | order 5 |
|---|---|---|---|---|
| `t_exit` | **remainder**: best test (d) +7.78e-10 < err 1.59e-9 → floor −8.10e-10 | **sign**: quad −5.13e-11, err 1.4e-11 | **sign**: quad −5.99e-11, err 8.7e-14 | **sign**: quad −6.00e-11, err 3.6e-16 |
| 0.25 | pass +2.98e-9 | — | — | — |
| 0.5 | pass +1.36e-7 | — | — | — |
| 0.75 | pass +3.76e-7 | — | — | — |
| 1.0 | pass +6.98e-7 (tests a,b; PD failed) | — | — | — |

At `t_exit` with `rho=1/10` the two failure modes separate cleanly: order 2
fails purely by **remainder** (its best sign test is positive but smaller
than the exact remainder bound), while orders 3–5 fail purely by **sign**
(the debited quadratic minimum is ≈ −6.0e-11 with the remainder down to
3.6e-16 at order 5; no orthant PD-fails).  Neither is a counterexample — the
pointwise tangent residual at `t_exit` is +1.15e-5 — and the march resolves
the spot by shrinking to `rho = 1/20` (floor +2.13e-9).  No unresolved sector
remains on `S`.

**Fixed-tangent safety (exact pointwise replay along the ray).**

| `t` | tan residual (fixed anchors) | tangent error | cut2 residual | true residual |
|---:|---:|---:|---:|---:|
| `t_exit` | +1.148e-5 | 2.27e-8 | +1.151e-5 | +1.282e-5 |
| 0.25 | +9.027e-5 | 2.21e-8 | +9.029e-5 | +9.160e-5 |
| 0.5 | +3.594e-4 | 2.25e-8 | +3.594e-4 | +3.607e-4 |
| 0.75 | +8.107e-4 | 2.45e-8 | +8.108e-4 | +8.121e-4 |
| 1.0 | +1.447e-3 | 2.80e-8 | +1.447e-3 | +1.448e-3 |

The fixed cap-20 tangent error stays ≤ 2.8e-8, three orders below the
smallest margin, so one model serves all boxes; per-box exact anchors would
change these residuals by at most the same 2.8e-8.

## 6. Non-claims

1. **No full-annulus claim.**  Only the one-dimensional ray sector `S`
   (plus the exactly verified `eps`-tubes around it) is covered.  No cone,
   no other direction, no full shell between radii 1/550 and the probe.
2. **Nothing beyond the probe.**  Boxes may extend past `t = 1` (recorded
   `exact_hi`), but no claim is made for `t > 1` beyond what the boxes
   themselves certify.
3. **No boundary/face claims.**  All boxes are strictly inside `(0,1)^8`;
   faces `s=0`, `a_i∈{0,1}` remain separate questions (DIAG_BRIDGE §6.3).
4. **No global milestone.**  The rest of the cube outside `B0` and the
   listed boxes/tubes remains open at `K*`.
5. **Empirical sampling is validation, not proof.**  The proofs are the
   exact floors, the exact containment/chain checks, and the global
   open-cube inequality chain; the 200-point per-box sampling only
   sanity-checks the new tests.
6. **New tests (a)–(c) are sufficient bounds proved in §2**, regression-
   checked against the original `completed_square`/`quadratic_floor` code
   path on every box; they are not a replacement for the orthant-debit
   machinery at orders ≥ 3, which remains the fallback and is unchanged.

## 7. Reproduction and files

```sh
cd unified-k/eight-lab
python3 -B diag_taylor_cover_pilot1.py    # pointwise ray landscape (0.8 s)
python3 -B diag_taylor_cover.py           # march + diagnostics (244 s)
python3 -B diag_taylor_cover_verify.py    # independent replay (373 s)
```

`diag_taylor_cover_pilot2.py` is the exploratory box-landscape scan that
guided the design (instrumented floor mirror, cheap pre-filter); its full
scan was trimmed for budget and only a partial record
(`diag_taylor_cover_pilot2.log`) is kept — the authoritative landscape is
the failure table recorded by `diag_taylor_cover.py` itself.

Peak RSS 35,684,352 bytes (verify), single core, standard library only,
assertions enabled.  All verdicts are exact `Fraction` assertions.

| file | role |
|---|---|
| `DIAG_TAYLOR_COVER.md` | this note |
| `diag_taylor_cover.py` | sector spec, cube-aware tests, march, diagnostics |
| `diag_taylor_cover_verify.py` | independent replay of the recorded certificate |
| `diag_taylor_cover_pilot1.py` / `.json` | pointwise residual landscape on the ray |
| `diag_taylor_cover_pilot2.py` / `.log` | exploratory box scan (partial record) |
| `diag_taylor_cover_results.json` | exact boxes, floors, claims, chains, diagnostics |
| `diag_taylor_cover_run.log`, `diag_taylor_cover_verify.log` | execution records |
