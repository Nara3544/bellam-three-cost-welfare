# Independent review of FINITE_HAZARD

## Verdict

**No blocking finding.** The three uses of the AM-GM hazard bound in [DENSITY_PRICE.md:67-83](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DENSITY_PRICE.md:67) are correctly implemented in [finite_hazard.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/finite_hazard.py) and correctly wired into [verify_139.py:26](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_139.py:26). All rounding directions are conservative for the intended bound direction in both the Python and C++ paths. I traced the full transformation chain (strengthen → normalize → finite → tighten) and confirmed the generated code matches the document's claims. I have four nonblocking objections below.

## Nonblocking objections

1. **The `t=logone(c1-U)` pattern is a substring of `budget=logone(c1-U)`.** [finite_hazard.py:17](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/finite_hazard.py:17) calls `sub('t=logone(c1-U)','t=haz')`, which asserts `source.count(old)==1`. This assertion passes only because the budget replacement at line 15 runs first and eliminates the `budget=logone(c1-U)` occurrence (which also contains `t=logone(c1-U)` as a suffix). The order is correct as written, but the code is fragile: swapping the two `sub` calls would cause an assertion failure rather than a wrong result. A more robust pattern (e.g. `'
        t=logone(c1-U)'` with leading whitespace) would remove the ordering dependency.

2. **The `logone(c1-U) ≥ log C` dependency is external to `finite_hazard.py`.** The AM-GM bound `Σ a_i ≤ N(1−exp(−t/N))` requires `t ≥ log C`. The code uses `lg=logone(c1-U)` as `t`, which is valid only if `c1/U ≥ C`. This inequality depends on how `c1` is computed from `S`, `B`, `p`, `l` in the surrounding proof context (see [tangent_cut.py:8](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/tangent_cut.py:8) and the `finite()` modifications in [verify_mean_gap.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_mean_gap.py)). It is stated in [DENSITY_PRICE.md:69](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DENSITY_PRICE.md:69) but not verified within `finite_hazard.py` itself. This is an accepted external dependency, not a flaw, but reviewers should be aware the correctness of `tighten()` cannot be established in isolation.

3. **"Three uses" slightly undercounts the downstream consumers.** [DENSITY_PRICE.md:79](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DENSITY_PRICE.md:79) names three uses (HARMONIC before debit, HARMONIC full first level, SECOND_LAYER). In the generated code, `budget=haz-dd(debit,P)` feeds four consumers (the boost-block comparison `18*trial<=13*budget`, `if budget<=j:return`, and two `mass=` calculations), and `t=haz` feeds four consumers (`if t<=j0:return`, `w=dd(md(t,j0),t-j0)`, `slack=max(0,t-dd(...))`, and transitively the `bonus` calculation via `w`). All of these additional uses also require only an upper bound on Σ a_i, so the document's claim is correct in spirit, but the count is approximate.

4. **The Python `up` helper lacks the domain guards present on `md`/`mu`/`dd`/`du`.** In [startup_independent.py:8](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/global/startup_independent.py:8), `def up(x,y):return (x+y-1)//y` has no `assert x>=0` guard, unlike its siblings at lines 9-12. The `tighten()` cap calls `up(mu(mu(lg,lg),lg),122694)`; since `lg=logone(c1-U) ≥ 0` always (the `logone` dyadic reduction requires `l ≥ 0`), the argument is nonnegative and the ceiling division is correct. But a future edit that could make `lg` negative would silently produce a wrong bound rather than an assertion failure. The C++ `cu` at [startup_check.cpp:23](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/global/startup_check.cpp:23) does have `require(x>=0 && n>0)`.

## Findings and supporting checks

### The AM-GM cap formula and its rounding

The document states the bound `Σ a_i ≤ t − t²/(2N) + t³/(6N²)` with `N=143`, and instructs: "Round the subtracted square down and the cubic up." [finite_hazard.py:13](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/finite_hazard.py:13) generates:

- Python: `haz=lg-md(lg,lg)//286+up(mu(mu(lg,lg),lg),122694)`
- C++: `I haz=lg-md(lg,lg)/286+cu(mu(mu(lg,lg),lg),122694);`

I verified each rounding direction against the fixed-point helpers in [startup_independent.py:8-12](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/global/startup_independent.py:8) and [startup_check.cpp:20-23](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/continuous/global/startup_check.cpp:20):

- **Square term (subtracted):** `md(lg,lg)` rounds down (`x*y//U`), then `//286` (Python) or `/286` (C++) rounds down again. Subtracting a smaller value makes `haz` larger — conservative for an upper bound on Σ a_i. Matches "round the subtracted square down."
- **Cubic term (added):** `mu(mu(lg,lg),lg)` rounds up at both levels (`mu` is ceiling multiply), then `up`/`cu` is ceiling division. Adding a larger value makes `haz` larger — conservative for an upper bound. Matches "round the cubic up."
- **Denominators:** `2*n = 286` and `6*n*n = 6·143² = 122694`, matching `t²/(2N)` and `t³/(6N²)` for `N=143`. The `n=143` argument is passed at [verify_139.py:26](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_139.py:26).

The function `f(t) = t − t²/(2N) + t³/(6N²)` has derivative `f'(t) = 1 − t/N + t²/(2N²) = ½((1−t/N)² + 1) > 0` for all real `t`, so `f` is strictly increasing. Using `lg ≥ log C` (an upper bound) in place of `t = log C` therefore gives `f(lg) ≥ f(log C)`, and the rounding only increases the result further. The cap is a valid upper bound on `U·f(log C)`, which itself upper-bounds `U·Σ a_i` by the AM-GM and Taylor arguments in [DENSITY_PRICE.md:69-75](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DENSITY_PRICE.md:69).

### The three uses in the generated code

I traced the full chain — raw [tangent_cut.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/tangent_cut.py) template → `strengthen()` ([interior_tangent.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/interior_tangent.py)) → `normalize()` ([adaptive_bins.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/adaptive_bins.py), which changes `dd(debit,U-h0)` to `dd(debit,P)`) → `finite()` (from [verify_mean_gap.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_mean_gap.py), patched by [verify_139.py:6](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_139.py:6) to use `286` instead of `452` and `143` instead of `226`) → `tighten()` ([finite_hazard.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/finite_hazard.py)). The `extend()` step ([narrow_bins.py](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/narrow_bins.py)) only modifies the `lam`/boost block and does not interact with any pattern `tighten()` targets.

**Use 1 — HARMONIC before the unused-gain debit.** The generated Python code has `budget=haz-dd(debit,P)` (line 19 of the generated output), replacing the pre-tighten `budget=logone(c1-U)-md(z,z)//286-dd(debit,P)`. This `budget` feeds `if budget<=j:return` and `mass=dd(R0+md(B,dd(md(budget,j),budget-j)),B-R0)`. The rejection `budget<=j` is sound because `budget ≥ Σa_i − debit` and `j ≤ J` (lower bound); if `budget ≤ j` then `Σa_i − debit ≤ J`, making the HARMONIC denominator nonpositive. Only the upper-bound property of `haz` is needed.

**Use 2 — HARMONIC for the full first level.** The generated code has `t=haz` (Python line 44, C++ line 44), replacing `t=logone(c1-U)`. This `t` feeds `if t<=j0:return` (Python line 50, C++ line 49). Same reasoning: `t ≥ Σa_i` and `j0 ≤ J`; if `t ≤ j0` then `Σa_i ≤ J`, denominator nonpositive, rejection sound. Only the upper-bound property is needed.

**Use 3 — SECOND_LAYER for Σ_live(a_i−z_i/A).** The generated code computes `w=dd(md(t,j0),t-j0)` (Python line 51, C++ line 50) with `t=haz`. This approximates `aJ/(a−J)` where `a` is the upper bound `haz` and `J` is the lower bound `j0`. The function `g(a,J) = aJ/(a−J)` decreases in `a` and increases in `J`, so using upper `a` and lower `J` gives a lower bound on `g`. Since `w` is subtracted in `E=mu(P,K)-l-mass-md(x,w)` (Python line 69, C++ line 67), a lower bound on `w` gives an upper bound on `E`; if `E ≤ 0` the true energy is also `≤ 0`, making rejection sound. Only the upper-bound property of `haz` is needed. The `slack=max(0,t-dd(max(0,md(p,k)-L),P))` term (Python line 54, C++ line 53) also uses `t=haz` and likewise needs only the upper-bound property.

### Replacement of the quadratic debit

[DENSITY_PRICE.md:80](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DENSITY_PRICE.md:80) states: "The former quadratic debit on the log bound is replaced, not accumulated." I confirmed this by tracing the transformation. Before `tighten()`, `finite()` produces `budget=logone(c1-U)-md(z,z)//286-dd(debit,P)` where `z=md(y0,max(0,md(p,k)-L))`. The `tighten()` function finds `start=source.index('budget=logone(c1-U)')` and `end=source.index('-dd(debit,P)',start)`, then replaces everything between `budget=` and `-dd(debit,P)` — which includes both `logone(c1-U)` and the `md(z,z)//286` term — with the three lines `lg=logone(c1-U)`, `haz=<cap>`, `budget=haz`. The `md(z,z)//286` term is eliminated entirely; the tighter `haz` cap (which has its own `md(lg,lg)//286` square term) takes its place. The debit `dd(debit,P)` is preserved. This is replacement, not accumulation.

### The atanh fifth and seventh powers

[DENSITY_PRICE.md:81](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DENSITY_PRICE.md:81) states: "Both lower atanh sums also retain the fifth and seventh powers with downward rounding." [finite_hazard.py:8-10](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/finite_hazard.py:8) replaces `U+md(v,v)//3)` with `U+md(v,v)//3+md(md(v,v),md(v,v))//5+md(md(md(v,v),md(v,v)),md(v,v))//7)` for both `v` and `vv`. In the generated code:

- `j=2*md(vv,U+md(vv,vv)//3+md(md(vv,vv),md(vv,vv))//5+md(md(md(vv,vv),md(vv,vv)),md(vv,vv))//7)` (Python line 22)
- `j0=2*md(v,U+md(v,v)//3+md(md(v,v),md(v,v))//5+md(md(md(v,v),md(v,v)),md(v,v))//7)` (Python line 48)

The atanh series `2·atanh(x) = 2(x + x³/3 + x⁵/5 + x⁷/7 + …)` has all positive terms for `x > 0`. Truncating after the 7th power gives a lower bound, and adding the 5th and 7th terms makes it tighter (larger) while remaining a lower bound. Every operation rounds down: `md` is floor multiply, `//5` and `//7` are floor division. The outer `md(vv, U+…)` also rounds down. The lower-bound property is preserved. The C++ path uses `/5` and `/7` (integer division truncating toward zero, equal to floor for nonnegative operands), matching Python's `//`.

The separate `j+=md(j,j)//286` and `j0+=md(j0,j0)//286` lines added by `finite()` are not touched by `tighten()` — they are quadratic corrections to the atanh sum, distinct from the `haz` cap, and their `286 = 2·143` denominator is consistent with the `N=143` parameter.

### The verify_139.py wiring

[verify_139.py:26](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_139.py:26) replaces the two module-level `finite()` calls in the `verify_mean_gap.py` source with `tighten(extend(finite(...),...),...,143)`. The imports `from narrow_bins import extend` and `from finite_hazard import tighten` are injected before the C++ line and are available for both the C++ and Python replacements. The `n=143` argument matches `N=143` in [DENSITY_PRICE.md:68](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/DENSITY_PRICE.md:68). The constant patches at [verify_139.py:6](/Users/narakensei/.t3/scratch/2026-12-19-github-bellam-b83e801c/bellam-three-cost-welfare/unified-k/wave3/teamB_localization/verify_139.py:6) — `('226','143',3)` and `('452','286',4)` — ensure the `finite()` function's internal denominators (`286 = 2·143`) and live-rank count (`143`) are consistent with the `tighten()` parameter.

### C++ / Python parity

I confirmed the C++ and Python generated code are structurally identical for all patterns `tighten()` touches:

| Pattern | Python | C++ |
|---|---|---|
| Square term | `md(lg,lg)//286` | `md(lg,lg)/286` |
| Cubic term | `up(mu(mu(lg,lg),lg),122694)` | `cu(mu(mu(lg,lg),lg),122694)` |
| atanh 5th | `md(q,q)//5` | `md(q,q)/5` |
| atanh 7th | `md(md(q,q),q)//7` | `md(md(q,q),q)/7` |
| budget | `budget=haz-dd(debit,P)` | `I budget=haz-dd(debit,P);` |
| t | `t=haz` | `t=haz` (in comma declaration) |

The C++ `cu(x,n) = (x+n-1)/n` is ceiling division for nonnegative `x`, matching Python's `up(x,y) = (x+y-1)//y`. The C++ `md(x,y) = W(x)*y/U` truncates toward zero, matching Python's `x*y//U` for nonnegative operands. All operands are nonnegative in this context.
