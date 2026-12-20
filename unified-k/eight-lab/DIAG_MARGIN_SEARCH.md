# DIAG_MARGIN_SEARCH — adversarial search for the eight-cost corrected residual

**Status: FINAL — numerical candidate search with exact pointwise replay.**  
**Scope:** `unified-k/eight-lab/`; diagonal family only; odds
`K* = 204903/45097`, equivalently target welfare `819612/1000000`.
No git, delegation, stationarity certificate, low-degree certificate, or
whole-cube claim.  Numerical libraries were restricted to one thread and the
recorded peak RSS was 61.5 MiB.

## 1. Result

No promising candidate replayed to a nonpositive value.
Specifically:

- **671,713** real floating-point residual evaluations and **6,368**
  complex-step derivative evaluations produced **0 negative** and **0 invalid**
  numerical results.
- **115 distinct promising rational points** received full exact `Fraction`
  replay through both `slack_check.Evaluation` and the independent 65-node tree.
  All 115 had
  `1 - F + cut2 > 0` and true `B - K*L > 0`.
- Thus this search found **neither** a corrected-majorant limitation
  (`1-F+cut2 < 0 <= B-K*L`) **nor** a diagonal welfare counterexample
  (`B-K*L < 0`).
- The smallest exact corrected residual among those 115 points is
  approximately **`+1.1960258817302175922757e-6`**.  This is the smallest
  replayed point, **not** a certified global minimum.

At every exact replay the checker asserted

```
candidate = 1 - F + cut2
true      = B - K*L = 1 - S_raw
candidate <= true
true - candidate = actual_slack - cut2 >= 0.
```

Consequently a negative candidate with positive true residual would identify a
limitation of the corrected majorant, while a negative true residual would be a
diagonal welfare counterexample.  Neither case occurred.

## 2. Smallest exact replayed point

Interpret every decimal below as an exact rational decimal, not as a floating
point approximation.  The coordinates are `(a_1,...,a_7,x)`:

```
(0.04760776334975617,
 0.059843768655649165,
 0.06920107485683925,
 0.0760620994573399,
 0.08134560647034288,
 0.08576450645053402,
 0.08980582755144681,
 0.9166806353531451)
```

The reduced input fractions, full exact residual fractions, all labels, and all
other replayed points are in `diag_margin_search_results.json`.

Exact outward decimal enclosures at scale `10^30` are:

```
1196025881730217592275695 / 10^30
  <= 1 - F + cut2 <= 
1196025881730217592275696 / 10^30

2513283539002404931422059 / 10^30
  <= B - K*L <= 
2513283539002404931422060 / 10^30.
```

The main exact values at this point are:

| quantity | exact-sign value (decimal display) |
|---|---:|
| `1-F` | `-0.0014795650075983481` |
| `cut2` | `+0.0014807610334800784` |
| `1-F+cut2` | `+1.1960258817302176e-6` |
| true `B-K*L` | `+2.513283539002405e-6` |
| `true-candidate = actual_slack-cut2` | `+1.3172576572721874e-6` |
| welfare `B/(B+L)` | `0.8196122808682562` |

Here the **forced** residual is negative, but the corrected residual and the
true residual are positive.  This is a forced-majorant obstruction repaired by
`cut2` at this point, not a failure of the corrected majorant.

The point is at sup-norm distance approximately
**`9.573374028000659e-7`** from A2 `CENTER`.  Its displacement from `CENTER` is
approximately

```
(+9.573374028e-7, +7.049976353e-7, +7.174982300e-7,
 +5.903448659e-7, +4.363240900e-8, -6.888965085e-7,
 -5.012446644e-7, +6.841622760e-7).
```

Its corrected residual is exactly below CENTER's by approximately
**`3.969137028200828e-11`**.  A separate exact assertion also reproduced the
reported nonstationarity probe: increasing only CENTER's `x` by `10^-6` lowers
the corrected residual from `1.1960655731004996e-6` to
`1.196045591687739e-6`, while both remain positive.

## 3. Forced, corrected, and true residuals at the same exact points

All entries in this table come from exact rational replay; decimals are only
displays.

| exact point | `1-F` | `cut2` | `1-F+cut2` | true `B-K*L` | `true-candidate` |
|---|---:|---:|---:|---:|---:|
| CENTER | `-1.4795162770e-3` | `+1.4807123426e-3` | `+1.1960655731e-6` | `+2.5132368890e-6` | `+1.3171713159e-6` |
| CENTER, `x+10^-6` | `-1.4795388521e-3` | `+1.4807348977e-3` | `+1.1960455917e-6` | `+2.5132533679e-6` | `+1.3172077762e-6` |
| joint-coordinate probe | `-6.5213719301e-5` | `+1.5118640683e-3` | `+1.4466503490e-3` | `+1.4479481858e-3` | `+1.2978368448e-6` |
| smallest replayed point | `-1.4795650076e-3` | `+1.4807610335e-3` | `+1.1960258817e-6` | `+2.5132835390e-6` | `+1.3172576573e-6` |

The joint probe is the rational point from `DIAG_BRIDGE.md` §2.2.  Its exact
sup distance from CENTER is `0.021315121203888742 > 1/50`; its forced residual
is negative while both corrected and true residuals are positive.  It therefore
remains a counterexample to the old axis enclosure, not to the milestone.

## 4. Search coverage and exact counts

The fixed base seed is **`20261219`**.  The source records the derived seeds:
NumPy random generator `seed+100`, validation generator `seed+300`, logit DE
`seed+1`, and localized DE `seed+10+k`.  Differential evolution used
`workers=1` and immediate updating.

| phase | real residual evaluations | negative | invalid |
|---|---:|---:|---:|
| deterministic CENTER / neighbor / joint probes | 3 | 0 | 0 |
| original-coordinate DE, 300 iterations | 48,161 | 0 | 0 |
| logit-coordinate DE, 400 iterations | 64,161 | 0 | 0 |
| six localized DE runs, 250 iterations each | 216,870 | 0 | 0 |
| correlated ray scans and scalar ray minimizations | 59,690 | 0 | 0 |
| uniform random cube | 100,000 | 0 | 0 |
| log-scale near-CENTER random points | 100,000 | 0 | 0 |
| one- and two-face approaches | 48,000 | 0 | 0 |
| correlated prefix/suffix face approaches | 28,000 | 0 | 0 |
| 87 multistart local solves plus 8 polishes | 2,599 | 0 | 0 |
| Newton endpoint | 1 | 0 | 0 |
| four rational-grid searches | 4,228 | 0 | 0 |
| **total** | **671,713** | **0** | **0** |

Additional coverage and replay details:

- Localized DE radii were `10^-5, 10^-4, 10^-3, 10^-2, 5*10^-2, 2*10^-1`.
  All eight DE runs reached their iteration caps; this is evidence, not a
  convergence certificate.
- The ray phase used **2,348 directions**: axes, all 256 sign patterns, 1,024
  Gaussian joint directions, 1,024 explicitly correlated directions, and
  prefix/suffix directions.  Each used 24 scale/boundary fractions; the best 64
  non-axis rays and all axis rays received bounded scalar minimization.
- Local search used complex-step gradients, counted separately above.  Exact
  dyadic AD Newton steps were used only to propose full/half-step rational
  candidates; no stationarity conclusion is drawn.
- Rational grids with denominators `10^6, 10^8, 10^10, 10^12` each received
  1,057 evaluations, including joint integer displacements.  Sixteen finalists
  per scale were exact-replayed.
- Exact candidates comprised the deterministic probes, the top 32 numerical
  book entries, every local endpoint at or below `10^-5`, Newton candidates, and grid
  finalists, deduplicated to **115 points**.  Five additional exact margin
  prescreens and 11 evaluator-validation profiles are recorded separately.
- A second full run reproduced the same counts and winner.  A separate replay
  then reloaded all 115 JSON points and independently reasserted both signs,
  the 65-node count, `true == 1-S_raw`, `candidate <= true`, and the slack-gap
  identity.

### Floating-point resolution warning

Binary64 was used only to propose and rank candidates approximately.  Its
absolute error is visible at the `10^-15` scale near this shallow minimum; the
largest absolute discrepancy in the 11 validation profiles was `2.84e-14`
for the corrected residual and `7.11e-15` for the true residual across values
of very different sizes.  For example, the best numerical DE endpoint displays
`1.1960258800292056e-6`, but its exact replay is
`1.1960258820196147e-6`.  **Exact `Fraction` comparisons, not the numerical
book ordering, determine the reported winner.**

## 5. Boundary and shrinking-denominator approaches

The search included original bounds with coordinate distance `10^-12` from a
face, logit coordinates in `[-30,30]`, ray fractions `1-10^-k` for
`k=3,6,9,12`, and random log-uniform face distances down to `10^-12`.
The following are **numerical denominator extrema encountered**, not exact
boundary certificates and not residual minimizers:

| algebraic quantity | smallest positive value seen | phase |
|---|---:|---|
| `q = product(1-a_i)` | `9.99845e-85` | correlated local approach with all hazards near 1 |
| `d = 1/q-1-x*sum(a_i)` | `2.04281e-13` | prefix/suffix faces |
| `D_i` | `9.70335e-14` | logit DE |
| `E = Z_j-b_ij` | `9.70335e-14` | logit DE |

Thus the search did approach regions where the rational expression's
denominators shrink, including correlated approaches that independent coordinate
perturbations would miss.  No exact sign is claimed on a face itself.

## 6. Regions a proof still needs

1. **Whole open cube for a standalone corrected-residual proof.**
   Nonnegativity of `1-F+cut2` on all of `(0,1)^8` would imply the milestone via
   `B-K*L = 1-S_raw >= 1-F+cut2`.  This search leaves that global statement
   unproved.

2. **The exterior left by the existing direct local certificate.**
   If the proof instead combines the quoted direct `R>0` certificate on
   `B(CENTER,1/1200)` with the corrected residual, `DIAG_BRIDGE.md` §4.3 leaves

   ```
   U = {p in (0,1)^8 : p not in B(CENTER,1/1200)}.
   ```

   A corrected-residual argument must cover all of `U`, or a rigorously
   certified subset decomposition of it.  No box in `U` is certified by this
   search.

3. **The central correlated valley for any global corrected-residual Taylor or
   subdivision argument.**  CENTER is not stationary, and the best replayed
   point is a joint-coordinate displacement about `9.58e-7` away.  A proof
   centered only at CENTER must retain its nonzero linear term; a candidate-
   centered argument still needs a neighborhood and valid derivative bounds.
   This point lies inside the existing direct local box, so this item matters
   to a standalone corrected-residual proof rather than adding to `U` above.

4. **Joint-coordinate forced-negative exterior regions.**  The old axis box is
   insufficient.  In particular, any exterior decomposition must include
   regions containing the exact joint probe at distance `0.0213151212...`, not
   merely the previously estimated axis crossing near `0.01744`.

5. **Near-face regions and separate face limits.**  A rigorous argument must
   control `q`, `d`, `D_i`, `Z_j`, and `E=Z_j-b_ij`, including correlated
   prefix/suffix approaches with `x -> 1`.  The faces `x=0`, `x=1` (`s=0`),
   `a_i=0`, and `a_i=1` require separate cleared-polynomial or limit arguments;
   the interior point replays here do not supply them.

No statement here concerns off-diagonal sellers, unrestricted `gamma_8`, raw
monotonicity, or identification of the raw recursion with the true clipped
canonical score.

## 7. Reproduction and files

From this directory, with assertions enabled:

```sh
python3 -B diag_margin_search.py
```

The default output is `diag_margin_search_results.json`.  The recorded final
run took **103.46 seconds** and **61.5 MiB peak RSS** on Darwin with Python
3.9.6.  The script sets all numerical library thread counts to one and refuses
to write outside `diag_margin_search*` in this directory.

| file | role |
|---|---|
| `DIAG_MARGIN_SEARCH.md` | This note |
| `diag_margin_search.py` | Deterministic numerical search and exact replay |
| `diag_margin_search_results.json` | Seeds, counts, all 115 exact replays, full exact winner fractions, and resource use |
| `diag_margin_search.log` | Concise final-run summary |

## Independent replay of the stored points

A separate exact replay read the 115 input vectors from
`diag_margin_search_results.json`, evaluated each through the
rational score and tree recursions, and reproduced the smallest
corrected and true residuals. The numerical search itself was
not used in this replay. The two-generation moment check in
[DIAG_CUT2_MOMENTS.md](DIAG_CUT2_MOMENTS.md) also reuses these
vectors to compare its weaker lower bounds.
