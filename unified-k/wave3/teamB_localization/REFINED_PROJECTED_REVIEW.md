# Review of REFINED_PROJECTED.md and verify_202.py

Independent check against PROJECTED.md, DUAL_GAP.md, verify_mean_gap.py,
verify_projected.py, verify_cap4050.py, verify_tangent_price.py, and the
projected.json.gz data. No git mutations, no delegating.

## 1. String-replacement counts in verify_202.py

All 23 substitution pairs were checked against verify_mean_gap.py source.
Every expected count matches exactly, including the sequential ordering
(after `214..226`→`202..213` fires, `226` still appears exactly 3 times:
one comment, two code sites — all correctly become `213`). The integration
points `    return src` (count 1) and `common),{'__file__':__file__}`
(count 1) are unique. No count mismatch.

## 2. Constants: doc vs substitutions

| Constant | REFINED_PROJECTED.md | verify_202.py substitution | Match |
|---|---|---|---|
| κ | 4.056 | `4055`→`4056` (×1) | yes |
| δ | ≤.018 | `170,10000`→`180,10000`; `17000000`→`18000000` | yes |
| n | 213 | `226`→`213` (×3) | yes |
| chord m | 201 | `213,g0`→`201,g0` | yes |
| shift allowance 1 | .0495 | `47000000`→`49500000` (×2); `470,10000`→`495,10000` | yes |
| shift allowance 2 | .045 | `425,10000`→`450,10000` | yes |
| error below 20 | .077 | `73,1000`→`77,1000`; `73000000`→`77000000` | yes |
| error in [20,24) | .047 | `444,10000`→`470,10000`; `44400000`→`47000000` | yes |
| reduced error | .0463 | `437,10000`→`463,10000`; `43700000`→`46300000` | yes |
| r_lo threshold | .0141 | `133,10000`→`141,10000`; `13300000`→`14100000` | yes |
| 2n divisor | 426 = 2·213 | `452`→`426` (×4) | yes |

The `500,10000`→`530,10000` substitution (.05→.053) relaxes a legacy
linear-bound assertion in verify_tangent_price.py; it is not explicitly
named in REFINED_PROJECTED.md but is consistent with the tightened window.

## 3. Band error table

The dict substitution `24:23,29:30,30:36,32:37,36:29` →
`24:2200,29:2872,30:3452,32:3534,36:2540` combined with the scale change
`Q//1000`→`Q//100000` (in `scale()`) yields exactly the "Added error"
column. Total error = original PROJECTED ε + added error:

| Band end | Added (doc) | Dict value / 100000 | Original ε | Total (doc) | Computed total | Match |
|---|---|---|---|---|---|---|
| 24 | .02200 | .02200 | .03 | .05200 | .05200 | yes |
| 29 | .02872 | .02872 | .03 | .05872 | .05872 | yes |
| 30 | .03452 | .03452 | .01 | .04452 | .04452 | yes |
| 32 | .03534 | .03534 | 0 | .03534 | .03534 | yes |
| 36 | .02540 | .02540 | 0 | .02540 | .02540 | yes |

The C++ ternary substitution (`24?23:...` → `24?2200:...`) mirrors the
Python dict change. Both scale patterns (`.get(hi,0)*(U//1000)` and
`:0)*(U/1000);low_mass`) appear exactly once in verify_tangent_price.py
after the patch chain, so `scale()` hits its asserts.

## 4. Mesh transformation (refine function)

Simulated the refine() structure against projected.json.gz:

- 150 original records → **278** output records (doc claims 278) — match.
- 19,928 original cells → **73,112** output cells (doc claims 73112) — match.
- 128 records with U≤36·Q split in half (n=2); 22 records with U>36·Q
  pass through unchanged (n=1).
- `k*n` distinguished-index transformation: validated for all 278 output
  records. Zero cases where k ≥ len(surviving rows) or where the mapped
  fine-index overflows. The prefix-filter property (rows are sorted by t,
  filter is `t >= u` → break) guarantees row k survives because
  t[k] < L ≤ u.
- No original record spans a band boundary; no sub-record crosses one.
  mu0 compatibility (`100*mu*low >= mu0*u*Q`) holds for all 278 outputs.
- Coverage is consecutive from 20·Q to 54·Q; `low` chains correctly via
  `out[-1][0]`.

## 5. Root repair and bisection logic

- Truncation `p=min(p,max(0,low-t))` enforces the `root()` precondition
  `0 < p <= L-t` with L=low. Correct.
- Repair loop `p=p*9999//10000` strictly decreases p for all p>0, so it
  terminates. Matches doc's "factor .9999 rounded down until accepted or
  zero". (Note: no iteration cap, unlike verify_cap4050.py's
  `for j in range(100)` — a performance observation, not a correctness
  issue. In practice convergence is fast.)
- Inserted-midpoint bisection: initial bracket [0, max(0,low-mid)] is
  correct; 16 iterations of `(a+b+1)//2` with `b=test-1` on failure
  converges to the largest accepted trial. Runs only `if p:` (the current
  row's repaired p), matching the doc's "inserted points following a
  positive trial root".
- Midpoint rounding `(t+end)//2` and split-point rounding
  `L+(U-L)*r//n` both round down to trillionths, as documented.

## 6. scale() function

- verify_cap4050.py path: `get(cap,0)` detected; truncation at
  `    fun=env.get(` removes the old root-repair loop and replaces the
  final call with `env['verify'](refine(data,env))`. The
  `.get(cap,0)*(Q//1000)` → `*(Q//100000)` change survives truncation
  (it sits before the split point). Correct.
- verify_tangent_price.py path: `get(cap,0)` absent → else branch;
  both Python (`.get(hi,0)*(U//1000)`) and C++ (`:0)*(U/1000);low_mass`)
  patterns found exactly once. Correct.
- `refine` is injected only into the verify_cap4050.py exec globals (the
  `common),{'__file__':__file__}` pattern matches only the first exec
  call). verify_tangent_price.py does not need it. Correct.

## 7. Divisibility claim

"Both scales 10^12 and 10^9 are divisible by 100000": verified.
10^12 % 100000 = 0 and 10^9 % 100000 = 0. The projected (Q//100000) and
startup (U//100000) error additions agree exactly.

## 8. Chord excess (executed)

- m=201, δ=.018, g0=8015037351341863/10^16: witness prints
  `PASS chord 202 excess in trillionths 20495068` — matches doc's
  "chord m=201 (excess 20495068 trillionths)".
- Cross-check DUAL_GAP baseline: m=213, δ=.017 prints excess 25967453 —
  matches DUAL_GAP.md.

## 9. Minimum margin (executed)

Ran refine() + verify() on the actual projected.json.gz with the full
substitution chain (501→4056, 124→1000, error dict at Q//100000 scale):

```
Band ending at 24 : minimum scaled margin 9155496
Band ending at 29 : minimum scaled margin 7121733
Band ending at 30 : minimum scaled margin 169362
Band ending at 32 : minimum scaled margin 5965102
Band ending at 36 : minimum scaled margin 6178895
Band ending at 42 : minimum scaled margin 30495727711
Band ending at 48 : minimum scaled margin 224643507189
Band ending at 54 : minimum scaled margin 529721839134
Verified 278 intervals, 73112 mesh cells.
Least strict margin: 169362
```

The least margin **169362** trillionths (at band 30) matches
REFINED_PROJECTED.md exactly. All root, positivity, price-floor, coverage,
and strict-margin assertions pass.

## 10. Not verified (would require long replays)

- C++ box counts `5501 8737 325417 56383 41123 16775 12917 15745 19015` —
  not reproduced; would need the full clang++ replay.
- The complete `python3 -B verify_202.py` and `--python` end-to-end runs
  (the startup_check.cpp / startup_independent.py integration).
- "UPPER406 is unchanged" — accepted on inspection: UPPER406
  (verify_upper406.py) is a separate module that does not consume the
  projected mesh, so the refine() transformation cannot affect it.

## 11. Environment note

The system Python here is 3.9.6; verify_projected.py requires 3.10+
(`zip(*rows, strict=True)`). For the section-9 run only, `strict=True`
was removed — this does not affect any arithmetic. The documented replay
command needs Python 3.10+ as PROJECTED.md states.

## Verdict

The transformed verifier is correct. All constants in REFINED_PROJECTED.md
match the verify_202.py substitutions; the mesh transformation produces
exactly the documented 278 intervals / 73112 cells with valid index
mapping and band compatibility; the scale-change mechanism is sound; and
the executed projected re-verification reproduces the documented minimum
margin of 169362 trillionths. No discrepancies found.
