# Independent review of QUARTER_PROJECTED.md and verify_191.py

**Verdict.** No mathematical or substitution error found. All 22
count-checked substitutions pass statically in sequence; the full
two-layer patch+scale pipeline was simulated against the real base
files (verify_cap4050.py, verify_tangent_price.py) with every count
assertion passing and no old-window constant left behind. The doc's
directed bounds, band error table, and κ/δ/n/m parameters match the
code exactly. The "explicit prefixes" claim is verified as necessary
and correctly implemented. The coverage claims (534 intervals,
144024 cells) were reproduced exactly by static simulation of
refine()'s splitting on the real projected.json.gz. Four objections
are recorded (§7): O1 unasserted post-loop replaces, O2 undocumented
κ-decoupled constants (a=A=4.06), O3 undocumented .0560 startup
bound, O4 runtime claims not replayed. Per instruction I did not run
the replay; margin, box counts, and chord excess are unverified by me.

## Scope and method

Reviewed: QUARTER_PROJECTED.md and verify_191.py against
verify_mean_gap.py (layer-1 script), verify_cap4050.py and
verify_tangent_price.py (base files), continuous/global/
verify_projected.py (root/verify semantics, BANDS), startup_check.cpp
(U, A), projected.json.gz (data), and the predecessor window scripts
verify_202.py (REFINED_PROJECTED, n=2 split) and verify_182.py (n=4
split) for pattern comparison. Method: static simulation only — the
substitution loop, the post-loop replaces, patch()'s count-checked
replacements on both base files, and scale()'s truncation/rescale
were all executed as string transformations (no exec of the result,
no verification replay). Coverage counts were computed from the data
file directly.

## 1. Substitutions (verify_191.py → verify_mean_gap.py) — verified

1. **All 22 loop substitutions pass in sequence.** Simulated exactly
   as written (sequential count check then replace). Every count
   matches, including the order-dependent ones: '226' has count 3
   only because ('214..226','191..201') runs first and removes the
   docstring occurrence; the remaining 3 sites are the live-ranks
   comment, the jlo replacement string (+226*md(), and the pairs
   entry ('48*328','48*226') — all n-related, all correctly retargeted
   to 201. '452' has count 4 at its turn: two {div}452 divisors in
   finite(), the jlo string's 452*P, and the pairs entry
   ('656*P','452*P') — all equal 2·226, all correctly retargeted to
   402=2·201. No digit-run embeddings (no '226'/'452' inside longer
   numbers) in the source. ✓
2. **No cross-substitution collisions.** Newly created strings
   (4057, 5057, 191..201, 190,g0, 2415…) contain no later search
   string; later search strings match nothing created earlier.
   Verified by full-pipeline simulation (§3). ✓
3. **Parameter mapping matches the doc.** κ=4.057: '4055'→'4057'
   (common, propagates to cap F(4057,1000), the three
   .replace('F(501,124)','F(4050,1000)') startup-length sites, and
   verify_projected.py's \b501\b→4057 re.sub) and '5055'→'5057' ×2
   (tangent_cut B=5050*U/1000 → 5.057·U = (κ+1)·U). δ≤.019:
   '170,10000'→'190,10000' and '17000000'→'19000000' (delta and the
   min(19000000,gap) caps). n=201: '226'→'201' ×3, '452'→'402' ×4,
   48*226→48*201. chord m=190: '213,g0'→'190,g0' (witness(190,…)). ✓

## 2. Explicit prefixes for the .009 r-threshold — verified necessary and correct

The doc's claim is precise and correct. At layer 1, patch() applies
('120,10000','190,10000') and ('12000000','19000000') BEFORE the
r-threshold pairs, so the stream then contains 'F(190,10000)' and
'19000000' ×4 — and '90,10000'/'9000000' are suffixes of these. Without
prefixes the counts would be 2≠1 and 6≠2 (loud ValueError today; a
silent wrong-site replace if counts ever coincided). With the F() and
>= prefixes the search strings are 'F(90,10000)' (count 1) and
'>=9000000' (count 2, the two 'r>=9000000' sites in the py and C++
branches), matching the base file's actual literals — confirmed by
grep on verify_tangent_price.py. The repeats-dict key
'9000000':2 → '>=9000000':2 keeps patch()'s expectation consistent.
Cross-check: verify_202.py (δ=.018) carries no prefixes because
'180,10000'/'18000000' do not contain the old search strings;
verify_182.py needs them because its '590,10000' does. The prefix
requirement is thus value-dependent, exactly as the doc implies. ✓

## 3. Full pipeline simulation (layer 1 + scale) — verified

Simulated patch() (with its repeats dict) on both base files using
the transformed pair lists, then scale(). All count assertions pass.
Boundary-aware leftover scan on the results: NO old-window constants
remaining. The only substring hits are inside new values
('9000000' inside '19000000', '90,10000' inside 'F(190,10000)',
'Q//1000' inside 'Q//100000') or are thousandth-scale constants that
correctly stay at //1000 (floors price scale '[hi]*U//1000',
'4037*U//1000'). All new constants present, including the directed
lines: `delta=F(190,10000)`;
`chosen,chosenerr=base,48900000 if r>=14900000 else (49600000 if
band[0]>=20 else 81000000)` (py) and
`error=r>=14900000?48900000:u.Slo>=20?49600000:81000000` (C++);
`{24:2415,29:3124,30:3714,32:3804,36:2826}.get(cap,0)*(Q//100000)`. ✓

## 4. Directed bounds — verified against the doc

- Below 20: .081 — F(51,1000)→F(81,1000) in
  `assert (F(20,16)+3)*delta<=F(51,1000)` and the `else 81000000`
  directed branch (band[0]<20 / u.Slo<20). ✓
- Above 20 (inclusive, band[0]>=20): .0496 — F(314,10000)→F(496,10000)
  and `49600000 if band[0]>=20`. ✓
- Reduced at r_lo≥.0149: .0489 — F(308,10000)→F(489,10000),
  `48900000 if r>=14900000`, and the r-threshold
  F(90,10000)→F(149,10000) in
  `assert (1+1/a)*F(90,10000)+min(d,e)>delta`. ✓
- Shift allowances .0523 and .0475 — F(330,10000)→F(523,10000) in the
  F(249,100) assertion, F(300,10000)→F(475,10000) in the F(12,5)
  assertion, and 47000000→52300000 ×2 in the projected factor code. ✓
- Band table: added errors 2415/3124/3714/3804/2826 match the doc's
  Added column in both the dict and C++ ternary forms. The Total
  column equals BANDS eps/100 + added, verified against
  verify_projected.py's BANDS=[(24,60,3),(29,70,3),(30,80,1),(32,80,0),
  (36,90,0),…]: 24: .03+.02415=.05415; 29: .03+.03124=.06124;
  30: .01+.03714=.04714; 32: 0+.03804; 36: 0+.02826. All five match. ✓

## 5. refine() and scale() construction — verified

1. **Four subintervals, rounded down.** n=4 for U≤36·Q else 1;
   u=L+(U−L)*r//4 floors the internal boundaries. ✓
2. **Cells still split in two; index still doubles.** Each kept row
   yields exactly two fine rows (original + one midpoint,
   mid=(t+end)//2 floored, X repeated); k*(2 if n>1 else 1) doubles
   the distinguished index, which still points at the same left
   endpoint (fine[2k] = original row k). refine() is byte-identical
   to verify_182.py's (the other n=4 window) and differs from
   verify_202.py's only in n=2→4 and k*n→k*(2 if n>1 else 1), both
   evaluating to k·2 — exactly as the doc describes. ✓
3. **Root truncation is exactly the root precondition.**
   verify_projected.py's root(L,t,p) asserts 0<p<=L−t; refine's
   p=min(p,max(0,low−t)) enforces t+p≤low against the new lower S
   endpoint, and the p*9999//10000 decrease-until-accepted loop
   matches "decrease by a factor .9999 rounded down until accepted or
   zero". env['root'] is the same function the original repair loop
   used (verify_projected defines only 'root'; the original
   env.get('checkroot',env.get('root')) resolves to it). ✓
4. **Bisection.** 16 iterations at inserted midpoints, only when the
   truncated p is positive; a starts at 0 and takes only values
   env['root'] accepted — "retaining a positive trial only if the
   exact polynomial check accepts it", and it need not maximize. ✓
5. **Soundness gating.** scale() truncates verify_cap4050.py before
   the old repair loop and calls env['verify'](refine(data,env)).
   verify() re-checks everything: root() is called for every positive
   p; positivity is asserted wherever a p-debit is taken (pn>0 for
   i<k, p[k]>0, the elif C2 branch); band tiling is asserted
   (L==cap·Q per band, i==len(data), L==54·Q); t[0]==Q, t[k]<L, X
   monotone. refine's silent p→0 exits are therefore caught wherever
   they would matter. The discarded tail (old repair loop with its
   100-iteration RuntimeError) is replaced by construction + verify,
   not by nothing. ✓
6. **Scale change is exact.** Error units move from thousandths to
   hundred-thousandths; Q//1000→Q//100000 (projected) and
   U//1000→U//100000, (U/1000)→(U/100000) (startup). Q=10^12 and
   U=10^9 (constexpr in startup_check.cpp) are both divisible by
   100000, so the additions are exact in both the py and C++ branches. ✓

## 6. Coverage — verified against the data

Static simulation of refine()'s record splitting on the real
projected.json.gz (150 original records; 128 with U≤36·Q, 22 above):
- n=4 split predicts **534 intervals and 144024 cells** — exactly the
  doc's claims. ✓
- n=2 split predicts **278 intervals and 73112 cells** — exactly
  REFINED_PROJECTED.md's claims, cross-validating the simulation
  model. ✓
- Band tiling with the n=4 split holds: refined records exactly tile
  [20Q,54Q] across caps 24,29,30,32,36,42,48,54 with zero leftover
  records, so verify()'s per-band L==cap·Q asserts can hold. ✓
- The 9 C++ box counts are consistent in number with the 9 floors
  keys (20,24,29,30,32,36,42,48,54). (Values themselves not replayed.)

## 7. Objections

**O1 (minor, fragility).** The three post-loop prefix replaces and
the "common),{'__file__':__file__}" replace in verify_191.py have no
count assertions, unlike the 22 loop substitutions. Each matches
exactly once today (verified), but a future edit to
verify_mean_gap.py could make them silently no-op — and a silent
no-op of the F()/>= prefixes would reintroduce the exact collision
§2 describes (most likely caught later by a patch() count mismatch,
but not guaranteed). Recommend wrapping them in count asserts.

**O2 (documentation gap, inherited).** The doc states κ=4.057 but
several inherited constants remain decoupled from κ: a=F(406,100)=4.06
and A=406*U in startup_check.cpp (both moved to 4.06 by
verify_mean_gap.py when κ was 4.055, then left unchanged by
verify_202/191/182 as κ moved to 4.056/4.057/4.058), F(506,100)=5.06
in the layer-1 header vs 5057=(κ+1)·1000 in tangent_cut, and the
fixed 4037 (4.037). The asserts using a/A cut in both directions
(some easier, some harder with larger a), so the decoupling is not
uniformly conservative; it is runtime-gated by exact rational/integer
asserts but is nowhere documented. Not introduced by verify_191.py —
it faithfully inherits verify_mean_gap.py — but QUARTER_PROJECTED.md's
"Use κ=4.057" reads as if κ were the only moving constant.

**O3 (documentation gap, minor).** The startup hypothesis bound
F(351,10000)→F(560,10000) (.0560;
`assert F(30,16)*delta+F(110,100)*(delta-d)+F(69,100)*d<F(351,10000)`)
is substituted in code but stated in neither QUARTER_PROJECTED.md nor
REFINED_PROJECTED.md (which likewise omits its .0530), so "Other
assumptions as in REFINED_PROJECTED" does not actually cover it.

**O4 (unverified runtime claims).** Per instruction no replay was
run. Unverified by me: the minimum margin 1480799 trillionths, the
nine C++ box counts, the chord excess 5387025 trillionths, and that
`python3 -B verify_191.py [--python]` exits successfully. The
interval/cell counts (534/144024) were verified statically (§6); the
margin and box counts were not.

## 8. Minor observations (sound, gated)

1. refine()'s decrease loop has no iteration cap and can exit at p=0
   without acceptance (the original repair loop raised RuntimeError
   after 100 tries). Sound only because verify() re-asserts positivity
   wherever a p-debit is taken and root-checks every positive p;
   positions where p=0 is permitted (i>k with C2==0) take no debit.
   Matches the doc's "until accepted or zero".
2. refine() assumes rows sorted ascending by t (break at first t>=u) —
   guaranteed by check()'s h>0 assert on the original data — and that
   U−L is large enough for the four u_r to be strictly increasing
   (otherwise check()'s L<U assert fails loudly). Both gated.
3. verify_191.py omits the floors adjustment verify_182.py carries in
   scale() ('42:87,48:75,54:67'→'42:86,48:74,54:67'); verify_202.py
   also omits it, so floors remain at base values for this window —
   consistent with the doc's "Other assumptions as in
   REFINED_PROJECTED".
